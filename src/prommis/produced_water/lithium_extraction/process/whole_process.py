"""Connect solvent-specific strip and regeneration to the shared ePC-SAFT carbonation loop.

Scrub and strip are fixed-fraction PrOMMiS SolventExtraction stages; carbonation is an IDAES Mixer,
PrOMMiS Precipitator and IDAES Separator recycle loop. The historical owner remains unchanged and
independently evaluates every solved quantity and cost account. Downstream flows are mol/h at 1 L/h
raw brine (mol per raw litre); water is kg/raw L.
"""

import math

from pyomo.common.collections import ComponentSet
from pyomo.contrib.incidence_analysis import solve_strongly_connected_components
from pyomo.environ import Block, Constraint, Expr_if, Expression, NonNegativeReals, Var
from pyomo.environ import units as pyunits
from pyomo.environ import value
from pyomo.network import Arc
from pyomo.util.calc_var_value import calculate_variable_from_constraint
from pyomo.util.check_units import assert_units_consistent
from pyomo.util.subsystems import TemporarySubsystemManager, create_subsystem_block

from idaes.core.util.scaling import constraint_scaling_transform

from prommis.produced_water.lithium_extraction.extraction import (
    d2ehdtpa_buphen_stage as d2_stage,
)
from prommis.produced_water.lithium_extraction.process import acid_recovery as chain
from prommis.produced_water.lithium_extraction.process import carbonation, costing
from prommis.produced_water.lithium_extraction.process import feeds as records
from prommis.produced_water.lithium_extraction.process import (
    flowsheet,
    mother_liquor_return,
)
from prommis.produced_water.lithium_extraction.process import (
    retained_references as references,
)
from prommis.produced_water.lithium_extraction.process import (
    strip_and_carbonation as downstream,
)
from prommis.produced_water.lithium_extraction.process import waters as brines
from prommis.produced_water.lithium_extraction.thermodynamics.hbta_topo_constants import (
    LI_MOLAR_MASS_G_MOL,
)

OWNER_COMPARISON_LIMIT = (
    1e-9  # connected quantities against the independent #176 owner recomputation
)


def connect_units(
    model,
    *,
    case=None,
    assumptions=None,
    selection=None,
    initial=None,
    ratio_bounds=None,
):
    """Attach the connected process on the solvent's established stream basis.

    D2EHDTPA/BuPhen attaches strip and organic regeneration first. The startup
    solve supplies the strip outlet before adding hardness
    removal and carbonation. HBTA/TOPO receives softened water and connects
    scrub, strip, regeneration and carbonation at its selected scrub bound.
    The concentrator package is set later by the plant-costing scenario.
    """
    adapter = records.SOLVENTS[model.case.solvent]["process_adapter"]
    connectors = {"hbta": _connect_hbta, "d2": _connect_d2_process}
    connectors[adapter](model, case, assumptions, selection, initial, ratio_bounds)


def _connect_d2_process(model, case, assumptions, _selection, initial, ratio_bounds):
    if initial is None:
        _connect_d2_strip(model, case, assumptions, ratio_bounds)
        return
    if model.fs.component("strip") is None:
        _connect_d2_strip(model, initial["case"], None, None)
    _connect_d2_cleanup(model, initial, assumptions)


def _connect_carbonation(fs, concentrate, assumptions, initial, *, scrub_return=None):
    downstream.connect(fs, concentrate, assumptions, initial)
    if hasattr(fs, "mother_liquor_return"):
        mother_liquor_return.split(fs, scrub_return, assumptions.get("scrub_hcl_mol_l"))
    elif scrub_return or assumptions.get("regeneration_acid_wash"):
        raise ValueError(
            "Scrub return and regeneration acid wash require the aqueous conditioning mixer"
        )


def report(model, result, softening=None):
    """Check the connected state against the solvent's independent accounts."""
    adapter = records.SOLVENTS[model.case.solvent]["process_adapter"]
    reporters = {"hbta": _report_hbta, "d2": _report_d2}
    return reporters[adapter](model, result, softening)


def extraction(model):
    """Transport the generic boundary amounts to the historical cost owner's named inputs."""
    v = (
        value(model.fs.washed_feed_l_per_raw_l)
        if hasattr(model.fs, "mother_liquor_return")
        else model.case.washed["feed_l"]
    )
    aq = model.fs.stage[len(model.fs.stages)].outlet
    org = model.fs.stage[1].outlet
    free = "free-carrier" if "free-carrier" in org else "hbta"
    return {
        "raffinate": {
            "li": value(aq["lithium-cation"]),
            "na": value(aq["sodium-cation"]),
            "bta": value(aq["bta-anion"]) if "bta-anion" in aq else 0.0,
        },
        "loaded_organic": {
            "li": value(org["lithium-carrier"]),
            "na": value(org["sodium-carrier"]),
            "hbta": sum(
                value(org[s]) for s in (free, "lithium-carrier", "sodium-carrier")
            ),
        },
        "diluent_mol": value(org["diluent"]) * v,
        "saponification_mol_per_raw_l": model.case.feeds[1].get("sodium-carrier", 0.0)
        * v,
        "organic_volume_l_per_raw_l": model.case.design["organic_to_aqueous_ratio"] * v,
        "mixed_feed_l_per_raw_l": v,
    } | (
        {
            "organic_entrained_lithium": value(
                model.fs.organic_loss.loss_state[0].flow_mol_comp["Li"]
            )
        }
        if hasattr(getattr(model.fs, "design", None), "returned_lithium")
        else {}
    )


def enumerate_units(washed, loaded, assumptions, *, organic_to_aqueous_ratio=1.0):
    """Evaluate both scrub bounds before calling IPOPT.

    Fixed-design screening discards only analytically inadmissible alternatives;
    released extraction decisions require solving those alternatives in step 7.
    """
    v = washed["feed_l"]
    li, na = (v * loaded[k] for k in ("li", "na"))
    source = assumptions["scrub_hcl_mol_l"] * organic_to_aqueous_ratio * v / 10
    demand = assumptions["scrub_li_loss"] * li + assumptions["scrub_na_efficiency"] * na
    strip_eff = assumptions.get("strip_li_fraction", flowsheet.strip_li_fraction())
    stripped_li = (1 - assumptions["scrub_li_loss"]) * li * strip_eff
    stripped_na = (1 - assumptions["scrub_na_efficiency"]) * na
    gross = (
        assumptions.get("strip_hcl_mol_l", flowsheet.STRIP_HCL_MOL_L)
        * organic_to_aqueous_ratio
        * v
        * assumptions.get("strip_aqueous_to_organic", 0.10)
    )
    fresh = (
        stripped_li
        + stripped_na
        + (1 - assumptions["acid_recovery"]) * (gross - stripped_li - stripped_na)
    )
    salt = (
        fresh / (stripped_li / assumptions["concentrate_li_mol_kg"])
        if stripped_li > 0
        else None
    )
    reasons = []
    if gross < stripped_li + stripped_na:
        reasons.append("strip acid inventory below metal proton demand")
    if (
        salt is None
        or not math.isfinite(salt)
        or not 0 <= salt <= carbonation.MAX_NACL_MOL_KG
    ):
        reasons.append("carbonation outside the #517 NaCl sweep")
    elif (
        2
        * carbonation.saturation_molality(
            assumptions["carbonation_temperature_k"], salt, assumptions
        )
        > assumptions["concentrate_li_mol_kg"]
    ):
        reasons.append("concentration input is below Li2CO3 saturation")
    candidates = []
    for regime, acid, other in (
        ("source", source, demand),
        ("stoichiometric", demand, source),
    ):
        misses = reasons + (
            ["scrub acid below the other bound"] if acid < other else []
        )
        candidates.append(
            {
                "scrub_regime": regime,
                "mother_nacl_mol_kg": salt,
                "scrub_acid_mol": acid,
                "scrub_other_bound_mol": other,
                "feasible": not misses,
                "reasons": misses,
            }
        )
    return candidates


def strip_ratio_interval(
    loaded, assumptions, organic_to_aqueous_ratio, *, water_tolerance=0.0, evidence=None
):
    """Admissible strip A/O at the entering organic state, per nominal aqueous litre."""
    li = (
        (1 - assumptions["scrub_li_loss"])
        * loaded["li"]
        * assumptions.get("strip_li_fraction", flowsheet.strip_li_fraction())
    )
    na = (1 - assumptions["scrub_na_efficiency"]) * loaded["na"]
    needed_water = li / assumptions["concentrate_li_mol_kg"]
    credit = assumptions["acid_recovery"]
    dose = assumptions.get("strip_hcl_mol_l", flowsheet.STRIP_HCL_MOL_L)
    lower, upper = assumptions["strip_aqueous_to_organic_bounds"]
    acid_and_design_min = max(lower, (li + na) / (dose * organic_to_aqueous_ratio))
    hi = upper
    lo = max(acid_and_design_min, needed_water / organic_to_aqueous_ratio)
    if credit < 1.0:
        hi = min(
            hi,
            (carbonation.MAX_NACL_MOL_KG * needed_water - credit * (li + na))
            / ((1 - credit) * dose * organic_to_aqueous_ratio),
        )
    if evidence is not None:
        evidence.update(
            minimum_strip_ratio=lo,
            maximum_strip_ratio=hi,
            stripped_lithium_mol_l=li,
            stripped_sodium_mol_l=na,
            minimum_strip_water_kg_per_nominal_l=needed_water,
            maximum_nacl_mol_kg=carbonation.MAX_NACL_MOL_KG,
        )
    if li <= 0:
        return None
    if lo <= hi:
        return lo, hi
    # A replayed state can touch the water endpoint within the retained
    # fixed-control Jacobian bound on water per nominal litre.
    if (
        acid_and_design_min <= hi
        and needed_water - hi * organic_to_aqueous_ratio <= water_tolerance
    ):
        return hi, hi
    # Allow roundoff in the scrub/strip products and divisions at a touching
    # endpoint. The connected solve still enforces the registered bounds.
    if math.isfinite(lo + hi) and lo - hi <= 4 * (math.ulp(lo) + math.ulp(hi)):
        touching = min(upper, max(lower, hi))
        return touching, touching
    return None


def strip_ratio_start(loaded, assumptions, organic_to_aqueous_ratio):
    interval = strip_ratio_interval(loaded, assumptions, organic_to_aqueous_ratio)
    return sum(interval) / 2 if interval else None


def _connect_hbta(model, case, assumptions, candidate, initial_accounts, _ratio_bounds):
    """Write the owner's algebra with an explicit active scrub bound with pure-solid carbonation."""
    washed, v = model.case.washed, model.case.washed["feed_l"]
    initial = extraction(model)
    assumptions = dict(
        assumptions, extractant_mol_l=model.case.design["extractant_mol_l"]
    )
    owner = (
        flowsheet.costs_and_balances(washed, initial, case, assumptions)
        if initial_accounts is None
        else initial_accounts
    )
    owner = dict(
        owner, mass_kg_per_l=owner["mass_kg_per_l"] | flowsheet.softening_masses(washed)
    )
    if "organic_loss" not in assumptions and "active_mass_kg_per_l" not in owner:
        # A retained replay starts a #342 solve: its values initialize the units, but HBTA and TOPO are the unpriced
        # active set, never costed accounts. Every other price is the same on both bases.
        masses = owner["mass_kg_per_l"]
        owner = dict(
            owner,
            mass_kg_per_l={
                k: m for k, m in masses.items() if k not in ("HBTA", "TOPO")
            },
            active_mass_kg_per_l={k: masses[k] for k in ("HBTA", "TOPO")},
        )
    model.case.name = case
    model.case.process_assumptions = assumptions
    model.case.unit_selection = candidate
    model.case.initial_accounts = owner
    fs = model.fs
    fs.washed_feed_l_per_raw_l.set_value(v)
    return_scrub = "scrub_return" in assumptions or bool(
        assumptions.get("regeneration_acid_wash")
    )
    if "mother_liquor_return" in assumptions:
        mother_liquor_return.mix(
            model, assumptions["mother_liquor_return"], owner, return_scrub=return_scrub
        )
        loop = fs.mother_liquor_return
        v = fs.washed_feed_l_per_raw_l
        owner["mass_kg_per_l"]["mother_conditioning_HCl31"] = value(
            loop.conditioned["HCl31_kg"]
        )
        owner["prices_usd_kg"] = owner["prices_usd_kg"] | {
            "mother_conditioning_HCl31": owner["prices_usd_kg"]["strip_HCl31"]
        }
        for name, enabled, price in (
            ("mother_conditioning_NaOH", return_scrub, "neutralization_NaOH"),
            (
                "regeneration_wash_HCl31",
                assumptions.get("regeneration_acid_wash"),
                "strip_HCl31",
            ),
        ):
            if enabled:
                owner["mass_kg_per_l"][name] = 0.0
                owner["prices_usd_kg"][name] = owner["prices_usd_kg"][price]
    org = fs.stage[1].outlet
    free = "free-carrier" if "free-carrier" in org else "hbta"
    ratio = (
        model.case.decisions["organic_to_aqueous_ratio"]
        if model.case.decisions is not None
        else model.case.design["organic_to_aqueous_ratio"]
    )
    # Scrub and strip: one PrOMMiS stage each; the source fraction of entering metal-loaded organic is the only transfer closure.
    metals = {"Li": "lithium", "Na": "sodium"}
    fractions = {
        "scrub": {
            "Li": assumptions["scrub_li_loss"],
            "Na": assumptions["scrub_na_efficiency"],
        },
        "strip": {
            "Li": assumptions.get("strip_li_fraction", flowsheet.strip_li_fraction()),
            "Na": 1.0,
        },
    }
    for name, fraction in fractions.items():
        downstream.fixed_fraction_strip(
            fs,
            name,
            {e: f"{m}-carrier" for e, m in metals.items()},
            {e: f"{m}-cation" for e, m in metals.items()},
            dict.fromkeys(metals, 1.0),
            {
                e: {free: 1.0} | ({"topo": 1.0} if free == "hbta" else {})
                for e in metals
            },
            fraction,
            spectators=("diluent",),
        )
    scrub, strip = fs.scrub, fs.strip
    scrub.loaded_organic = Constraint(
        fs.loaded_properties.component_list,
        rule=lambda b, s: scrub.unit.mscontactor.organic_inlet_state[0].flow_mol_comp[s]
        == v * org[s],
    )
    scrub.waste = Expression(
        tuple(metals), rule=lambda b, e: b.aqueous_out[f"{metals[e]}-cation"]
    )
    source = assumptions["scrub_hcl_mol_l"] * ratio * v / 10
    demand = sum(scrub.waste.values())
    scrub.acid_mol = Var(domain=NonNegativeReals, initialize=owner["scrub_acid_mol"])
    scrub.acid = Constraint(
        ("hydrogen-cation", "chloride-anion"),
        rule=lambda b, s: scrub.unit.mscontactor.aqueous_inlet_state[0].flow_mol_comp[s]
        == b.acid_mol,
    )
    active, other = (
        (source, demand) if candidate["scrub_regime"] == "source" else (demand, source)
    )
    scrub.active_bound = Constraint(expr=scrub.acid_mol == active)
    scrub.other_bound = Constraint(expr=scrub.acid_mol >= other)
    strip.scrubbed_organic = Arc(
        source=scrub.unit.organic_outlet, destination=strip.unit.organic_inlet
    )
    strip_ratio = assumptions.get("strip_aqueous_to_organic", 0.10)
    bounds = assumptions.get("strip_aqueous_to_organic_bounds")
    if bounds is not None:
        if not 0 < bounds[0] <= strip_ratio <= bounds[1] < math.inf:
            raise ValueError(
                "HBTA strip A/O target must lie within its positive finite bounds"
            )
        strip.aqueous_to_organic = Var(bounds=bounds, initialize=strip_ratio)
        strip.aqueous_to_organic.fix()
        strip_ratio = model.case.decisions["strip_aqueous_to_organic"] = (
            strip.aqueous_to_organic
        )
    strip.gross_water_kg = Expression(expr=ratio * v * strip_ratio)
    strip.gross_acid_mol = Expression(
        expr=assumptions.get("strip_hcl_mol_l", flowsheet.STRIP_HCL_MOL_L)
        * strip.gross_water_kg
    )
    strip.acid = Constraint(
        ("hydrogen-cation", "chloride-anion"),
        rule=lambda b, s: strip.unit.mscontactor.aqueous_inlet_state[0].flow_mol_comp[s]
        == b.gross_acid_mol,
    )
    strip.metals = Expression(
        tuple(metals), rule=lambda b, e: b.aqueous_out[f"{metals[e]}-cation"]
    )
    strip.acid_sufficiency = Constraint(expr=strip.aqueous_out["hydrogen-cation"] >= 0)
    downstream.liquor_properties(fs)
    concentrate = chain.aqueous(
        fs, assumptions, strip.gross_water_kg, strip.metals["Li"]
    )
    chain.organic(
        fs, model, assumptions, v, free, strip_ratio, fractions["strip"]["Li"]
    )
    _connect_carbonation(
        fs,
        concentrate,
        assumptions,
        owner,
        scrub_return=assumptions.get("scrub_return", 0.0) if return_scrub else None,
    )
    chain.fix_neutralization_inlet_zeros(fs)
    carbon = fs.carbonation
    _initialize_units(fs, owner, assumptions["mother_recycle"])
    if hasattr(fs, "mother_liquor_return") and return_scrub:
        for e, equation in loop.acid_liquor_balance.items():
            calculate_variable_from_constraint(loop.acid_liquor[e], equation)
        calculate_variable_from_constraint(loop.acid_mol, loop.fresh_acid)
        calculate_variable_from_constraint(loop.caustic_mol, loop.conditioning_dose)
    if hasattr(getattr(fs, "design", None), "returned_lithium"):
        # The unit initialization has evaluated the strip outlet at the prepared stage profile.
        # Seed the coupled organic inlet with that returned inventory before the NLP closes it.
        for species, equation in (
            ("lithium-carrier", fs.design.returned_lithium),
            ("hbta", fs.design.free_extractant),
            ("topo", fs.design.free_topo),
        ):
            calculate_variable_from_constraint(fs.boundary[species], equation)
    # The original owner supplies all prices and kg/mol conversions, including 31% HCl.
    quantities = {
        "saponification_NaOH": fs.saponification.naoh_mol,
        "scrub_HCl31": scrub.acid_mol,
        "strip_HCl31": strip.fresh_acid_mol,
        "neutralization_NaOH": fs.neutralization.naoh_mol,
        "carbonation_Na2CO3": carbon.carbonate_mol,
        "HBTA": fs.organic_loss.hbta_mol,
        "TOPO": fs.organic_loss.topo_mol,
        "diluent": fs.organic_loss.diluent_mol,
    }
    coefficients = {
        k: flowsheet.MASS_KG_PER_MOL[
            (
                "NaOH"
                if "NaOH" in k
                else "Na2CO3" if "Na2CO3" in k else "HCl31" if "HCl31" in k else k
            )
        ]
        for k in quantities
    }
    if hasattr(fs, "mother_liquor_return"):
        quantities["mother_conditioning_HCl31"] = fs.mother_liquor_return.conditioned[
            "HCl31_kg"
        ]
        coefficients["mother_conditioning_HCl31"] = 1.0
        if return_scrub:
            quantities["mother_conditioning_NaOH"] = loop.conditioned["NaOH_mol"]
            coefficients["mother_conditioning_NaOH"] = flowsheet.MASS_KG_PER_MOL["NaOH"]
        if hasattr(fs, "regeneration_wash"):
            quantities["regeneration_wash_HCl31"] = fs.regeneration_wash["Cl"]
            coefficients["regeneration_wash_HCl31"] = flowsheet.MASS_KG_PER_MOL["HCl31"]
    kg_li_per_mol_product = (
        owner["li_product_kg_m3"] / 1000 / owner["product_li2co3_mol"]
        if owner["product_li2co3_mol"]
        else 2 * LI_MOLAR_MASS_G_MOL / 1000
    )
    costing.attach(
        fs,
        {
            k: (
                (quantities[k] * coefficients[k] if k in quantities else mass)
                * costing.RAW_L_H
                * pyunits.kg,
                owner["prices_usd_kg"][k] * costing.usd_per(pyunits.kg),
            )
            for k, mass in owner["mass_kg_per_l"].items()
        },
        carbon.product_mol * kg_li_per_mol_product * costing.RAW_L_H * pyunits.kg,
        active={
            k: quantities[k] * coefficients[k] * costing.RAW_L_H * pyunits.kg
            for k in owner.get("active_mass_kg_per_l", {})
        },
    )
    assert_units_consistent(model)

    # Use mol/raw L for the neutralization feed equalities. In the
    # returns-on model Na, Cl and carbonate also enter the extraction
    # charge balance, so the mol/s residual must be scaled for them too.
    neutral = fs.neutralization
    inlet_equations = neutral.feed_expanded.flow_mol_phase_comp_equality
    outlet_equations = fs.neutral_projection.feed_expanded.flow_mol_phase_comp_equality
    species = ("Li", "Na", "Cl", "C", "H", "OH", "H2O") if return_scrub else ("Li",)
    for e in species:
        if e in fs.strip_liquid.mapping:
            constraint_scaling_transform(fs.strip_liquid.mapping[e], 3600)
        for equation in (
            inlet_equations[0, "Liq", e],
            neutral.material_mixing_equations[0, e],
            neutral.inherent_reaction_constraint[0, "Liq", e],
            outlet_equations[0, "Liq", e],
        ):
            constraint_scaling_transform(equation, 3600)
    if return_scrub:
        for equation in (*neutral.dose.values(), neutral.reaction):
            constraint_scaling_transform(equation, 3600)


def _initialize_units(fs, owner, recycle):
    """Scrub, strip and concentrate follow the live extraction; the recycle loop starts at the owner's closed form."""
    # References repeat unit variables, so the set keeps each once.
    units = tuple(
        getattr(fs, name)
        for name in (
            "scrub",
            "strip",
            "acid_recovery",
            "strip_liquid",
            "neutralization",
            "neutral_projection",
            "concentration",
            "regeneration",
            "regenerated",
            "organic_loss",
            "organic_makeup",
            "unloaded_organic",
            "saponification",
        )
    )
    variables = ComponentSet(
        v
        for b in (*units, fs.carbonation.mixer.concentrate_state[0])
        for v in b.component_data_objects(Var)
        if not v.fixed
    )
    equalities = [
        c
        for b in (*units, fs.carbonation.concentrate_feed.expanded_block)
        for c in b.component_data_objects(Constraint, active=True)
        if c.equality
    ]
    block = create_subsystem_block(equalities, list(variables))
    with TemporarySubsystemManager(to_fix=list(block.input_vars.values())):
        solve_strongly_connected_components(block)
    downstream.initialize(fs, owner, recycle)


def select_units(model, candidate):
    """Set the active scrub bound after inspecting a converged extraction."""
    fs, a = model.fs, model.case.process_assumptions
    source = (
        a["scrub_hcl_mol_l"]
        * model.case.decisions["organic_to_aqueous_ratio"]
        * fs.washed_feed_l_per_raw_l
        / 10
    )
    demand = sum(fs.scrub.waste.values())
    active, other = (
        (source, demand) if candidate["scrub_regime"] == "source" else (demand, source)
    )
    fs.scrub.active_bound.set_value(fs.scrub.acid_mol == active)
    fs.scrub.other_bound.set_value(fs.scrub.acid_mol >= other)
    fs.scrub.other_bound.activate()


def _report_hbta(model, result, softening):
    """Retain solved unit inventories, historical comparisons, complete physical R7 and costs."""
    case, fs = model.case, model.fs
    washed, v = model.case.washed, value(fs.washed_feed_l_per_raw_l)
    assumptions = dict(
        case.process_assumptions, extractant_mol_l=model.case.design["extractant_mol_l"]
    )
    if "strip_aqueous_to_organic" in model.case.design:
        assumptions["strip_aqueous_to_organic"] = model.case.design[
            "strip_aqueous_to_organic"
        ]
    extracted = extraction(model)
    stoichiometric_scrub = case.unit_selection["scrub_regime"] == "stoichiometric"
    aqueous_return = (
        mother_liquor_return.report(fs, stoichiometric_scrub=stoichiometric_scrub)
        if hasattr(fs, "mother_liquor_return")
        else None
    )
    owner = flowsheet.costs_and_balances(
        washed, extracted, case.name, assumptions, mother_return=aqueous_return
    )
    owner["organic_volume_l_per_raw_l"] = extracted["organic_volume_l_per_raw_l"]
    makeup = (
        value(fs.strip.trim_water_kg) if hasattr(fs.strip, "trim_water_kg") else 0.0
    )
    if hasattr(fs.strip, "trim_water_kg"):
        owner["ideal_strip_trim_water_kg_per_raw_l"] = makeup
    owner["strip_water_recycle_fraction"] = 1 - owner["fresh_water_kg"] / (
        value(fs.strip.gross_water_kg) + makeup
    )
    if model.case.design["organic_to_aqueous_ratio"] != 1.0:
        owner["evaporation_alternative_mj_m3_latent_only"] = None
    feed_li = (
        washed["front_end"]["original_raw_elements_mol"]["Li"]
        if washed.get("front_end")
        else washed["raw_mol"]["Li"]
    )
    quantities = {
        "scrub_acid_mol": fs.scrub.acid_mol,
        "gross_strip_acid_mol": fs.strip.gross_acid_mol,
        "fresh_strip_acid_mol": fs.strip.fresh_acid_mol,
        "neutralization_naoh_mol": fs.neutralization.naoh_mol,
        "carbonation_na2co3_mol": fs.carbonation.carbonate_mol,
        "product_li2co3_mol": fs.carbonation.product_mol,
        "li2co3_solubility_mol_kg": fs.carbonation.solubility_mol_kg,
        "mother_nacl_mol_kg": fs.carbonation.nacl_mol_kg,
        "reactor_water_kg": fs.carbonation.water_kg,
        "fresh_water_kg": fs.concentration.net_water_kg,
        "raw_li_recovery": 2 * fs.carbonation.product_mol / feed_li,
        "li_product_kg_m3": fs.costing.li_kg_h,
    }
    if (
        "active_mass_kg_per_l" in owner
    ):  # #342: the unpriced active-set loss against the independent owner
        quantities["active_loss_kg_m3"] = fs.costing.active_loss_kg_h
    actual = {k: value(n) for k, n in quantities.items()}
    actual["operating_usd_kg_li"] = (
        value(fs.costing.usd_kg_li)
        if owner["li_product_kg_m3"] and actual["li_product_kg_m3"]
        else None
    )
    preparation = {
        j: value(n) for j, n in fs.saponification.prepared_difference.items()
    }
    prepared = max(map(abs, preparation.values()))
    prepared_relative = {
        j: references.relative_residual(
            n, value(fs.boundary[j]) * v, value(fs.boundary[j]) * v + n
        )
        for j, n in preparation.items()
    }
    if max(prepared_relative.values()) > references.RELATIVE_CLOSURE_TOLERANCE:
        raise RuntimeError(
            f"Prepared organic differs from the extraction inlet: {preparation}; {prepared_relative}"
        )
    differences = {k: actual[k] - owner[k] for k in actual if actual[k] is not None}
    owner_relative = {
        k: references.relative_residual(n, actual[k], owner[k])
        for k, n in differences.items()
        if k != "operating_usd_kg_li"
    }
    if max(owner_relative.values()) > references.RELATIVE_CLOSURE_TOLERANCE:
        raise RuntimeError(
            f"Connected units differ from #176 owner: {differences}; {owner_relative}"
        )
    reconciliation = costing.reconcile(
        fs.costing,
        owner["cost_usd_m3"],
        owner["operating_usd_kg_li"],
        owner["li_product_kg_m3"],
        owner["mass_kg_per_l"],
    )
    actual["cost_usd_m3"] = reconciliation["usd_m3"]
    balances = dict(result["balance_residuals_mol_per_raw_l"])
    balances.update({"softening/" + k: n for k, n in washed["closure_mol"].items()})
    balances.update({"chain/" + k: n for k, n in owner["closure_mol"].items()})
    wash = getattr(fs, "regeneration_wash", {})
    retained_li = (
        {
            "lithium returned in organic": value(fs.boundary["lithium-carrier"]) * v,
            "lithium lost with organic": extracted["organic_entrained_lithium"],
        }
        if "organic_entrained_lithium" in extracted
        else {}
    )
    residual_balance = (
        "residual organic lithium" if retained_li else "regeneration lithium discharge"
    )
    balances[residual_balance] = (
        value(fs.strip.regeneration_li - fs.strip.organic_out["lithium-carrier"])
        + math.fsum(retained_li.values())
        + (value(wash["Li"]) if "Li" in wash else 0.0)
    )
    balances["regeneration lithium separator"] = value(
        fs.regenerated.lithium_discharge_state[0].flow_mol_comp["Li"]
        - fs.strip.regeneration_li
    )
    if aqueous_return is not None:
        balances.update(aqueous_return["residuals_mol_per_raw_l"])
    for b in (fs.scrub, fs.strip, fs.carbonation):
        for c in b.component_data_objects(Constraint, active=True):
            if c.equality:
                balances[c.name] = value(c.body - c.lower)
    final = result["outlet_mol_per_nominal_l"]
    raffinate = dict(result["feed"]["model_feed"])
    raffinate.update(
        {
            records.SPECIES_LABELS[s]: final[s] * v
            for s in model.case.chemistry.supports[0]
        }
    )
    removed_acid = actual["gross_strip_acid_mol"] - actual["fresh_strip_acid_mol"]
    recovered_acid = removed_acid if case.process_assumptions["acid_recovery"] else 0.0
    balances["strip acid recovery"] = removed_acid - recovered_acid
    r7 = references.check_r7(
        result["feed"],
        raffinate,
        balance_residuals_mol_per_raw_l=result["balance_residuals_mol_per_raw_l"],
        balance_inventory_mol_per_raw_l=result["balance_inventory_mol_per_raw_l"],
        strict_certificate=result["strict_certificate"],
    )
    closure = owner["closure_relative_residuals"]
    if max(closure.values()) > references.RELATIVE_CLOSURE_TOLERANCE:
        r7["failures"].append(
            "connected chain balance exceeds relative closure tolerance"
        )
    stripped = {e: value(fs.strip.metals[e]) for e in ("Li", "Na")}
    physical = {
        "washed extraction feed": result["feed"]["physical_feed"],
        "physical raffinate": r7["physical_raffinate"],
        "saponified organic input": {s: n * v for s, n in model.case.feeds[1].items()},
        "loaded organic": {s: final[s] * v for s in model.case.chemistry.supports[1]},
        "saponification NaOH input": {
            "Na": value(fs.saponification.naoh_mol),
            "OH": value(fs.saponification.naoh_mol),
        },
        "scrub HCl input": {
            "H": actual["scrub_acid_mol"],
            "Cl": actual["scrub_acid_mol"],
        },
        "scrub waste": {e: value(fs.scrub.waste[e]) for e in ("Li", "Na")}
        | {
            "H": (
                0.0
                if stoichiometric_scrub
                else actual["scrub_acid_mol"]
                - sum(value(n) for n in fs.scrub.waste.values())
            ),
            "Cl": actual["scrub_acid_mol"],
        },
        "gross strip HCl input": {
            "H": actual["gross_strip_acid_mol"],
            "Cl": actual["gross_strip_acid_mol"],
        },
        "recovered unused strip HCl": {"H": recovered_acid, "Cl": recovered_acid},
        "strip liquor before neutralization": stripped
        | {
            "H": actual["neutralization_naoh_mol"],
            "Cl": actual["fresh_strip_acid_mol"],
        },
        "regeneration lithium discharge": {"Li": value(fs.strip.regeneration_li)},
        "neutralization NaOH input": {
            "Na": actual["neutralization_naoh_mol"],
            "OH": actual["neutralization_naoh_mol"],
        },
        "carbonation soda ash input": {
            "Na": 2 * value(fs.carbonation.carbonate_mol),
            "C": value(fs.carbonation.carbonate_mol),
        },
        "Li2CO3 product": {
            "Li": 2 * actual["product_li2co3_mol"],
            "C": actual["product_li2co3_mol"],
        },
        "mother liquor": {
            e: value(fs.carbonation.mother[e]) for e in ("Li", "Na", "C")
        },
        "mother liquor purge": {
            e: value(fs.carbonation.purge[e]) for e in ("Li", "Na", "C")
        },
        "mother liquor recycle": {
            e: value(fs.carbonation.mother[e] - fs.carbonation.purge[e])
            for e in ("Li", "Na", "C")
        },
    }
    if washed.get("front_end"):
        physical.update(
            {
                "front-end " + ("internal wash return" if s == "wash" else s): a
                for s, a in washed["front_end"]["streams_mol_per_raw_l"].items()
            }
        )
    for name, state in (
        ("organic loss", fs.organic_loss.loss_state[0]),
        ("regenerated organic", fs.organic_loss.retained_state[0]),
    ):
        physical[name] = {
            j: value(state.flow_mol_comp[j])
            for j in ("BTA_total", "TOPO_total", "diluent")
        }
    if retained_li:
        physical["organic loss"]["Li"] = retained_li["lithium lost with organic"]
        physical["regenerated organic"]["Li"] = retained_li[
            "lithium returned in organic"
        ]
    physical["organic make-up input"] = {
        label: value(fs.organic_makeup.fresh_state[0].flow_mol_comp[j])
        for label, j in (
            ("HBTA", "BTA_total"),
            ("TOPO", "TOPO_total"),
            ("diluent", "diluent"),
        )
    }
    margins = {
        c.name: {
            "lower": None if c.lower is None else value(c.body - c.lower),
            "upper": None if c.upper is None else value(c.upper - c.body),
        }
        for c in model.component_data_objects(Constraint, active=True)
        if not c.equality
    }
    if aqueous_return is not None:
        result["mother_liquor_return"] = aqueous_return
        if (
            max(aqueous_return["relative_residuals"].values())
            > references.RELATIVE_CLOSURE_TOLERANCE
        ):
            r7["failures"].append(
                "mother liquor return exceeds relative closure tolerance"
            )
        physical["external mother liquor bleed"] = aqueous_return["bleed_mol_per_raw_l"]
        physical["mother liquor returned"] = aqueous_return["returned_mol_per_raw_l"]
        physical["mother liquor conditioning CO2"] = {
            "C": aqueous_return["conditioned"]["CO2"]
        }
        loop = fs.mother_liquor_return
        if hasattr(loop, "acid_liquor"):
            physical["scrub waste"] = {e: value(n) for e, n in loop.scrub_waste.items()}
            if stoichiometric_scrub:
                physical["scrub waste"]["H"] = 0.0
            physical["scrub liquor returned"] = aqueous_return[
                "scrub_returned_mol_per_raw_l"
            ]
            if wash:
                physical["regeneration wash returned"] = aqueous_return[
                    "wash_returned_mol_per_raw_l"
                ]
            physical["conditioning NaOH input"] = {
                "Na": aqueous_return["conditioned"]["NaOH_mol"]
            }
            physical["conditioning HCl input"] = {
                "Cl": aqueous_return["conditioned"]["HCl31_kg"]
                / flowsheet.MASS_KG_PER_MOL["HCl31"]
            }
            fresh = model.case.physical_feed["model_feed"]
            for e in ("Li", "Na", "Cl"):
                species = next(
                    s for s in model.case.feeds[0] if records.SPECIES_LABELS[s] == e
                )
                balances[f"conditioning inlet/{e}"] = (
                    v * value(fs.boundary[species])
                    - fresh[e]
                    - aqueous_return["conditioned"][e]
                )
            result["extraction_feed_sodium_increase_mol_per_raw_l"] = aqueous_return[
                "conditioned"
            ]["Na"]
        conditioned = aqueous_return["conditioned"]
        bleed = aqueous_return["bleed_mol_per_raw_l"]
        balances["external chloride after softening"] = math.fsum(
            (
                model.case.physical_feed["physical_feed"]["Cl"],
                actual["scrub_acid_mol"],
                actual["fresh_strip_acid_mol"],
                conditioned["HCl31_kg"] / flowsheet.MASS_KG_PER_MOL["HCl31"],
                value(wash["Cl"]) if "Cl" in wash else 0.0,
                -r7["physical_raffinate"]["Cl"],
                -physical["scrub waste"]["Cl"],
                -bleed["Cl"],
            )
        )
        balances["recycle water after conditioning"] = (
            v - washed["feed_l"]
        ) / brines.WATER_MOLAR_MASS_KG - conditioned["H2O"]
        if not hasattr(loop, "acid_liquor"):
            result["uncharacterized_recycle"] = {
                "scrub waste": {
                    "li_upper_bound_mol_per_raw_l": physical["scrub waste"]["Li"],
                    "missing": "scrub dilution water and the resulting conditioning volume",
                },
                "regeneration discharge": {
                    "li_upper_bound_mol_per_raw_l": value(fs.strip.regeneration_li),
                    "missing": "counterions, carrier water and conditioning reagent inventory",
                },
            }
    return complete_reporting(
        result
        | {
            "softening": softening,
            "case": case.name,
            "full_process": owner | actual,
            "R7": r7,
            "balance_residuals_mol_per_raw_l": balances,
            "physical_streams_mol_per_raw_l": physical,
            "softening_streams_elements_mol_per_raw_l": {
                k: washed[k]
                for k in ("raw_mol", "cake_mol", "solid_mol", "wash_elements_mol")
            }
            | {"reagent_elements_mol": washed["reagent_elements_mol"]},
            "owner_differences": differences,
            "owner_relative_residuals": owner_relative,
            "prepared_organic_max_difference_mol_per_raw_l": prepared,
            "prepared_organic_relative_residuals": prepared_relative,
            "idaes_costing_reconciliation": reconciliation,
            "inequality_margins": margins,
            "unit_enumeration_selected": case.unit_selection,
            "labels": [s for s in result["labels"] if "no full-process solve" not in s]
            + [
                "fixed-design model prediction and numerical replay; no physical validation",
                "#176 accounts per kg Li in Li2CO3; capital, labour and energy excluded",
                "scrub/strip laboratory fractions transferred to produced water; no finished-product assay",
                (
                    "downstream H/O and regeneration counterions unquantified in the #176 accounting"
                    if "scrub_return" not in assumptions
                    else "scrub liquor and regeneration lithium accounted on the #511 basis"
                ),
                case.process_assumptions.get("organic_loss_provenance")
                or case.process_assumptions["entrainment_provenance"],
            ],
        },
        fs,
    )


def nominal_water(fs, washed, gross_strip_water, concentrate_water, *, gap_bound=0.0):
    """Named #447 water accounts on the existing HBTA strip and carbonation basis."""
    mw = brines.WATER_MOLAR_MASS_KG
    carrier = flowsheet.HCL_MOLAR_MASS_KG * (1 / flowsheet.hcl_stock_fraction() - 1)
    g, c = gross_strip_water, concentrate_water
    s = carrier * value(fs.strip.fresh_acid_mol)
    projected = c > g and c - g <= gap_bound
    if projected:
        c = g
    r, bleed, trim = g - c, max(0.0, s - c), max(0.0, c - s)
    if not 0 <= c <= g or not 0 <= bleed <= r or not 0 <= s < g:
        raise ValueError(
            f"Incompatible nominal HBTA strip water preparation: gross={g}, carbonation={c}, HCl water={s}, "
            f"gap bound={gap_bound} kg/raw L"
        )
    neutral = value(fs.neutralization.excluded_reaction_water_kg)
    regeneration = value(fs.saponification.naoh_mol) * mw
    softening_stock = carrier * washed["reagent_mol"]["HCl"]
    scrub_stock = carrier * value(fs.scrub.acid_mol)
    numeric = {
        "softening HCl stock carrier": softening_stock,
        "washed-liquor to raffinate water projection": softening_stock,
        "scrub HCl stock carrier": scrub_stock,
        "fresh strip HCl stock carrier": s,
        "fresh strip trim": trim,
        "concentrator feed water": g,
        "concentrator separated water": r,
        "concentrator clean-water bleed": bleed,
        "concentrator water returned to strip": r - bleed,
        "concentrate water to carbonation": c,
        "neutralization mixer outlet water": g + neutral,
        "neutralization reaction-water projection": neutral,
        "saponification reaction-water discharge": regeneration,
        "strip mixer water closure": math.fsum((s, trim, r, -bleed, -g)),
        "external downstream water closure": math.fsum(
            (
                softening_stock,
                scrub_stock,
                s,
                trim,
                neutral,
                regeneration,
                -softening_stock,
                -scrub_stock,
                -neutral,
                -regeneration,
                -bleed,
                -c,
            )
        ),
    }
    if projected:
        numeric["concentrator feed minus concentrate before projection"] = (
            gross_strip_water - concentrate_water
        )
        numeric["concentrator gap numerical bound"] = gap_bound
    symbolic = {
        "fresh scrub dilution": (0.0, "U_s"),
        "scrub wastewater": (scrub_stock, "U_s"),
        "recovered strip acid carrier to mixer": (0.0, "U_r"),
        "recovered strip acid carrier from separator": (0.0, "U_r"),
        "gross strip aqueous water to recovery": (g, "U_r"),
    }
    return {
        k: {"kg_per_raw_l": n, "basis": "#447 nominal water accounting"}
        for k, n in numeric.items()
    } | {
        k: {
            "kg_per_raw_l": None,
            "known_kg_per_raw_l": n,
            "unquantified_kg_per_raw_l": symbol,
            "basis": "#447 unmeasured, nonnegative water amount",
        }
        for k, (n, symbol) in symbolic.items()
    }


def complete_reporting(result, fs):
    """Expose known #176 inventories and washed-feed coverage without rerunning chemistry."""
    washed = result["softening"][result["case"]]
    unit = result["full_process"]
    physical = result["physical_streams_mol_per_raw_l"]
    purge_cl = unit["fresh_strip_acid_mol"]
    mother_cl = unit["mother_nacl_mol_kg"] * unit["reactor_water_kg"]
    for name, chloride in (
        ("mother liquor", mother_cl),
        ("mother liquor purge", purge_cl),
        ("mother liquor recycle", mother_cl - purge_cl),
    ):
        physical[name]["Cl"] = chloride
    negative = {
        f"{name}/{s}": n
        for name, stream in physical.items()
        for s, n in stream.items()
        if not math.isfinite(n) or n < 0
    }
    if negative:
        raise RuntimeError(
            f"Negative or nonfinite physical full-process stream: {negative}"
        )
    net, circulating = unit["fresh_water_kg"], unit["reactor_water_kg"]
    result["water_streams"] = {
        "raw feed": {
            "kg_per_raw_l": result["softening"]["raw_feed"]["water_kg"],
            "basis": "source-record water mass; brines.raw_feed",
        },
        "softening wash input": {
            "kg_per_raw_l": washed["wash_water_mol"] * brines.WATER_MOLAR_MASS_KG,
            "basis": "pure wash water, 1 kg/L; Reaktoro H2O molar mass",
        },
        "washed aqueous H2O species": {
            "kg_per_raw_l": washed["aqueous_species_mol"]["H2O"]
            * brines.WATER_MOLAR_MASS_KG,
            "basis": "retained Reaktoro H2O species; distinct from analytical water component",
        },
        "gross strip liquor": {
            "kg_per_raw_l": value(
                fs.strip_liquid.properties_out[0].flow_mol_phase_comp["Liq", "H2O"]
            )
            * 3600
            * brines.WATER_MOLAR_MASS_KG,
            "basis": "#176 nominal strip-water accounting, 1 kg/L at organic/aqueous 10",
        },
        "strip water recycle": {
            "kg_per_raw_l": value(
                fs.concentration.recycle_state[0].flow_mol_comp["H2O"]
            )
            * brines.WATER_MOLAR_MASS_KG,
            "basis": "#176 declared strip-water recycle; energy/equipment excluded",
        },
        "net water to carbonation": {
            "kg_per_raw_l": net,
            "basis": "#176 fresh stripped Li / concentrate_li_mol_kg; not external fresh water",
        },
        "mother liquor": {
            "kg_per_raw_l": circulating,
            "basis": "#176 reactor water at fixed mother recycle",
        },
        "mother liquor purge": {
            "kg_per_raw_l": net,
            "basis": "#176 net water leaves in the mother purge",
        },
        "mother liquor recycle": {
            "kg_per_raw_l": circulating - net,
            "basis": "#176 circulating water minus purge water",
        },
        **{
            name: {"kg_per_raw_l": None, "basis": "not quantified by #176"}
            for name in (
                "scrub water",
                "recovered acid water",
                "cake liquid H2O species",
                "solid H2O species",
                "Li2CO3 product moisture",
                "organic water",
            )
        },
    }
    if result["water_streams"]["gross strip liquor"]["kg_per_raw_l"] > 0.0:
        result["water_streams"].update(
            nominal_water(
                fs,
                washed,
                result["water_streams"]["gross strip liquor"]["kg_per_raw_l"],
                net,
                gap_bound=result["solve"].get(
                    "strip_water_gap_bound_kg_per_raw_l", 0.0
                ),
            )
        )
    feed = result["feed"]
    if washed.get("front_end"):
        result["water_streams"]["front-end fresh water"] = dict(
            kg_per_raw_l=washed["front_end"]["water_input_kg_per_raw_l"],
            basis="H-D0 V1/V7; wash return is internal",
        )
    record = records.SOLVENTS[result.get("solvent", "C")]
    mixed_feed = "mother_liquor_return" in result
    volume = feed["washed_feed_l_per_raw_l"] if mixed_feed else washed["feed_l"]
    inlet_basis = (
        "mixed extraction feed after mother-purge return"
        if mixed_feed
        else "softened, washed aqueous inlet"
    )
    molarity_basis = "mol/L mixed aqueous" if mixed_feed else "mol/L washed aqueous"
    result["calibration_coverage"] = [
        {
            "quantity": quantity,
            "value": number,
            "unit": unit_name,
            "basis": (
                inlet_basis
                if quantity != "process pH"
                else "softened, washed aqueous inlet"
            )
            + "; "
            + basis,
            "source_owner": (
                record["feed_owner"]
                if quantity != "process pH"
                else "analyses.prototypes.hbta_topo_ms2_prototype.scripts.countercurrent:acidity_at_ph"
            ),
            "chemistry_owner": record["chemistry_owner"],
            "coverage_owner": record["domain_owner"],
            "comparison": "physical calibration coverage unverified",
            "comparison_basis": "existing owner establishes no quantitative physical-calibration bounds for arbitrary brine; "
            "source-data extrema and numerical interpolation are separate",
        }
        for quantity, number, unit_name, basis in (
            (
                "projected Li",
                feed["model_feed"]["Li"] / volume,
                molarity_basis,
                "owner model projection divided by the inlet volume",
            ),
            (
                "projected Na",
                feed["model_feed"]["Na"] / volume,
                molarity_basis,
                "owner model projection divided by the inlet volume",
            ),
            (
                "process pH",
                washed["pH"],
                "dimensionless",
                "retained softening pH conditioning; separate from raw measured pH",
            ),
        )
    ]
    return result


def strip_preparation(acid, volume_l):
    """Prepared dilute HCl at the #447 nominal density of 1 kg/L."""
    active = acid * flowsheet.HCL_MOLAR_MASS_KG
    stock = active / flowsheet.hcl_stock_fraction()
    dilution = volume_l - stock
    if value(dilution) < 0:
        raise ValueError("HCl stock mass exceeds prepared strip solution mass")
    return {
        "feed_volume_l": volume_l,
        "outlet_volume_l": volume_l,
        "acid_mol": acid,
        "hcl_mol_l": acid / volume_l,
        "active_hcl_kg": active,
        "hcl_stock_kg": stock,
        "stock_water_kg": stock - active,
        "fresh_dilution_water_kg": dilution,
        "strip_liquor_water_kg": dilution + stock - active,
    }


def cleanup(stripped, acid, assumptions, *, preparation=None):
    """Exact-stoichiometry complete Mg/Ca/Sr removal; Li carbonate co-precipitation is excluded by assumption."""
    mg, ca, sr = (stripped[e] for e in ("Mg", "Ca", "Sr"))
    free_h = acid - sum(d2_stage.rc.ION[e][2] * n for e, n in stripped.items())
    naoh, soda = free_h + 2 * mg, ca + sr
    before = {"Li": stripped["Li"], "Na": stripped["Na"] + naoh + 2 * soda, "Cl": acid}
    water = (
        stripped["Li"] / assumptions["concentrate_li_mol_kg"]
        if preparation is None
        else preparation["strip_liquor_water_kg"] + free_h * brines.WATER_MOLAR_MASS_KG
    )
    mass = water + sum(n * d2_stage.owner.MASSES[e] for e, n in before.items())
    atomic = brines.MOLAR_MASS
    dry = (
        mg * (atomic["Mg"] + 2 * (atomic["O"] + atomic["H"]))
        + ca * (atomic["Ca"] + atomic["C"] + 3 * atomic["O"])
        + sr * (atomic["Sr"] + atomic["C"] + 3 * atomic["O"])
    ) / 1000
    washes = assumptions["wash_volumes"]
    held, fraction, loss = downstream.held_liquid_loss(
        dry, mass, assumptions["moisture"], washes
    )
    cake = {e: loss * n for e, n in before.items()}
    clean = {e: (1 - loss) * n for e, n in before.items()}
    solid = {"Mg": mg, "Ca": ca, "Sr": sr, "C": soda}
    incoming = dict(stripped, Cl=acid, C=soda)
    incoming["Na"] += naoh + 2 * soda
    rows = {
        e: (
            value(n),
            -value(clean.get(e, 0.0)),
            -value(cake.get(e, 0.0)),
            -value(solid.get(e, 0.0)),
        )
        for e, n in incoming.items()
    }
    rows["charge"] = (value(clean["Li"]), value(clean["Na"]), -value(clean["Cl"]))
    closure, cleanup_relative = references.closure_residuals(rows)
    if max(cleanup_relative.values()) > references.RELATIVE_CLOSURE_TOLERANCE:
        raise RuntimeError(
            f"Ideal cleanup exceeds relative closure tolerance: {closure}; {cleanup_relative}"
        )
    charge = closure.pop("charge")
    concentrated = (
        water
        if preparation is None
        else clean["Li"] / assumptions["concentrate_li_mol_kg"]
    )
    water_streams = {}
    if preparation is not None:
        # Separate screening densities (cleanup liquor and pure wash water), both 1 kg/L.
        held_l = held / 1.0
        wash = washes * held_l * 1.0
        cake_water = loss * water + (fraction - loss) * water
        wash_return = fraction * water + wash - cake_water
        filtrate = (1 - fraction) * water + wash_return
        excess = filtrate - concentrated

        def positive(x):
            return (
                Expr_if(IF=x > 0.0, THEN=x, ELSE=0.0)
                if hasattr(x, "is_expression_type")
                else max(x, 0.0)
            )

        water_streams = {
            "post_precipitation_water_kg": water,
            "neutralization_reaction_water_kg": free_h * brines.WATER_MOLAR_MASS_KG,
            "post_precipitation_liquor_l": mass / 1.0,
            "held_liquor_l": held_l,
            "held_liquor_fraction": fraction,
            "fresh_wash_water_kg": wash,
            "final_cake_water_kg": cake_water,
            "recovered_wash_water_kg": wash_return,
            "recovered_wash_mol": {e: (fraction - loss) * n for e, n in before.items()},
            "combined_filtrate_water_kg": filtrate,
            "concentrator_vapor_kg": positive(excess),
            "concentrator_trim_water_kg": positive(-excess),
        }
    return {
        "naoh_mol": naoh,
        "na2co3_mol": soda,
        "unconsumed_hcl_mol": free_h,
        "dry_sludge_kg": dry,
        "wet_sludge_kg": dry / (1 - assumptions["moisture"]),
        "concentrate_water_kg": concentrated,
        "liquor_kg": mass,
        "held_liquid_kg": held,
        "solute_loss_fraction": loss,
        "cake_mol": cake,
        "solid_mol": solid,
        "cleaned_mol": clean,
        "closure_mol": closure,
        "charge_mol": charge,
        "li_coprecipitation_bound_fraction": 2 * soda / stripped["Li"],
        **water_streams,
    }


ACTIVE = {
    "BuPhen": "BuPhen_loss_kg_m3",
    "D2EHDTPA": "D2EHDTPA_loss_kg_m3",
}  # #339 decision 1 active set
ACCOUNT_RELATIVE_LIMIT = (
    1e-9  # #339 check 8: connected accounts against the independent recomputation
)


def accounts(strip, assumptions, feed_li, *, aqueous_return=None):
    """Operating cost outside the active set (C_r) on product Li, and the unpriced BuPhen and D2EHDTPA losses."""
    stripped = {
        e: strip[f"strip_{e}_mol_L_feed"] for e in ("Li", "Na", "Mg", "Ca", "Sr")
    }
    acid = strip["strip_HCl_mol_L_feed"]
    preparation = (
        strip_preparation(acid, strip["strip_outlet_volume_l_per_raw_l"])
        if "strip_aqueous_to_organic" in assumptions
        else None
    )
    cleaned = cleanup(stripped, acid, assumptions, preparation=preparation)
    carbon = downstream.accounts(
        dict(cleaned["cleaned_mol"], H=0.0, C=0.0), assumptions
    )
    case = strip["case"]
    octanol = float(
        flowsheet._row(
            "data/reference/tea/extractant_price_register.csv",
            "component_id",
            "1_octanol",
        )["price_usd_kg"]
    )
    masses = {
        "regeneration_NaOH": strip["NaOH_mol_L_feed"]
        * flowsheet.MASS_KG_PER_MOL["NaOH"],
        "strip_HCl31": (
            preparation["hcl_stock_kg"]
            if preparation
            else acid * flowsheet.MASS_KG_PER_MOL["HCl31"]
        ),
        "octanol_dissolution": strip["octanol_dissolved_kg_m3"] / 1000,
        "octanol_entrainment": strip["octanol_entrained_kg_m3"] / 1000,
        "diluent": strip["dodecane_loss_kg_m3"] / 1000,
        "cleanup_NaOH": cleaned["naoh_mol"] * flowsheet.MASS_KG_PER_MOL["NaOH"],
        "cleanup_Na2CO3": cleaned["na2co3_mol"] * flowsheet.MASS_KG_PER_MOL["Na2CO3"],
        "sludge": cleaned["wet_sludge_kg"],
        "carbonation_Na2CO3": carbon["carbonation_na2co3_mol"]
        * flowsheet.MASS_KG_PER_MOL["Na2CO3"],
    }
    if aqueous_return is not None:
        masses["mother_conditioning_HCl31"] = aqueous_return["conditioned"]["HCl31_kg"]
    prices = {
        k: (
            0.285
            if "NaOH" in k
            else (
                0.100
                if "HCl" in k
                else (
                    (0.35 if case == "base" else 0.20)
                    if "Na2CO3" in k
                    else (
                        (0.05 if case == "base" else 0.03)
                        if k == "sludge"
                        else (
                            assumptions["diluent_usd_kg"] if k == "diluent" else octanol
                        )
                    )
                )
            )
        )
        for k in masses
    }
    costs = {k: 1000 * m * prices[k] for k, m in masses.items()}
    li_kg_m3 = 2 * carbon["product_li2co3_mol"] * d2_stage.owner.MASSES["Li"] * 1000
    total = sum(costs.values())
    active = {k: strip[key] / 1000 for k, key in ACTIVE.items()}
    return (
        carbon
        | ({"strip_preparation": preparation} if preparation else {})
        | {
            "case": case,
            "assumptions": assumptions,
            "cleanup": cleaned,
            "stripped_mol": stripped,
            "mass_kg_per_l": masses,
            "prices_usd_kg": prices,
            "price_source": "Lithium #214 price table; source-period nominal USD; EIA diluent analogue unrounded",
            "cost_usd_m3": costs,
            "cost_usd_kg_li": {
                k: n / li_kg_m3 if li_kg_m3 else None for k, n in costs.items()
            },
            "operating_usd_kg_li": total / li_kg_m3 if li_kg_m3 else None,
            "li_product_kg_m3": li_kg_m3,
            "raw_li_recovery": 2 * carbon["product_li2co3_mol"] / feed_li,
            **flowsheet.rule_accounts(case, active, total / 1000, li_kg_m3 / 1000),
            "claim": "conditional on ideal complete cleanup and no Li2CO3 co-precipitation; no purity claim; "
            "BuPhen and D2EHDTPA unpriced; capital, labour and energy excluded",
        }
    )


def _connect_d2_strip(model, case, recycle_assumptions, ratio_bounds):
    """Strip the loaded organic and, when requested, return the residual complexes."""
    fs, rc = model.fs, d2_stage.rc
    n = len(fs.stages)
    org = fs.stage[1].outlet
    complexes = {e: s for e, s in dict(rc.COMPLEX, Na="naa").items() if s in org}
    ions = {e: rc.ION[e][0] for e in complexes}
    charges = {e: rc.ION[e][2] for e in complexes}
    released = {
        e: {
            "ha": rc.MOIETIES["A"][s],
            **({"buphen": rc.MOIETIES["B"][s]} if e == "Li" else {}),
        }
        for e, s in complexes.items()
    }
    fractions = d2_stage.owner.BASIS["strip_fractions"][case] | (
        recycle_assumptions or {}
    ).get("strip_fractions", {})
    if any(not 0 <= f <= 1 for f in fractions.values()):
        raise ValueError("Strip transfer fractions must be between zero and one")
    spectators = ("diluent",) if recycle_assumptions is not None else ()
    strip = downstream.fixed_fraction_strip(
        fs,
        "strip",
        complexes,
        ions,
        charges,
        released,
        fractions,
        spectators=spectators,
    )
    raffinate_loss = getattr(
        fs,
        "raffinate_entrained_organic",
        dict.fromkeys(model.case.chemistry.supports[1], 0.0),
    )
    strip_feed = {
        s: org[s] - (raffinate_loss[s] if n == 1 else 0.0)
        for s in model.case.chemistry.supports[1]
    }
    inlet = strip.unit.mscontactor.organic_inlet_state[0].flow_mol_comp
    strip.loaded = Constraint(
        fs.loaded_properties.component_list,
        rule=lambda b, s: inlet[s] == strip_feed.get(s, 0.0),
    )
    strip.acid_mol = Expression(
        expr=sum(charges[e] * strip_feed[s] for e, s in complexes.items())
    )
    strip.acid = Constraint(
        ("hydrogen-cation", "chloride-anion"),
        rule=lambda b, s: strip.unit.mscontactor.aqueous_inlet_state[0].flow_mol_comp[s]
        == strip.acid_mol,
    )
    strip.metals = Expression(
        tuple(complexes), rule=lambda b, e: strip.aqueous_out[ions[e]]
    )
    # Strip precedes the cleanup expressions, so initialize its linear acid exchange first.
    variables = ComponentSet(
        v for v in strip.component_data_objects(Var) if not v.fixed
    )
    equations = [
        c for c in strip.component_data_objects(Constraint, active=True) if c.equality
    ]
    block = create_subsystem_block(equations, list(variables))
    with TemporarySubsystemManager(to_fix=list(block.input_vars.values())):
        solve_strongly_connected_components(block)
    if recycle_assumptions is None:
        return
    fs.organic_recycle = recycle = Block()
    entrainment = recycle_assumptions["entrainment_l_per_l"]
    raffinate_l = entrainment * fs.aqueous_volume
    volume = fs.design.organic_volume - raffinate_l
    recycle.loaded_volume_l = Expression(expr=volume)
    ratio_name = "strip_aqueous_to_organic"
    nominal = ratio_name in recycle_assumptions
    ratio = recycle_assumptions.get(ratio_name)
    if ratio_bounds is not None:
        if ratio is None or not 0 < ratio_bounds[0] <= ratio <= ratio_bounds[1]:
            raise ValueError("Initial strip A/O must lie within its positive bounds")
        recycle.strip_aqueous_to_organic = Var(bounds=ratio_bounds, initialize=ratio)
        recycle.strip_aqueous_to_organic.fix()
        ratio = model.case.decisions[ratio_name] = recycle.strip_aqueous_to_organic
    outlet_l = (
        volume * ratio
        if nominal
        else d2_stage.owner.historical_strip_volume(
            recycle_assumptions, strip.metals["Li"]
        )
    )
    recycle.strip_entrained_volume_l = Expression(expr=entrainment * outlet_l)
    strip_l = recycle.strip_entrained_volume_l
    if nominal:
        model.case.process_assumptions = recycle_assumptions
        prepared = strip_preparation(strip.acid_mol, outlet_l)
        strip.preparation = Expression(tuple(prepared), initialize=prepared)
        strip.dilution_nonnegative = Constraint(
            expr=strip.preparation["fresh_dilution_water_kg"] >= 0.0
        )
        if limit := recycle_assumptions.get("strip_hcl_limit_mol_l"):
            strip.acid_strength = Constraint(expr=strip.acid_mol <= limit * outlet_l)
        recycle.entrainment_feasible = Constraint(expr=strip_l <= volume)
    recycle.strip_loss = Expression(
        strip.organic_out.index_set(),
        rule=lambda b, s: strip.organic_out[s] * strip_l / volume,
    )
    recycle.returned = Expression(
        strip.organic_out.index_set(),
        rule=lambda b, s: strip.organic_out[s] - b.strip_loss[s],
    )
    recycle.regeneration_naoh = Expression(
        expr=fs.boundary["naa"] - recycle.returned["naa"]
    )
    if nominal:
        recycle.fresh_acid_form_sites = Expression(
            expr=sum(
                rc.MOIETIES["A"].get(s, 0.0) * fs.boundary[s]
                for s in model.case.chemistry.supports[1]
            )
            - recycle.returned["ha"]
            - sum(charges[e] * recycle.returned[s] for e, s in complexes.items())
        )
        recycle.regeneration_water_kg = Expression(
            expr=recycle.regeneration_naoh * brines.WATER_MOLAR_MASS_KG
        )
    recirculated = [s for e, s in complexes.items() if e != "Na" and fractions[e] < 1]
    for s in recirculated:
        fs.boundary[s].unfix()
        fs.boundary[s].set_value(value(recycle.returned[s]))
    recycle.metals = Constraint(
        recirculated, rule=lambda b, s: fs.boundary[s] == b.returned[s]
    )
    for s in ("naa", "buphen"):
        calculate_variable_from_constraint(fs.boundary[s], fs.design.organic_inlet[s])


def _connect_d2_cleanup(model, initial, assumptions):
    """Connect ideal cleanup and common carbonation to the D2EHDTPA/BuPhen strip."""
    fs, strip = model.fs, model.fs.strip
    if model.case.returns_aqueous:
        mother_liquor_return.mix(
            model,
            assumptions["mother_liquor_return"],
            initial,
            stages_per_nominal_litre=False,
        )
        if model.case.raiguel_recipe:
            ratio = model.case.decisions["O_A"]
            ratio.unfix()  # S is the independent control. O/A also follows the mixed Li in fixed replays.
            fs.design.site_concentration.activate()
            calculate_variable_from_constraint(ratio, fs.design.site_concentration)
        # Retained organic profiles were charged against mixed-feed lithium.
        for name, equation in fs.design.ligand_totals.items():
            calculate_variable_from_constraint(fs.parameters[name], equation)
        for species, equation in fs.design.organic_inlet.items():
            calculate_variable_from_constraint(fs.boundary[species], equation)
    fs.cleanup = Block()
    amounts = d2_stage.strip_accounts(
        {f"strip_{e}_mol_L_feed": n for e, n in strip.metals.items()},
        model.case.solvent,
    )
    preparation = getattr(strip, "preparation", None)
    cleaned = cleanup(
        {e: amounts[f"strip_{e}_mol_L_feed"] for e in ("Li", "Na", "Mg", "Ca", "Sr")},
        strip.acid_mol,
        assumptions,
        preparation=preparation,
    )
    for key in ("naoh_mol", "na2co3_mol", "wet_sludge_kg", "solute_loss_fraction"):
        fs.cleanup.add_component(key, Expression(expr=cleaned[key]))
    fs.cleanup.liquor = Expression(
        ("Li", "Na", "Cl"), rule=lambda b, e: cleaned["cleaned_mol"][e]
    )
    if preparation is not None:
        water = {
            k: n
            for k, n in cleaned.items()
            if k.endswith("_water_kg") or k == "concentrator_vapor_kg"
        }
        fs.cleanup.water = Expression(tuple(water), initialize=water)
    model.case.process_assumptions = assumptions
    _connect_carbonation(
        fs, dict(fs.cleanup.liquor.items(), H=0.0, C=0.0), assumptions, initial
    )
    for e, n in cleaned["cleaned_mol"].items():
        fs.carbonation.mixer.concentrate_state[0].flow_mol_comp[e].set_value(value(n))
    fs.carbonation.mixer.concentrate_state[0].flow_mol_comp["H2O"].set_value(
        value(cleaned["cleaned_mol"]["Li"])
        / assumptions["concentrate_li_mol_kg"]
        / brines.WATER_MOLAR_MASS_KG
    )
    fs.carbonation.mixer.concentrate_state[0].flow_mol_comp["C"].set_value(0.0)
    downstream.initialize(fs, initial, assumptions["mother_recycle"])
    # Design-dependent accounts (#342): the shared entrainment on raffinate and strip liquor, octanol, BuPhen,
    # D2EHDTPA and dodecane losses and the saponification NaOH follow the solved design and stage outlets.
    d = model.case.decisions if model.case.decisions is not None else model.case.design
    ratio = fs.design.organic_volume if hasattr(fs, "design") else d["O_A"]
    n = len(fs.stages)
    recycle = getattr(fs, "organic_recycle", None)
    buphen = d["B"] if recycle is not None else fs.boundary["buphen"] / ratio
    naoh = recycle.regeneration_naoh if recycle is not None else fs.boundary["naa"]
    free_b = fs.stage[n].outlet["buphen"] / ratio
    if preparation is not None:
        lost = d2_stage.owner.separated_losses(
            getattr(fs, "raffinate_entrained_organic", {}),
            recycle.strip_loss,
            free_b,
            assumptions["entrainment_l_per_l"] * fs.aqueous_volume
            + recycle.strip_entrained_volume_l,
            aqueous_volume=fs.aqueous_volume,
            buphen_partition=assumptions.get(
                "buphen_partition", d2_stage.owner.BUPHEN_ORGANIC_AQUEOUS_PARTITION
            ),
            octanol_dissolution_fraction=assumptions.get(
                "octanol_dissolution_fraction", 1.0
            ),
            modifier_fractions=assumptions.get(
                "modifier_volume_fractions", d2_stage.owner.HISTORICAL_OCTANOL_FRACTIONS
            ),
        )
    else:
        old_volume = d2_stage.owner.historical_strip_volume(
            assumptions, strip.metals["Li"]
        )
        lost = d2_stage.owner.losses_kg_per_l(
            d2_stage.owner.entrained_l(assumptions, old_volume),
            d["S"],
            ratio,
            buphen,
            0.0,
            free_b,
            fs.boundary["diluent"] / ratio,
            site_basis_li_mol_l=model.case.design["site_basis_li_mol_l"],
        )
    fs.losses = Expression(tuple(lost), rule=lambda b, k: lost[k])
    live = {
        "regeneration_NaOH": naoh * flowsheet.MASS_KG_PER_MOL["NaOH"],
        "strip_HCl31": (
            preparation["hcl_stock_kg"]
            if preparation is not None
            else strip.acid_mol * flowsheet.MASS_KG_PER_MOL["HCl31"]
        ),
        "octanol_dissolution": fs.losses["octanol_dissolution"],
        "octanol_entrainment": fs.losses["octanol_entrainment"],
        "diluent": fs.losses["diluent"],
        "cleanup_NaOH": fs.cleanup.naoh_mol * flowsheet.MASS_KG_PER_MOL["NaOH"],
        "cleanup_Na2CO3": fs.cleanup.na2co3_mol * flowsheet.MASS_KG_PER_MOL["Na2CO3"],
        "sludge": fs.cleanup.wet_sludge_kg,
        "carbonation_Na2CO3": fs.carbonation.carbonate_mol
        * flowsheet.MASS_KG_PER_MOL["Na2CO3"],
    }
    if model.case.returns_aqueous:
        live["mother_conditioning_HCl31"] = fs.mother_liquor_return.conditioned[
            "HCl31_kg"
        ]
        initial = initial | {
            "mass_kg_per_l": initial["mass_kg_per_l"]
            | {"mother_conditioning_HCl31": 0.0},
            "prices_usd_kg": initial["prices_usd_kg"]
            | {"mother_conditioning_HCl31": initial["prices_usd_kg"]["strip_HCl31"]},
        }
    active = {
        "BuPhen": fs.losses["BuPhen_dissolution"] + fs.losses["BuPhen_entrainment"],
        "D2EHDTPA": fs.losses["D2EHDTPA_entrainment"],
    }
    if set(live) != set(initial["mass_kg_per_l"]) or set(active) != set(ACTIVE):
        raise ValueError("every account must be a live expression")
    kg = costing.RAW_L_H * pyunits.kg
    costing.attach(
        fs,
        {
            k: (m * kg, initial["prices_usd_kg"][k] * costing.usd_per(pyunits.kg))
            for k, m in live.items()
        },
        2 * fs.carbonation.product_mol * d2_stage.owner.MASSES["Li"] * kg,
        active={k: m * kg for k, m in active.items()},
    )


def recycle_report(model, result, owner, actual):
    fs, rc = model.fs, d2_stage.rc
    recycle = fs.organic_recycle
    returned = {s: value(n) for s, n in recycle.returned.items()}
    strip_loss = {s: value(n) for s, n in recycle.strip_loss.items()}
    raff_loss = {
        s: value(n) for s, n in getattr(fs, "raffinate_entrained_organic", {}).items()
    }
    recycled = {
        e: returned[s] for e, s in dict(rc.COMPLEX, Na="naa").items() if s in returned
    }
    boundary = result["organic_inlet_mol_per_raw_l"]
    residuals, recycle_relative = references.closure_residuals(
        {s: (boundary[s], -returned[s]) for s in rc.COMPLEX.values() if s in boundary}
    )
    if max(recycle_relative.values()) > references.RELATIVE_CLOSURE_TOLERANCE:
        raise RuntimeError(
            f"Organic recycle exceeds relative closure tolerance: {residuals}; {recycle_relative}"
        )
    naoh = value(recycle.regeneration_naoh)
    external_terms = {}
    for e, s in dict(rc.COMPLEX, Na="naa").items():
        if e not in recycled:
            continue
        ion = rc.ION[e][0]
        external_terms[e] = (
            result["aqueous_inlet_mol_per_raw_l"][ion],
            naoh if e == "Na" else 0.0,
            -result["outlet_mol_per_raw_l"][ion],
            -actual[e],
            -raff_loss.get(s, 0.0),
            -strip_loss[s],
        )
    external, external_relative = references.closure_residuals(external_terms)
    if max(external_relative.values()) > references.RELATIVE_CLOSURE_TOLERANCE:
        raise RuntimeError(
            f"External metal balance exceeds relative closure tolerance: {external}; {external_relative}"
        )
    mm = d2_stage.owner.MOLAR_MASS_KG_MOL
    modifiers = owner["assumptions"].get(
        "modifier_volume_fractions", d2_stage.owner.HISTORICAL_OCTANOL_FRACTIONS
    )
    makeup = {
        "A": owner["active_mass_kg_per_l"]["D2EHDTPA"] / mm["D2EHDTPA"],
        "B": owner["active_mass_kg_per_l"]["BuPhen"] / mm["BuPhen"],
        "diluent": owner["mass_kg_per_l"]["diluent"]
        / ((1 - sum(modifiers.values())) * mm["dodecane"]),
    }
    dissolved_b = result["accounts"]["BuPhen_dissolved_kg_m3"] / (1000 * mm["BuPhen"])
    ligand_terms = {}
    for name, fresh in makeup.items():
        row = rc.MOIETIES[name] | ({"ha": 1.0} if name == "A" else {})
        ligand_terms[name] = (
            fresh,
            -dissolved_b if name == "B" else 0.0,
            *(c * returned.get(s, 0.0) for s, c in row.items()),
            *(-c * boundary.get(s, 0.0) for s, c in row.items()),
        )
    ligand_balance, ligand_relative = references.closure_residuals(ligand_terms)
    if max(ligand_relative.values()) > references.RELATIVE_CLOSURE_TOLERANCE:
        raise RuntimeError(
            f"Organic makeup exceeds relative closure tolerance: {ligand_balance}; {ligand_relative}"
        )
    nominal = {}
    if hasattr(fs.strip, "preparation"):
        row = rc.MOIETIES["A"] | {"ha": 1.0}
        bought = value(recycle.fresh_acid_form_sites)
        returned_ha = returned["ha"]
        errors, regeneration_relative = references.closure_residuals(
            {
                # Purchased sites are the difference of inlet and returned inventories.
                "acid_form_sites": tuple(
                    n
                    for s, c in row.items()
                    for n in (
                        c * boundary.get(s, 0.0),
                        -c * returned.get(s, 0.0),
                        -c * raff_loss.get(s, 0.0),
                        -c * strip_loss.get(s, 0.0),
                    )
                ),
                "newly_saponified_sites": (naoh, -returned_ha, -bought),
            }
        )
        if max(regeneration_relative.values()) > references.RELATIVE_CLOSURE_TOLERANCE:
            raise RuntimeError(
                f"Regeneration exceeds relative closure tolerance: {errors}; {regeneration_relative}"
            )
        incoming = fs.strip.unit.mscontactor.organic_inlet_state[0].flow_mol_comp
        nominal = {
            "loaded_to_strip_mol_per_raw_l": {s: value(n) for s, n in incoming.items()},
            "post_reaction_organic_mol_per_raw_l": {
                s: value(n) for s, n in fs.strip.organic_out.items()
            },
            "loaded_organic_l_per_raw_l": value(recycle.loaded_volume_l),
            "raffinate_entrained_l_per_raw_l": owner["assumptions"][
                "entrainment_l_per_l"
            ]
            * value(fs.aqueous_volume),
            "strip_entrained_l_per_raw_l": value(recycle.strip_entrained_volume_l),
            "fresh_acid_form_sites_mol_per_raw_l": bought,
            "returned_HA_mol_per_raw_l": returned_ha,
            "regeneration_water_kg_per_raw_l": value(recycle.regeneration_water_kg),
            "regeneration_residuals_mol_per_raw_l": errors,
            "regeneration_relative_residuals": regeneration_relative,
            "buphen_exposed_mol_per_raw_l": sum(
                c * value(incoming[s])
                for s, c in rc.MOIETIES["B"].items()
                if s in incoming
            ),
            "raffinate_dissolved_and_replaced_buphen_mol_per_raw_l": dissolved_b,
            "strip_chemical_buphen_loss_mol_per_raw_l": 0.0,
            "organic_purge_l_per_raw_l": 0.0,
        }
    return {
        "strip_li_recovery_fraction": result["accounts"]["R_rec"],
        "organic_recycle": {
            "returned_species_mol_per_raw_l": returned,
            "returned_metals_mol_per_raw_l": recycled,
            "raffinate_entrainment_mol_per_raw_l": raff_loss,
            "strip_entrainment_mol_per_raw_l": strip_loss,
            "regeneration_naoh_mol_per_raw_l": naoh,
            "residual_mol_per_raw_l": residuals,
            "organic_makeup_mol_per_raw_l": makeup,
            "makeup_balance_mol_per_raw_l": ligand_balance,
            "external_metal_balance_mol_per_raw_l": external,
            "relative_residuals": {
                "recycle": recycle_relative,
                "external": external_relative,
                "makeup": ligand_relative,
            },
            **nominal,
        },
    }


def carbonation_checks(
    observed,
    owner,
    cleanup,
    reactor_water,
    assumptions,
    tau,
    *,
    connected_solubility=None,
):
    """Propagate the unscaled equality tolerance on the common raw-litre basis."""
    r = assumptions["mother_recycle"]
    purge = 1 - r
    water = purge * reactor_water
    mw = brines.WATER_MOLAR_MASS_KG
    # Concentrate, mixer, feed arc, recycle split, recycle arc and r times the splitter inlet arc.
    flow = (5 + r) * tau
    w = owner["fresh_water_kg"]
    delta_water = abs(cleanup["Li"] / assumptions["concentrate_li_mol_kg"] - w)
    water_error = delta_water + (flow + tau) * mw
    salt = owner["mother_nacl_mol_kg"]
    cl_error = abs(cleanup["Cl"] - owner["cleanup"]["cleaned_mol"]["Cl"])
    cl_error += flow + tau / (
        brines.MOLAR_MASS["Cl"] / 1000
    )  # Precipitator Cl depletion is in kg/raw L.
    s = owner["li2co3_solubility_mol_kg"]
    if connected_solubility is None:
        connected_solubility = carbonation.saturation_molality(
            assumptions["carbonation_temperature_k"],
            observed["mother_nacl_mol_kg"],
            assumptions,
        )
    ds = abs(connected_solubility - s) + tau
    li_error = abs(cleanup["Li"] - owner["cleanup"]["cleaned_mol"]["Li"])
    # Li generation has its own molar residual and a 2:1 stoichiometry for dissolved Li.
    product = (
        tau + (li_error + flow + purge * tau) / 2 + water * ds + abs(s) * water_error
    )
    bounds = {
        "product_li2co3_mol": product,
        # Salt balance in mol/raw L, divided by the net reactor water mass.
        "mother_nacl_mol_kg": (cl_error + purge * tau + abs(salt) * water_error)
        / water,
        # The concentrate water equation is in mol H2O/raw L.
        "fresh_water_kg": delta_water + tau * mw,
        # C depletion and excess-carbonate equalities, plus the product and water terms.
        "carbonation_na2co3_mol": product
        + flow
        + (1 + purge) * tau
        + water * ds
        + abs(carbonation.EXCESS_CARBONATE_MOL_KG + s) * water_error,
    }
    return {
        k: {
            "difference": n - owner[k],
            "bound": bounds[k] + math.ulp(n) + math.ulp(owner[k]),
        }
        for k, n in observed.items()
    }


def check_carbonation(checks):
    if any(
        (
            row["relative_residual"] > references.RELATIVE_CLOSURE_TOLERANCE
            if "relative_residual" in row
            else not math.isfinite(row["difference"])
            or not math.isfinite(row["bound"])
            or abs(row["difference"]) > row["bound"]
        )
        for row in checks.values()
    ):
        raise RuntimeError(
            f"Connected carbonation comparison exceeds propagated limits: {checks}"
        )


def strip_closure_limits(species, metals, tau):
    rc = d2_stage.rc
    # Each weighted species contributes one material and one reaction-generation residual.
    bounds = {
        name: 2
        * tau
        * sum(
            rc.MOIETIES[name].get(s, 0.0) + (s == "ha" and name == "A") for s in species
        )
        for name in ("A", "B")
    }
    bounds[
        "A"
    ] += tau  # inlet ha is held at zero by the strip.loaded[ha] equality (#466 review)
    bounds["H"] = tau * (1 + 2 * (1 + sum(rc.ION[e][2] for e in metals)))
    return bounds


def _report_d2(model, result, _softening):
    """Recompute cleanup closure, strip ligand inventories and independent operating accounts after solve."""
    fs, rc = model.fs, d2_stage.rc
    assumptions = model.case.process_assumptions
    if "strip_aqueous_to_organic" in model.case.design:
        assumptions = dict(
            assumptions,
            strip_aqueous_to_organic=model.case.design["strip_aqueous_to_organic"],
        )
    aqueous_return = (
        mother_liquor_return.report(fs) if model.case.returns_aqueous else None
    )
    owner = accounts(
        d2_stage.strip_accounts(result["accounts"], model.case.solvent),
        assumptions,
        model.case.physical_feed["model_feed"]["Li"],
        aqueous_return=aqueous_return,
    )
    strip = fs.strip
    actual = {e: value(n) for e, n in strip.metals.items()}
    differences = {e: actual[e] - owner["stripped_mol"][e] for e in actual}
    for e, n in differences.items():
        if (
            references.relative_residual(n, actual[e], actual[e] - n)
            > references.RELATIVE_CLOSURE_TOLERANCE
        ):
            raise RuntimeError(
                f"Strip fraction exceeds relative closure tolerance for {e}: {n} mol/raw L"
            )
    tau = result["solve"]["options"]["constr_viol_tol"]
    incoming = strip.unit.mscontactor.organic_inlet_state[0].flow_mol_comp
    strip_rows = {
        name: tuple(
            sign * (row.get(s, 0.0) + (s == "ha" and name == "A")) * value(n)
            for sign, amounts in ((1, incoming), (-1, strip.organic_out))
            for s, n in amounts.items()
        )
        for name, row in (("A", rc.MOIETIES["A"]), ("B", rc.MOIETIES["B"]))
    }
    strip_rows["H"] = (
        value(strip.acid_mol),
        -value(strip.aqueous_out["hydrogen-cation"]),
        *(-rc.ION[e][2] * n for e, n in actual.items()),
    )
    inventories, strip_relative = references.closure_residuals(strip_rows)
    proton_error = inventories.pop("H")
    if max(strip_relative.values()) > references.RELATIVE_CLOSURE_TOLERANCE:
        raise RuntimeError(
            f"Strip ligand/proton closure exceeds relative closure tolerance: "
            f"{inventories}; {proton_error}; {strip_relative}"
        )
    reconciliation = costing.reconcile(
        fs.costing,
        owner["cost_usd_m3"],
        owner["operating_usd_kg_li"],
        owner["li_product_kg_m3"],
        owner["mass_kg_per_l"],
    )
    observed = {
        k: value(n)
        for k, n in {
            "product_li2co3_mol": fs.carbonation.product_mol,
            "mother_nacl_mol_kg": fs.carbonation.nacl_mol_kg,
            "fresh_water_kg": fs.carbonation.mixer.concentrate_state[0].flow_mol_comp[
                "H2O"
            ]
            * brines.WATER_MOLAR_MASS_KG,
            "carbonation_na2co3_mol": fs.carbonation.carbonate_mol,
        }.items()
    }
    # Both paths use the same Engine stage outlets, so Engine replay error does not enter this comparison.
    checks = carbonation_checks(
        observed,
        owner,
        {k: value(n) for k, n in fs.cleanup.liquor.items()},
        value(fs.carbonation.water_kg),
        assumptions,
        tau,
    )
    for k, row in checks.items():
        row["relative_residual"] = references.relative_residual(
            row["difference"], observed[k], owner[k]
        )
    check_carbonation(checks)
    salt = checks["mother_nacl_mol_kg"]
    salt_check = {
        "difference_mol_kg": salt["difference"],
        "bound_mol_kg": salt["bound"],
        "connected_net_water_kg_per_raw_l": (1 - assumptions["mother_recycle"])
        * value(fs.carbonation.water_kg),
        "constraint_tolerance": tau,
    }
    unit_errors = {k: row["difference"] for k, row in checks.items()}
    # #339 check 8: every reagent, loss and product account of the connected model against the independent
    # recomputation from the solved stage outlets at the solved design, relative.
    pairs = {
        **{
            k: (value(getattr(fs.costing, "aggregate_flow_" + k)) / 1000, m)
            for k, m in owner["mass_kg_per_l"].items()
        },
        **{
            k: (value(fs.costing.active_loss[k]) / 1000, m)
            for k, m in owner["active_mass_kg_per_l"].items()
        },
        "li_product_kg_m3": (value(fs.costing.li_kg_h), owner["li_product_kg_m3"]),
    }
    conditioning = None
    if aqueous_return is not None:
        a, b = pairs.pop("mother_conditioning_HCl31")
        relative = references.relative_residual(a - b, a, b)
        conditioning = {"difference_kg_per_raw_l": a - b, "relative_residual": relative}
        if relative > references.RELATIVE_CLOSURE_TOLERANCE:
            raise RuntimeError(
                f"Conditioning stock reconciliation failed: {conditioning}"
            )
    account_differences = {
        k: abs(a / b - 1) if b else abs(a) for k, (a, b) in pairs.items()
    }
    if max(account_differences.values()) > ACCOUNT_RELATIVE_LIMIT:
        raise RuntimeError(
            f"Connected accounts differ from the independent recomputation: {account_differences}"
        )
    balances = {
        c.name: value(c.body - c.lower)
        for b in (strip, fs.carbonation)
        for c in b.component_data_objects(Constraint, active=True)
        if c.equality
    }
    physical = {
        "strip liquor": dict(
            actual,
            H=value(strip.aqueous_out["hydrogen-cation"]),
            Cl=value(strip.acid_mol),
        ),
        "strip HCl input": {"H": value(strip.acid_mol), "Cl": value(strip.acid_mol)},
        "cleanup NaOH input": {
            "Na": owner["cleanup"]["naoh_mol"],
            "OH": owner["cleanup"]["naoh_mol"],
        },
        "cleanup soda ash input": {
            "Na": 2 * owner["cleanup"]["na2co3_mol"],
            "C": owner["cleanup"]["na2co3_mol"],
        },
        "carbonation soda ash input": {
            "Na": 2 * owner["carbonation_na2co3_mol"],
            "C": owner["carbonation_na2co3_mol"],
        },
        "strip mixer organic outlet": {
            s: value(n) for s, n in strip.organic_out.items()
        },
        "cleaned liquor": owner["cleanup"]["cleaned_mol"],
        "cleanup cake liquid": owner["cleanup"]["cake_mol"],
        "cleanup precipitates": owner["cleanup"]["solid_mol"],
        "Li2CO3 product": {
            "Li": 2 * owner["product_li2co3_mol"],
            "C": owner["product_li2co3_mol"],
        },
        "mother liquor": dict(
            owner["mother_liquor_mol"],
            Cl=owner["mother_nacl_mol_kg"] * owner["reactor_water_kg"],
        ),
        "mother liquor purge": dict(
            owner["mother_purge_mol"], Cl=owner["cleanup"]["cleaned_mol"]["Cl"]
        ),
    }
    if aqueous_return is not None:
        aqueous_return["conditioning_stock_reconciliation"] = conditioning
        result["mother_liquor_return"] = aqueous_return
        if (
            max(aqueous_return["relative_residuals"].values())
            > references.RELATIVE_CLOSURE_TOLERANCE
        ):
            result["R7"]["failures"].append(
                "mother liquor return exceeds relative closure tolerance"
            )
        physical["external mother liquor bleed"] = aqueous_return["bleed_mol_per_raw_l"]
        physical["mother liquor returned"] = aqueous_return["returned_mol_per_raw_l"]
        physical["mother liquor conditioning CO2"] = {
            "C": aqueous_return["conditioned"]["CO2"]
        }
        balances.update(aqueous_return["residuals_mol_per_raw_l"])
    recycle = {}
    if hasattr(fs, "organic_recycle"):
        recycle = recycle_report(model, result, owner, actual)
        organic = recycle["organic_recycle"]
        physical["separated organic return"] = organic["returned_species_mol_per_raw_l"]
        physical["strip organic entrainment"] = organic[
            "strip_entrainment_mol_per_raw_l"
        ]
    water = {}
    if hasattr(strip, "preparation"):
        cleaned = owner["cleanup"]
        water = {k: value(n) for k, n in fs.cleanup.water.items()} | {
            "strip HCl stock carrier": owner["strip_preparation"]["stock_water_kg"],
            "strip fresh dilution": owner["strip_preparation"][
                "fresh_dilution_water_kg"
            ],
            "strip discharge": owner["strip_preparation"]["strip_liquor_water_kg"],
            "regeneration discharge": value(fs.organic_recycle.regeneration_water_kg),
        }
        water["external_closure_kg"] = math.fsum(
            (
                water["strip HCl stock carrier"],
                water["strip fresh dilution"],
                water["fresh_wash_water_kg"],
                water["neutralization_reaction_water_kg"],
                water["concentrator_trim_water_kg"],
                -water["final_cake_water_kg"],
                -water["concentrator_vapor_kg"],
                -owner["fresh_water_kg"],
            )
        )
        physical["cleanup recovered wash filtrate"] = cleaned["recovered_wash_mol"]
    return result | {
        "full_process": owner,
        "product_recovery_fraction": owner["raw_li_recovery"],
        **recycle,
        "cost_usd_kg_li": owner["operating_usd_kg_li"],
        "cost_usd_m3_raw_brine": sum(owner["cost_usd_m3"].values()),
        "cost_basis": records.SCOPES["full_process"]["li_denominator"],
        "physical_streams_mol_per_raw_l": physical,
        "idaes_costing_reconciliation": reconciliation,
        "strip_ligand_closure_mol": inventories,
        "strip_proton_closure_mol": proton_error,
        "strip_fraction_difference_mol": differences,
        "owner_differences": unit_errors,
        "carbonation_salt_reconciliation": salt_check,
        "carbonation_checks": checks,
        "strip_relative_residuals": strip_relative,
        "account_relative_differences": account_differences,
        "downstream_balance_residuals_mol_per_raw_l": balances,
        "water_streams_kg_per_raw_l": {
            "cleanup concentrate": owner["cleanup"]["concentrate_water_kg"],
            "carbonation concentrate after wash return and trim": owner[
                "fresh_water_kg"
            ],
            "mother liquor": owner["reactor_water_kg"],
            "mother liquor purge": owner["fresh_water_kg"],
            "mother liquor recycle": owner["reactor_water_kg"]
            - owner["fresh_water_kg"],
            **water,
        },
        "labels": [
            s for s in result["labels"] if "no optimizer or full process" not in s
        ]
        + [owner["claim"]],
    }
