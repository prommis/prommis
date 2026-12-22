#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Soften strip liquor, concentrate the filtrate and account for plant purchases.

The cleanup train precipitates Mg, Ca and Sr, washes and filters the sludge,
then concentrates the filtrate to the target lithium molality by mechanical
vapor recompression. Material balances use one litre of raw brine.
"""

import math

from pyomo.common.collections import ComponentSet
from pyomo.contrib.incidence_analysis import solve_strongly_connected_components
from pyomo.core.expr.visitor import identify_variables
from pyomo.environ import (
    Block,
    Constraint,
    Expr_if,
    Expression,
    Param,
    TransformationFactory,
)
from pyomo.environ import units as pyunits
from pyomo.environ import value
from pyomo.network import Arc
from pyomo.util.calc_var_value import calculate_variable_from_constraint
from pyomo.util.subsystems import TemporarySubsystemManager, create_subsystem_block

from idaes.core import MomentumBalanceType
from idaes.models.unit_models import Mixer, Separator, Translator
from idaes.models.unit_models.mixer import MixingType, MomentumMixingType
from idaes.models.unit_models.separator import EnergySplittingType, SplittingType

from prommis.precipitate.precipitator import Precipitator
from prommis.produced_water import carbonation, costing, feeds
from prommis.produced_water.extraction_properties import MolarFlowParameters
from prommis.produced_water.extraction_reactions import ION
from prommis.produced_water.liquor_properties import (
    CATION_CHARGES,
    LIQUOR,
    MASSES,
    liquor_properties,
)

HARDNESS = ("Mg", "Ca", "Sr")
SPECIES = ("H2O", "Li", "Na", *HARDNESS, "Cl", "C")
SOLIDS = {"Mg(OH)2": "Mg", "CaCO3": "Ca", "SrCO3": "Sr"}


def properties(fs):
    """Softening liquor (with hardness) and hardness sludge property packages."""
    atomic, masses = feeds.MOLAR_MASS, MASSES
    fs.cleanup_properties = MolarFlowParameters(
        phase="aqueous",
        species=SPECIES,
        molar_mass_kg_mol={
            "H2O": feeds.WATER_MOLAR_MASS_KG,
            **{e: masses[e] for e in SPECIES[1:-1]},
            "C": atomic["C"] / 1000,
        },
    )
    # Percent of each entering species precipitated: all hardness and all softening carbonate.
    fs.cleanup_properties.split = Param(
        SPECIES, initialize=lambda b, e: 100.0 if e in (*HARDNESS, "C") else 0.0
    )
    carbonate = atomic["C"] + 3 * atomic["O"]
    fs.sludge_properties = MolarFlowParameters(
        phase="solid",
        species=tuple(SOLIDS),
        molar_mass_kg_mol={
            "Mg(OH)2": (atomic["Mg"] + 2 * (atomic["O"] + atomic["H"])) / 1000,
            "CaCO3": (atomic["Ca"] + carbonate) / 1000,
            "SrCO3": (atomic["Sr"] + carbonate) / 1000,
        },
    )
    fs.sludge_properties.react = SOLIDS
    fs.sludge_properties.stoich = dict.fromkeys(SOLIDS, 1)


def build(fs, assumptions):
    """Build ``fs.cleanup`` and ``fs.concentration`` with an open strip liquor inlet."""
    liquor_properties(fs)
    properties(fs)
    water = feeds.WATER_MOLAR_MASS_KG
    moisture, washes, target = (
        assumptions[k] for k in ("moisture", "wash_volumes", "concentrate_li_mol_kg")
    )
    fs.cleanup = c = Block()
    c.mixer = Mixer(
        property_package=fs.cleanup_properties,
        inlet_list=["strip_liquor", "reagents"],
        energy_mixing_type=MixingType.none,
        momentum_mixing_type=MomentumMixingType.none,
    )
    c.precipitator = Precipitator(
        property_package_aqueous=fs.cleanup_properties,
        property_package_precipitate=fs.sludge_properties,
    )
    c.wash = Mixer(
        property_package=fs.cleanup_properties,
        inlet_list=["liquor", "wash_water"],
        energy_mixing_type=MixingType.none,
        momentum_mixing_type=MomentumMixingType.none,
    )
    splitter = {
        "split_basis": SplittingType.componentFlow,
        "energy_split_basis": EnergySplittingType.none,
        "momentum_balance_type": MomentumBalanceType.none,
    }
    c.filter = Separator(
        property_package=fs.cleanup_properties,
        outlet_list=["filtrate", "cake"],
        **splitter,
    )
    c.translator = Translator(
        inlet_property_package=fs.cleanup_properties,
        outlet_property_package=fs.liquor_properties,
    )
    fs.concentration = evaporator = Separator(
        property_package=fs.liquor_properties,
        outlet_list=["concentrate", "vapor"],
        **splitter,
    )
    c.feed = Arc(source=c.mixer.outlet, destination=c.precipitator.aqueous_inlet)
    c.slurry_liquor = Arc(
        source=c.precipitator.aqueous_outlet, destination=c.wash.liquor
    )
    c.washed_slurry = Arc(source=c.wash.outlet, destination=c.filter.inlet)
    c.filtrate = Arc(source=c.filter.filtrate, destination=c.translator.inlet)
    c.concentrator_feed = Arc(source=c.translator.outlet, destination=evaporator.inlet)

    strip = c.mixer.strip_liquor_state[0].flow_mol_comp
    c.unconsumed_hcl_mol = Expression(
        expr=strip["Cl"]
        - sum(CATION_CHARGES[e] * strip[e] for e in ("Li", "Na", *HARDNESS))
    )
    c.naoh_mol = Expression(expr=c.unconsumed_hcl_mol + 2 * strip["Mg"])
    c.na2co3_mol = Expression(expr=strip["Ca"] + strip["Sr"])
    # Free acid is neutralized to water; Mg leaves as Mg(OH)2 and Ca/Sr as carbonates.
    dose = {
        "H2O": c.unconsumed_hcl_mol,
        "Na": c.naoh_mol + 2 * c.na2co3_mol,
        "C": c.na2co3_mol,
    }
    c.reagent_dose = Constraint(
        SPECIES,
        rule=lambda b, e: c.mixer.reagents_state[0].flow_mol_comp[e]
        == dose.get(e, 0.0),
    )

    sludge = c.precipitator.precipitate_state_block[0].flow_mol_comp
    solid_mass = fs.sludge_properties.config.molar_mass_kg_mol
    liquor = c.precipitator.cv_aqueous.properties_out[0].flow_mol_comp
    mass = fs.cleanup_properties.config.molar_mass_kg_mol
    c.dry_sludge_kg = Expression(expr=sum(sludge[s] * solid_mass[s] for s in SOLIDS))
    c.wet_sludge_kg = Expression(expr=c.dry_sludge_kg / (1 - moisture))
    c.liquor_kg = Expression(expr=sum(liquor[e] * mass[e] for e in SPECIES))
    # Fully mixed displacement wash of the cake liquor.
    c.held_liquid_kg = Expression(expr=c.dry_sludge_kg * moisture / (1 - moisture))
    c.held_liquor_fraction = Expression(expr=c.held_liquid_kg / c.liquor_kg)
    c.solute_loss_fraction = Expression(expr=c.held_liquor_fraction * math.exp(-washes))
    # Wash and cake liquor at the screening density of 1 kg/L.
    c.wash_water_dose = Constraint(
        SPECIES,
        rule=lambda b, e: c.wash.wash_water_state[0].flow_mol_comp[e]
        == (washes * c.held_liquid_kg / water if e == "H2O" else 0.0),
    )
    c.cake_liquor = Constraint(
        SPECIES,
        rule=lambda b, e: (
            c.filter.cake_state[0].flow_mol_comp[e]
            == c.held_liquor_fraction * liquor[e]
            if e == "H2O"
            else c.filter.split_fraction[0, "cake", e] == c.solute_loss_fraction
        ),
    )
    # Mg, Ca and Sr are fully precipitated, so the filtrate carries none to carbonation.
    c.translation = Constraint(
        LIQUOR,
        rule=lambda b, e: c.translator.properties_out[0].flow_mol_comp[e]
        == c.translator.properties_in[0].flow_mol_comp[e],
    )

    for e in LIQUOR[1:]:
        evaporator.split_fraction[0, "vapor", e].fix(0.0)
    concentrate = evaporator.concentrate_state[0].flow_mol_comp
    # Unbounded split fractions let a negative vapor flow stand for trim water, keeping the balance smooth.
    evaporator.lithium_target = Constraint(
        expr=concentrate["H2O"] == concentrate["Li"] / target / water
    )

    vapor = evaporator.vapor_state[0].flow_mol_comp["H2O"] * water
    post = liquor["H2O"] * water
    cake_water = c.filter.cake_state[0].flow_mol_comp["H2O"] * water
    wash = c.wash.wash_water_state[0].flow_mol_comp["H2O"] * water
    accounts = {
        "concentrate_water_kg": concentrate["H2O"] * water,
        "post_precipitation_water_kg": post,
        "neutralization_reaction_water_kg": c.unconsumed_hcl_mol * water,
        "fresh_wash_water_kg": wash,
        "final_cake_water_kg": cake_water,
        "recovered_wash_water_kg": c.held_liquor_fraction * post + wash - cake_water,
        "combined_filtrate_water_kg": c.filter.filtrate_state[0].flow_mol_comp["H2O"]
        * water,
        "concentrator_vapor_kg": Expr_if(IF=vapor > 0.0, THEN=vapor, ELSE=0.0),
        "concentrator_trim_water_kg": Expr_if(IF=vapor < 0.0, THEN=-vapor, ELSE=0.0),
    }
    c.water = Expression(tuple(accounts), rule=lambda b, k: accounts[k])
    c.liquor = Expression(
        ("Li", "Na", "Cl"),
        rule=lambda b, e: c.filter.filtrate_state[0].flow_mol_comp[e],
    )
    TransformationFactory("network.expand_arcs").apply_to(c)


def initialize_cleanup_and_evaporation(fs):
    """Solve the cleanup and concentration equations in sequence at the current strip liquor."""
    equations = [
        con
        for b in (fs.cleanup, fs.concentration)
        for con in b.component_data_objects(Constraint, active=True)
        if con.equality
    ]
    inlet = ComponentSet(fs.cleanup.mixer.strip_liquor_state[0].flow_mol_comp.values())
    variables = ComponentSet(
        v
        for con in equations
        for v in identify_variables(con.body, include_fixed=False)
        if v not in inlet
    )
    block = create_subsystem_block(equations, list(variables))
    with TemporarySubsystemManager(to_fix=list(block.input_vars.values())):
        solve_strongly_connected_components(block)
    fraction = fs.cleanup.held_liquor_fraction()
    if not 0 <= fraction < 1:
        raise ValueError("Cake liquid exceeds available stage liquor")


def _strip_liquor(model):
    """Map stripped metals onto the cleanup basis, accounting for absent hardness ions."""
    fs, strip = model.fs, model.fs.strip
    amounts = dict(strip.metals.items())
    missing = {"Li", "Na"} - amounts.keys()
    for e in HARDNESS:
        if e in amounts:
            continue
        ion = ION[e][0]
        if ion in fs.boundary or model.case.physical_feed["model_feed"].get(e, 0):
            missing.add(e)
        else:
            amounts[e] = 0.0
    unexpected = amounts.keys() - set(SPECIES)
    if missing or unexpected:
        raise ValueError(f"Unaccounted strip metals: {sorted(missing | unexpected)}")
    # K has no extraction complex and leaves in the raffinate.
    preparation = strip.preparation
    return {
        **amounts,
        "H2O": preparation["strip_liquor_water_kg"] / feeds.WATER_MOLAR_MASS_KG,
        "Cl": strip.acid_mol,
        "C": 0.0,
    }


def connect_cleanup(model, initial, assumptions, *, seed_li_scale=None):
    """Connect softening cleanup, MVR concentration and carbonation to the D2EHDTPA/BuPhen strip."""
    fs = model.fs
    if model.case.returns_aqueous:
        carbonation.mix(
            model,
            assumptions["mother_liquor_return"],
            initial,
            seed_li_scale=seed_li_scale,
        )
        # Organic profiles were charged against mixed-feed lithium.
        for name, equation in fs.design.ligand_totals.items():
            calculate_variable_from_constraint(fs.parameters[name], equation)
        for species, equation in fs.design.organic_inlet.items():
            calculate_variable_from_constraint(fs.boundary[species], equation)
    strip_liquor = _strip_liquor(model)
    build(fs, assumptions)
    inlet = fs.cleanup.mixer.strip_liquor_state[0].flow_mol_comp
    for e in SPECIES:
        inlet[e].set_value(value(strip_liquor[e]))
    initialize_cleanup_and_evaporation(fs)
    # Added after initialization so the upstream strip variables stay outside the cleanup subsystem.
    fs.cleanup.strip_liquor = Constraint(
        SPECIES, rule=lambda b, e: inlet[e] == strip_liquor[e]
    )

    model.case.process_assumptions = assumptions
    carbonation.connect(fs, assumptions, initial)
    if model.case.returns_aqueous:
        carbonation.split(fs)
    carbonation.initialize(
        fs,
        initial,
        assumptions["mother_recycle"],
        feed_derived=seed_li_scale is not None,
    )
    _attach_purchases(model, initial)


def _attach_purchases(model, initial):
    """Link reagent purchases, solvent losses and sludge disposal to live stream flows."""
    fs = model.fs
    assumptions = model.case.process_assumptions
    preparation = fs.strip.preparation
    recycle = fs.organic_recycle
    free_b = fs.stage[len(fs.stages)].outlet["buphen"] / fs.design.organic_volume
    lost = feeds.separated_losses(
        getattr(fs, "raffinate_entrained_organic", {}),
        recycle.strip_loss,
        free_b,
        assumptions["entrainment_l_per_l"] * fs.aqueous_volume
        + recycle.strip_entrained_volume_l,
        aqueous_volume=fs.aqueous_volume,
        buphen_partition=assumptions.get(
            "buphen_partition", feeds.BUPHEN_ORGANIC_AQUEOUS_PARTITION
        ),
        octanol_dissolution_fraction=assumptions.get(
            "octanol_dissolution_fraction", 1.0
        ),
        modifier_fractions=assumptions.get(
            "modifier_volume_fractions",
            feeds.HISTORICAL_OCTANOL_FRACTIONS,
        ),
    )
    fs.losses = Expression(tuple(lost), rule=lambda b, k: lost[k])
    live = {
        "regeneration_NaOH": recycle.regeneration_naoh * feeds.MASS_KG_PER_MOL["NaOH"],
        "strip_HCl31": preparation["hcl_stock_kg"],
        "octanol_dissolution": fs.losses["octanol_dissolution"],
        "octanol_entrainment": fs.losses["octanol_entrainment"],
        "diluent": fs.losses["diluent"],
        "cleanup_NaOH": fs.cleanup.naoh_mol * feeds.MASS_KG_PER_MOL["NaOH"],
        "cleanup_Na2CO3": fs.cleanup.na2co3_mol * feeds.MASS_KG_PER_MOL["Na2CO3"],
        "sludge": fs.cleanup.wet_sludge_kg,
        "carbonation_Na2CO3": fs.carbonation.carbonate_mol
        * feeds.MASS_KG_PER_MOL["Na2CO3"],
    }
    if model.case.returns_aqueous:
        live["mother_conditioning_HCl31"] = fs.mother_liquor_return.conditioning_load[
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
    if set(live) != set(initial["mass_kg_per_l"]):
        raise ValueError("every account must be a live expression")
    kg = costing.RAW_L_H * pyunits.kg
    costing.attach(
        fs,
        {
            k: (m * kg, initial["prices_usd_kg"][k] * costing.usd_per(pyunits.kg))
            for k, m in live.items()
        },
        2 * fs.carbonation.product_mol * MASSES["Li"] * kg,
        active={k: m * kg for k, m in active.items()},
    )
