#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""D2EHDTPA/BuPhen fixed simulation on Held or conditional Figiel chemistry."""

import math

from pyomo.environ import Block, Constraint, Expression, Objective, Var

import numpy as np

try:
    from epcsaft import equilibrium as eq
except ModuleNotFoundError as exc:
    if exc.name != "epcsaft":
        raise
    raise ModuleNotFoundError(
        "Install the lithium tutorial environment (lithium_setup.md)."
    ) from exc

from prommis.produced_water.extraction import d2ehdtpa_buphen_accounts as d2_accounts
from prommis.produced_water.extraction import stage
from prommis.produced_water.process import feeds as records
from prommis.produced_water.thermodynamics import (
    d2ehdtpa_buphen_figiel_chloride as ion_basis,
)
from prommis.produced_water.thermodynamics import d2ehdtpa_buphen_reactions as rc

CONTINUATION = eq.Continuation(
    initial_step=0.25, minimum_step=1 / 64, max_steps=64, max_retries_per_step=4
)


def build_flowsheet(
    brine,
    solvent="D2EHDTPA-Held",
    scope="extraction_only",
    stages=5,
    scenario=None,
    design_range=None,
    raffinate_entrainment_l=0.0,
    packet_id=None,
    aqueous_return=False,
    first_order=False,
    model=None,
    physical_water=False,
):
    """One basis per process; chemistry assembly and direct certificates remain source-owned."""
    if solvent not in records.SOLVENTS or scope not in records.SCOPES:
        raise ValueError("Unknown D2EHDTPA solvent or process scope")
    if not scenario or set(scenario) != {
        "B",
        "S",
        "O_A",
        "Sr_decade",
        "site_basis_li_mol_l",
        "ln_K_Li_Mg_Ca",
    }:
        raise ValueError(
            "fixed simulation requires B, S, O/A, Sr coordinate, site basis and source ln K"
        )
    b, supply, ratio, site_basis = (
        scenario[k] for k in ("B", "S", "O_A", "site_basis_li_mol_l")
    )
    sites = d2_accounts.site_supply(
        b,
        supply,
        ratio,
        stages,
        site_basis_li_mol_l=site_basis,
        design_range=design_range,
    )
    if not all(
        math.isfinite(n)
        for n in (
            b,
            supply,
            ratio,
            sites,
            scenario["Sr_decade"],
            *scenario["ln_K_Li_Mg_Ca"],
        )
    ):
        raise ValueError("fixed design quantities must be finite")
    feed = (
        dict(brine)
        if "physical_feed" in brine
        else records.extraction_feed(
            brine, solvent, scope, physical_water=physical_water
        )
    )
    if "physical_feed" not in brine:
        feed["raw_brine"] = brine
    if "unavailable" in feed:
        raise ValueError(feed["unavailable"])
    basis = records.SOLVENTS[solvent]["ion_basis"]
    if packet_id is not None and (
        basis != "packet"
        or packet_id not in (*ion_basis.PACKETS, ion_basis.SHARED_AQUEOUS_PACKET)
    ):
        raise ValueError(f"Unsupported explicit packet {packet_id!r} for {solvent}")
    if basis == "packet":
        packet_id = packet_id or ion_basis.FIGIEL_PACKET
    cations = {e: feed["model_feed"].get(e, 0) for e in rc.ION if e != "Cl"}
    constants = scenario["ln_K_Li_Mg_Ca"]
    mixture, problem, aqueous, organic, species, _, _, _ = rc.build_problem(
        cations,
        sites,
        b,
        constants,
        organic_to_aqueous=ratio,
        sr_decade=scenario["Sr_decade"],
        packet_id=packet_id,
        water_mol_l=feed["model_feed"]["water"],
    )
    totals = {"sites_total_mol": sites * ratio, "buphen_total_mol": b * ratio}
    fixed_species = (rc.ION["Cl"][0], "naa", "buphen") + (
        () if aqueous_return else ("water",)
    )
    controls = tuple(s for s in species if s not in fixed_species) + tuple(totals)
    charges = tuple(
        next((z for name, _, z in rc.ION.values() if name == s), 0) for s in species
    )
    inventory = problem.feed.values
    matrix, offset = [], []
    for s in species:
        row = {q: float(s == q) for q in controls}
        constant = 0.0
        if s == "water" and not aqueous_return:
            constant, row = inventory[s], dict.fromkeys(controls, 0.0)
        elif s in ("naa", "buphen"):
            moiety = rc.MOIETIES["A" if s == "naa" else "B"]
            row = {q: -moiety.get(q, 0) for q in controls}
            row["sites_total_mol" if s == "naa" else "buphen_total_mol"] = 1.0
        elif s == rc.ION["Cl"][0]:
            row = {
                q: charges[species.index(q)] if q in species else 0.0 for q in controls
            }
        offset.append(constant)
        matrix.append(tuple(row[q] for q in controls))
    anchor = tuple((inventory | totals)[s] for s in controls)
    if (
        max(
            abs(a + sum(x * y for x, y in zip(row, anchor, strict=True)) - inventory[s])
            for s, a, row in zip(species, offset, matrix, strict=True)
        )
        > 1e-12
    ):
        raise ValueError("reduced controls do not reproduce the source inventory")
    offset, matrix = tuple(offset), tuple(matrix)
    conserved, rows, omitted = [], [], {}
    for name, row in rc.MOIETIES.items():
        values = tuple(row.get(s, 0) for s in species)
        if not any(values):
            omitted[name] = "structurally absent from source-selected species support"
        elif np.linalg.matrix_rank(np.asarray([*rows, values])) > len(rows):
            rows.append(values)
            conserved.append(name)
        else:
            omitted[name] = "dependent on preceding source moiety rows on this support"

    def certify(inlet, outlet):
        v = inlet["diluent"] / (organic["diluent"] / ratio)
        aqueous_volume = inlet["water"] / aqueous["water"] if aqueous_return else 1.0
        total_sites = sum(rc.MOIETIES["A"].get(s, 0) * n for s, n in inlet.items()) / v
        total_b = sum(rc.MOIETIES["B"].get(s, 0) * n for s, n in inlet.items()) / v
        loaded = {e: inlet[c] / v for e, c in rc.COMPLEX.items() if c in inlet}
        carried = {
            e: inlet[rc.ION[e][0]] / aqueous_volume
            for e in cations
            if rc.ION[e][0] in inlet
        }
        direct = rc.solve(
            carried,
            total_sites,
            total_b,
            constants,
            organic_to_aqueous=v / aqueous_volume,
            loading=loaded,
            sr_decade=scenario["Sr_decade"],
            packet_id=packet_id,
            water_mol_l=inlet["water"] / aqueous_volume,
        )
        direct_amounts = [
            {s: amount * aqueous_volume for s, amount in phase.items()}
            for phase in direct["amounts_mol"]
        ]
        difference = max(
            abs(outlet[s] - sum(p.get(s, 0) for p in direct_amounts)) for s in species
        )
        return {
            "status": "evaluated",
            **direct["certificate"],
            "direct_amounts_mol": direct_amounts,
            "D": direct["D"],
            "outlet_max_difference_mol_per_raw_l": difference,
        }

    chemistry = stage.Chemistry(
        species,
        (tuple(aqueous), tuple(organic)),
        tuple(rows),
        charges,
        controls,
        offset,
        matrix,
        mixture,
        problem,
        certify,
        parameters=tuple(totals.items()),
        continuation=CONTINUATION,
        identity_component="water",
        minimum_gap=0.001,
    )
    model = stage.build_stages(
        chemistry,
        aqueous,
        organic,
        stages,
        model=model,
        maximum_stages=max(design_range["stages"]) if design_range else 5,
        raffinate_diluent_loss=raffinate_entrainment_l * organic["diluent"] / ratio,
        raffinate_water_basis=aqueous["water"] if aqueous_return else None,
        first_order=first_order,
    )
    model.fs.aqueous_volume = Expression(
        expr=model.fs.boundary["water"] / aqueous["water"] if aqueous_return else 1.0
    )
    model.case.packet_id = packet_id
    model.case.returns_aqueous = aqueous_return
    model.case.design_range = design_range
    model.case.physical_feed, model.case.design, model.case.solvent = (
        feed,
        dict(scenario),
        solvent,
    )
    model.case.conserved_names, model.case.omitted_moieties = conserved, omitted
    return model


def single_contact_profile(model, design):
    """Initialize a cascade from an Engine contact on its own feed chemistry."""
    feed = model.case.physical_feed["model_feed"]
    initial = rc.solve(
        {e: feed.get(e, 0) for e in rc.ION if e != "Cl"},
        design["S"] * design["site_basis_li_mol_l"] / design["O_A"],
        design["B"],
        design["ln_K_Li_Mg_Ca"],
        organic_to_aqueous=design["O_A"],
        sr_decade=design["Sr_decade"],
        packet_id=model.case.packet_id,
        water_mol_l=feed["water"],
    )
    return {
        s: sum(p.get(s, 0) for p in initial["amounts_mol"])
        for s in model.case.chemistry.species
    }


def decisions(model, *, organic_recycle=False):
    """Release the record's design range: BuPhen B (M), site ratio S (sites per feed Li) and O/A set the
    organic inlet and the Engine's ligand totals; organic site concentration S*basis/(O/A) stays in its range.
    Starts fixed at the built design; `release` frees them."""
    fs, record, d = (
        model.fs,
        records.SOLVENTS[model.case.solvent]["design"],
        model.case.design,
    )
    record = record | (model.case.design_range or {})
    fs.design = Block()
    b, model.case.decisions = fs.design, {}
    for name, bounds in record["bounds"].items():
        variable = Var(bounds=bounds, initialize=d[name])
        b.add_component(name, variable)
        variable.fix(d[name])
        model.case.decisions[name] = variable
    B, S, ratio = (model.case.decisions[k] for k in ("B", "S", "O_A"))
    b.organic_volume = Expression(expr=ratio * fs.aqueous_volume)
    organic_volume = b.organic_volume
    li = rc.ION["Li"][0]
    sites = S * (
        fs.boundary[li] if model.case.returns_aqueous else d["site_basis_li_mol_l"]
    )
    diluent = model.case.feeds[1]["diluent"] / d["O_A"]
    links = {
        "buphen": B * organic_volume,
        "naa": sites,
        "diluent": diluent * organic_volume,
    }
    if organic_recycle:
        links = {"diluent": diluent * organic_volume}
        for s, total in (("naa", sites), ("buphen", B * organic_volume)):
            moiety = rc.MOIETIES["A" if s == "naa" else "B"]
            links[s] = total - sum(
                moiety.get(c, 0.0) * fs.boundary[c]
                for c in rc.COMPLEX.values()
                if c in fs.boundary
            )
    totals = {"sites_total_mol": sites, "buphen_total_mol": B * organic_volume}
    for s in links:
        fs.boundary[s].unfix()
    for s in totals:
        fs.parameters[s].unfix()
    b.organic_inlet = Constraint(
        tuple(links), rule=lambda _, s: fs.boundary[s] == links[s]
    )
    b.ligand_totals = Constraint(
        tuple(totals), rule=lambda _, s: fs.parameters[s] == totals[s]
    )
    low, high = record["sites_mol_l"]
    b.sites_low = Constraint(expr=sites >= low * organic_volume)
    b.sites_high = Constraint(expr=sites <= high * organic_volume)
    b.li_extraction = Expression(
        expr=1 - fs.stage[len(fs.stages)].outlet[li] / fs.boundary[li]
    )


def release(model, objective, *, minimum_li_extraction=None):
    """Free the decisions and set the rule objective; the Li extraction requirement stays on extraction."""
    target = (
        records.SOLVENTS[model.case.solvent]["design"]["li_target"]
        if minimum_li_extraction is None
        else minimum_li_extraction
    )
    for variable in model.case.decisions.values():
        if variable.lb != variable.ub:
            variable.unfix()
    if (model.case.process_assumptions or {}).get("optimize_mother_liquor_return"):
        model.fs.mother_liquor_return.fraction.unfix()
    if hasattr(model.fs.design, "li_target"):
        model.fs.design.del_component("li_target")
    model.fs.design.li_target = Constraint(expr=model.fs.design.li_extraction >= target)
    model.feasibility.deactivate()
    model.rule = Objective(expr=model.fs.plant_costing.cost_of_production)
    model.case.objective = dict(objective)
