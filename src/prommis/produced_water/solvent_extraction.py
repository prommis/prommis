#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Countercurrent D2EHDTPA/BuPhen extraction with ePC-SAFT equilibrium.

Molar flows in mol/h use a nominal aqueous feed of 1 L/h. The stage
equilibrium records use the same amounts throughout the cascade.
"""

import json
import math
import os
import re
import shutil
import time
from dataclasses import KW_ONLY, dataclass
from pathlib import Path

from pyomo.common.collections import ComponentMap
from pyomo.common.errors import ApplicationError
from pyomo.contrib.pynumero.exceptions import PyNumeroEvaluationError
from pyomo.contrib.pynumero.interfaces.pyomo_nlp import PyomoNLP
from pyomo.core.expr.numeric_expr import DivisionExpression
from pyomo.environ import (
    Block,
    ConcreteModel,
    Constraint,
    Expression,
    NonNegativeReals,
    Objective,
    Param,
    RangeSet,
    Reference,
    SolverFactory,
    Suffix,
    TransformationFactory,
    Var,
    units,
    value,
)
from pyomo.opt import check_optimal_termination
from pyomo.util.calc_var_value import calculate_variable_from_constraint

import idaes
from idaes.core import FlowDirection, FlowsheetBlock
from idaes.core.scaling import CustomScalerBase
from idaes.core.scaling.util import get_scaling_factor_suffix

import numpy as np

from prommis.produced_water import chloride_parameters
from prommis.produced_water import extraction_reactions as rc
from prommis.produced_water import feeds
from prommis.produced_water.extraction_properties import (
    EpcsaftExtractionReactions,
    MolarFlowParameters,
)
from prommis.solvent_extraction.solvent_extraction import SolventExtraction

EXTRACTION_WALL_SECONDS = 1200
RELATIVE_CLOSURE_TOLERANCE = 1e-12


@dataclass
class Chemistry:
    """Species, balances and affine feed map for a two-liquid equilibrium."""

    species: tuple
    supports: tuple
    conservation: tuple
    charges: tuple
    control_species: tuple
    feed_offset: tuple
    feed_matrix: tuple
    mixture: object
    problem: object
    certify: object
    parameters: tuple = ()
    _: KW_ONLY
    # Fixed-T/P two-liquid ePC-SAFT record: continuation, phase-identity species and minimum gap.
    continuation: object
    identity_component: str
    minimum_gap: float


def build_stages(
    chemistry,
    aqueous_feed,
    organic_feed,
    stages,
    *,
    model=None,
    maximum_stages=5,
    raffinate_diluent_loss=0.0,
    raffinate_water_basis=None,
    first_order=False,
):
    """Build the aqueous stream forward and the organic stream backward."""
    if type(stages) is not int or stages not in range(1, maximum_stages + 1):
        raise ValueError(
            f"stage count must be an integer from 1 through {maximum_stages}"
        )
    chemistries = (
        (chemistry,) * stages if isinstance(chemistry, Chemistry) else tuple(chemistry)
    )
    if len(chemistries) != stages:
        raise ValueError("one fixed chemistry declaration is required per stage")
    chemistry = chemistries[0]
    species, basis = chemistry.species, np.asarray(chemistry.conservation)
    if any(
        c.species != species
        or c.supports != chemistry.supports
        or c.conservation != chemistry.conservation
        for c in chemistries
    ):
        raise ValueError(
            "outer species, phase allocation and conserved quantities must agree across stages"
        )
    # Balance rows determine the pivots. Equilibrium fixes the other outlets.
    pivots = []
    for j in range(len(species)):
        if np.linalg.matrix_rank(basis[:, [*pivots, j]]) > len(pivots):
            pivots.append(j)
    if len(pivots) != len(basis):
        raise ValueError("chemistry conservation rows must be independent")
    independent = [j for j in range(len(species)) if j not in pivots]
    # One extent per independent species, N = [-B_p^-1 B_i; I], so outlets conserve every chemistry row.
    extents = np.zeros((len(species), len(independent)))
    extents[pivots] = -np.linalg.solve(basis[:, pivots], basis[:, independent])
    extents[independent, range(len(independent))] = 1.0
    if np.abs(basis @ extents).max() > 1e-12 or np.linalg.matrix_rank(extents) != len(
        species
    ) - len(basis):
        raise ValueError(
            "extent stoichiometry must span the null space of the chemistry conservation rows"
        )
    phases = {
        name: p for p, support in enumerate(chemistry.supports) for name in support
    }
    if set(phases) != set(species) or sum(map(len, chemistry.supports)) != len(species):
        raise ValueError(
            "this stage requires disjoint, complete chemistry phase supports"
        )
    inlet = {
        s: float(aqueous_feed.get(s, 0.0) + organic_feed.get(s, 0.0)) for s in species
    }
    if any(not np.isfinite(n) or n < 0 for n in inlet.values()):
        raise ValueError("chemistry feed must be finite and nonnegative")
    model = ConcreteModel() if model is None else model
    model.case = feeds.Case()
    if model.component("fs") is None:
        model.fs = FlowsheetBlock(dynamic=False)
    fs = model.fs
    names = ("aqueous", "organic")
    fs.aqueous_properties = MolarFlowParameters(
        phase="aqueous", species=chemistry.supports[0]
    )
    fs.organic_properties = MolarFlowParameters(
        phase="organic", species=chemistry.supports[1]
    )
    stoichiometry = {
        (species[j], names[phases[s]], s): float(extents[i, r])
        for r, j in enumerate(independent)
        for i, s in enumerate(species)
        if extents[i, r]
    }
    fs.extents = EpcsaftExtractionReactions(stoichiometry=stoichiometry)
    fs.extraction = SolventExtraction(
        number_of_finite_elements=stages,
        heterogeneous_reaction_package=fs.extents,
        aqueous_stream={
            "property_package": fs.aqueous_properties,
            "flow_direction": FlowDirection.forward,
        },
        organic_stream={
            "property_package": fs.organic_properties,
            "flow_direction": FlowDirection.backward,
        },
    )
    unit = fs.extraction.mscontactor
    fs.stages = RangeSet(stages)
    # Litres of nominal aqueous stage feed per raw litre.
    fs.washed_feed_l_per_raw_l = Param(initialize=1.0, mutable=True)
    flows = {
        (k, s): getattr(unit, names[phases[s]])[0, k].flow_mol_comp[s]
        for k in fs.stages
        for s in species
    }
    boundary = {
        s: getattr(unit, names[phases[s]] + "_inlet_state")[0].flow_mol_comp[s]
        for s in species
    }
    for flow in (*flows.values(), *boundary.values()):
        flow.setlb(0.0)
    for s, flow in boundary.items():
        flow.fix(inlet[s])
    fs.boundary = Reference(boundary)
    fs.stage = Block(fs.stages)
    for k in fs.stages:
        fs.stage[k].outlet = Reference({s: flows[k, s] for s in species})
    parameters = dict(chemistry.parameters)
    fs.parameters = Var(
        tuple(parameters), domain=NonNegativeReals, initialize=parameters
    )
    for s, n in parameters.items():
        fs.parameters[s].fix(n)
    model.case.chemistry = chemistry
    model.case.chemistries = chemistries
    model.case.feeds = (dict(aqueous_feed), dict(organic_feed))

    if raffinate_diluent_loss:
        scale = (
            boundary["water"] / raffinate_water_basis
            if raffinate_water_basis is not None
            else 1.0
        )
        fs.raffinate_entrained_fraction = Expression(
            expr=scale * raffinate_diluent_loss / boundary["diluent"]
        )
        fs.raffinate_entrained_organic = Expression(
            chemistry.supports[1],
            rule=lambda _, s: fs.raffinate_entrained_fraction * flows[stages, s],
        )
        if stages > 1:
            for s in chemistry.supports[1]:
                balance = unit.organic_material_balance[0, stages - 1, s]
                balance.set_value(
                    balance.body
                    - fs.raffinate_entrained_organic[s] * units.mol / units.hour
                    == balance.lower
                )

    def incoming(k, s):
        if s in parameters:
            if raffinate_diluent_loss and k < stages:
                return fs.parameters[s] * (1 - fs.raffinate_entrained_fraction)
            return fs.parameters[s]
        other = k - 1 if phases[s] == 0 else k + 1
        if raffinate_diluent_loss and phases[s] == 1 and k == stages - 1:
            return flows[other, s] - fs.raffinate_entrained_organic[s]
        return flows[other, s] if other in fs.stages else boundary[s]

    model.case.incoming = incoming
    # Pass inlet flows directly so absent metals stay fixed at zero without
    # adding equalities at active bounds. Anchor each stage before initialization.
    for (_, s), flow in flows.items():
        flow.set_value(inlet[s])
    for k in fs.stages:
        chemistry = chemistries[k - 1]
        unit.heterogeneous_reactions[fs.time.first(), k].build_equilibrium(
            chemistry,
            [incoming(k, s) for s in chemistry.control_species],
            {species[j]: fs.stage[k].outlet[species[j]] for j in independent},
            phases,
            first_order,
        )
    model.feasibility = Objective(expr=0.0)
    return model


def initialize(model, profiles):
    """Set stage outlets, reaction extents and generation from the profiles."""
    if len(profiles) != len(model.fs.stages):
        raise ValueError("one retained profile is required per stage")
    for k, amounts in zip(model.fs.stages, profiles, strict=True):
        if set(amounts) != set(model.case.chemistry.species):
            raise ValueError(
                "retained profile must contain the complete declared species"
            )
        for s, n in amounts.items():
            if not np.isfinite(n) or n < 0:
                raise ValueError("retained amounts must be finite and nonnegative")
            model.fs.stage[k].outlet[s].set_value(n)
    unit = model.fs.extraction.mscontactor
    for (_, k, r), extent in unit.heterogeneous_reaction_extent.items():
        extent.set_value(value(model.fs.stage[k].outlet[r] - model.case.incoming(k, r)))
    for name in ("aqueous", "organic"):
        generation = getattr(unit, name + "_heterogeneous_reactions_generation")
        for index, constraint in getattr(
            unit, name + "_heterogeneous_reaction_constraint"
        ).items():
            calculate_variable_from_constraint(generation[index], constraint)


def _stage_chemistry(feed, scenario, sites, packet_id, aqueous_return):
    """Map independent inlet flows to phase inventories and conserved moieties."""
    b, ratio = scenario["B"], scenario["O_A"]
    cations = {e: feed.get(e, 0) for e in rc.ION if e != "Cl"}
    constants = scenario["ln_K_Li_Mg_Ca"]
    mixture, problem, aqueous, organic, species, _, _, _ = rc.build_problem(
        cations,
        sites,
        b,
        constants,
        organic_to_aqueous=ratio,
        sr_decade=scenario["Sr_decade"],
        packet_id=packet_id,
        water_mol_l=feed["water"],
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
    amounts = inventory | totals
    anchor = tuple(amounts[s] for s in controls)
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

    _, equilibrium = rc._engine()

    chemistry = Chemistry(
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
        continuation=equilibrium.Continuation(
            initial_step=0.25, minimum_step=1 / 64, max_steps=64, max_retries_per_step=4
        ),
        identity_component="water",
        minimum_gap=0.001,
    )
    return chemistry, aqueous, organic, conserved, omitted


def build_cascade(
    feed,
    *,
    solvent,
    stages,
    scenario,
    design_range,
    packet_id,
    aqueous_return=False,
    model=None,
    first_order=False,
    retained_stages=None,
    case=None,
    assumptions=None,
):
    """Build and initialize extraction on a resolved feed and solvent recipe.

    A standalone cascade starts from a single equilibrium contact. With an
    aqueous return, connect the strip recycle and restore the stage profiles
    after closing the organic loop.
    """
    if solvent not in feeds.SOLVENTS:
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
    sites = feeds.site_supply(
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
    if "unavailable" in feed:
        raise ValueError(feed["unavailable"])
    basis = feeds.SOLVENTS[solvent]["ion_basis"]
    if packet_id is not None and (
        basis != "packet" or packet_id not in chloride_parameters.PACKETS
    ):
        raise ValueError(f"Unsupported explicit packet {packet_id!r} for {solvent}")
    if basis == "packet":
        packet_id = packet_id or chloride_parameters.FIGIEL_PACKET
    chemistry, aqueous, organic, conserved, omitted = _stage_chemistry(
        feed["model_feed"], scenario, sites, packet_id, aqueous_return
    )
    raffinate_entrainment_l = (
        assumptions["entrainment_l_per_l"] if aqueous_return else 0.0
    )
    model = build_stages(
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
    model.case.physical_feed = feed
    model.case.design = dict(scenario)
    model.case.solvent = solvent
    model.case.conserved_names, model.case.omitted_moieties = conserved, omitted
    model.case.name = case
    if aqueous_return:
        # The anchor includes recycled lithium. Report the fresh feed basis.
        model.case.design["site_basis_li_mol_l"] = feed["model_feed"]["Li"]
    if retained_stages is None:
        profiles = [single_contact_profile(model, scenario)] * stages
    else:
        profiles = [
            row["outlet_mol_per_raw_l"]
            for row in _interpolated(retained_stages, stages)
        ]
    initialize(model, profiles)
    decisions(model, organic_recycle=aqueous_return)
    if aqueous_return:
        from prommis.produced_water import stripping

        stripping.connect_strip(
            model, case, assumptions, design_range["strip_aqueous_to_organic_bounds"]
        )
        initialize(model, profiles)
    return model


def _interpolated(rows, n):
    """Sample the nearest retained outlets at evenly spaced stage positions."""
    return [rows[round(k * (len(rows) - 1) / max(n - 1, 1))] for k in range(n)]


def build_d2(
    job, retained, *, brine=None, custom=False, model=None, physical_water=False
):
    """Apply the integrated plant recipe and connect the strip recycle."""
    raw = brine if brine is not None else feeds.raw_feed(job["site"])
    if not custom and any(
        retained["candidate"][key] != job[key] for key in ("site", "solvent", "case")
    ):
        raise ValueError("Fixed design and candidate conditions differ")
    assumptions = feeds.process_assumptions() | {
        "strip_aqueous_to_organic": job["strip_aqueous_to_organic"]
    }
    assumptions.update(job["process_assumptions"])
    if custom and "fixed_design" not in job:
        job["fixed_design"] = feeds.square_recipe(
            raw["mol"]["Li"], job["design_range"], job["stages"]
        )
    settings = job.get("fixed_design", {})
    if "strip_aqueous_to_organic" in settings:
        assumptions["strip_aqueous_to_organic"] = settings["strip_aqueous_to_organic"]
    fixed = {
        k: settings.get(k, retained["fixed_design"][k])
        for k in ("B", "S", "O_A", "Sr_decade")
    }
    fresh_li = raw["mol"]["Li"]
    ratio = fixed["O_A"]
    site_basis = fresh_li
    if custom:
        site_basis = fresh_li / (1 - feeds.RECYCLED_LI_FRACTION)
    else:
        minimum, maximum = job["design_range"]["sites_mol_l"]
        if not minimum <= fixed["S"] * fresh_li / ratio <= maximum:
            site_basis = retained["sites_mol_l_organic"] * ratio / fixed["S"]
    anchor = dict(
        fixed,
        site_basis_li_mol_l=site_basis,
        ln_K_Li_Mg_Ca=job["d2_aqueous"]["ln_k"],
    )
    if job["solvent"] not in feeds.SOLVENTS or job["scope"] not in feeds.SCOPES:
        raise ValueError("Unknown D2EHDTPA solvent or process scope")
    feed = feeds.extraction_feed(
        raw, job["solvent"], job["scope"], physical_water=physical_water
    )
    feed["raw_brine"] = raw
    model = build_cascade(
        feed,
        solvent=job["solvent"],
        stages=job["stages"],
        scenario=anchor,
        design_range=job["design_range"],
        packet_id=job["d2_aqueous"]["packet"],
        aqueous_return=True,
        model=model,
        retained_stages=None if custom else retained["stages"],
        case=job["case"],
        assumptions=assumptions,
    )
    return model, raw, assumptions


def single_contact_profile(model, design):
    """Seed each species from one equilibrium contact on the specified feed."""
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
    """Fix BuPhen molarity, site supply and O/A and link them to inlet flows."""
    fs, record, d = (
        model.fs,
        feeds.SOLVENTS[model.case.solvent]["design"],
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
    if organic_recycle:
        links = {"diluent": diluent * organic_volume}
        for s, total in (("naa", sites), ("buphen", B * organic_volume)):
            moiety = rc.MOIETIES["A" if s == "naa" else "B"]
            links[s] = total - sum(
                moiety.get(c, 0.0) * fs.boundary[c]
                for c in rc.COMPLEX.values()
                if c in fs.boundary
            )
    else:
        links = {
            "buphen": B * organic_volume,
            "naa": sites,
            "diluent": diluent * organic_volume,
        }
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
    """Release design controls and minimize cost subject to lithium extraction."""
    target = (
        feeds.SOLVENTS[model.case.solvent]["design"]["li_target"]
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


def _scaled_kkt(logfile):
    """Read IPOPT's convergence errors in the explicitly scaled coordinates."""
    text = Path(logfile).read_text(encoding="utf-8") if Path(logfile).is_file() else ""
    return {
        key: float(matches[-1])
        for key, label in (
            ("stationarity", "Dual infeasibility"),
            ("complementarity", "Complementarity"),
            ("feasibility", "Constraint violation"),
            ("bound_violation", "Variable bound violation"),
            ("overall_error", "Overall NLP error"),
        )
        if (matches := re.findall(r"^" + label + r"\.*:\s+(\S+)", text, re.MULTILINE))
    }


def _kkt(model):
    """Record KKT residuals in the original model's coordinates."""
    configure_asl()
    nlp = PyomoNLP(model)
    variables, constraints = nlp.get_pyomo_variables(), nlp.get_pyomo_constraints()
    x = np.array([value(v) for v in variables])
    dual = -np.array([model.dual.get(c, 0.0) for c in constraints])
    zl = np.array([model.ipopt_zL_out.get(v, 0.0) for v in variables])
    zu = -np.array([model.ipopt_zU_out.get(v, 0.0) for v in variables])
    nlp.set_primals(x)
    nlp.set_duals(dual)
    g = nlp.evaluate_constraints()
    lower, upper = nlp.primals_lb(), nlp.primals_ub()
    gl, gu = nlp.constraints_lb(), nlp.constraints_ub()
    lf, uf = np.isfinite(lower), np.isfinite(upper)
    rows = np.flatnonzero(gl < gu)
    up, down = np.maximum(dual[rows], 0.0), np.maximum(-dual[rows], 0.0)
    up_finite, down_finite = np.isfinite(gu[rows]), np.isfinite(gl[rows])
    stationarity = (
        nlp.evaluate_grad_objective() + nlp.evaluate_jacobian().T @ dual - zl + zu
    )
    return {
        "stationarity": float(np.max(abs(stationarity))),
        "complementarity": float(
            max(
                np.max(abs(zl[lf] * (x - lower)[lf]), initial=0),
                np.max(abs(zu[uf] * (upper - x)[uf]), initial=0),
                np.max(abs(up[up_finite] * (gu - g)[rows][up_finite]), initial=0),
                np.max(abs(down[down_finite] * (g - gl)[rows][down_finite]), initial=0),
            )
        ),
        "feasibility": float(
            max(
                np.max(np.maximum(gl - g, 0)),
                np.max(np.maximum(g - gu, 0)),
                np.max(np.maximum(lower - x, 0)),
                np.max(np.maximum(x - upper, 0)),
            )
        ),
        "multiplier_sign": float(
            max(
                np.max(-zl),
                np.max(-zu),
                np.max(up[~up_finite], initial=0),
                np.max(down[~down_finite], initial=0),
                0,
            )
        ),
    }


def _load_scaled_solution(model, scaled):
    """Map the returned primal and IPOPT multipliers back to the physical model."""
    factors = scaled.component_scaling_factor_map
    objective = next(scaled.component_data_objects(Objective, active=True))
    objective_factor = factors[objective]
    for original in model.component_data_objects(Var):
        if not original.fixed:
            variable = scaled.find_component(original.name)
            if variable.value is not None:
                original.set_value(
                    variable.value / factors[variable], skip_validation=True
                )
    for name in ("dual", "ipopt_zL_out", "ipopt_zU_out"):
        target = getattr(model, name)
        target.clear()
        for component, multiplier in getattr(scaled, name).items():
            target[model.find_component(component.name)] = (
                multiplier * factors[component] / objective_factor
            )


def _ipopt(model, directory, options):
    """Run IPOPT and return its result or the error raised on exit."""
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / "ipopt.opt"
    path.write_text(
        "".join(f"{key} {item}\n" for key, item in options.items()), encoding="utf-8"
    )
    try:
        return SolverFactory(
            "ipopt",
            executable=shutil.which(
                "ipopt", path=idaes.bin_directory
            ),  # ipopt.exe on Windows
            # IPOPT splits option values at spaces; relative to the tutorial folder the path has none.
            options={"option_file_name": os.path.relpath(path)},
        ).solve(model, logfile=str(directory / "ipopt.log"), load_solutions=False)
    except ApplicationError as error:
        return error
    except ValueError as error:
        # Pyomo refuses to load a point returned with an IPOPT error status.
        if "bad status" not in str(error):
            raise
        return error


def _attempt(name, result, directory):
    """IPOPT's exit message and iteration count of one attempt, read from its log."""
    log = Path(directory) / "ipopt.log"
    text = log.read_text(encoding="utf-8", errors="replace") if log.exists() else ""
    found = {
        key: re.findall(pattern, text)
        for key, pattern in (
            ("iterations", r"Number of Iterations\.+:\s+(\d+)"),
            ("exit", r"EXIT: (.+)"),
        )
    }
    return {
        "attempt": name,
        "message": (
            found["exit"][-1].strip()
            if found["exit"]
            else (
                str(result)
                if isinstance(result, Exception)
                else str(result.solver.message)
            )
        ),
        "iterations": int(found["iterations"][-1]) if found["iterations"] else None,
    }


def _optimal(result):
    return (
        not isinstance(result, Exception)
        and check_optimal_termination(result)
        and "Optimal Solution Found" in str(result.solver.message)
    )


class SolventExtractionScaler(CustomScalerBase):
    """Scale IPOPT variables and constraints from the initialized flowsheet.

    Use powers of two so that restoring physical units is exact in binary.
    """

    @staticmethod
    def _inverse_magnitude(magnitude):
        if not magnitude:
            return 1.0
        # Choose a decade from the nominal, then use its nearest binary scale.
        # IPOPT can divide out a power of two exactly when evaluating the raw NLP.
        return 2.0 ** -round(round(math.log10(magnitude)) * math.log2(10))

    def variable_scaling_routine(self, model, overwrite=False, submodel_scalers=None):
        fs = model.fs
        amounts = ComponentMap()
        if hasattr(fs, "stage"):
            inventory = {}
            for species, feed in fs.boundary.items():
                outlets = [fs.stage[k].outlet[species] for k in fs.stages]
                nominal = max(abs(v.value or 0.0) for v in (feed, *outlets))
                inventory[species] = nominal
                for flow in outlets:
                    amounts[flow] = nominal
                amounts[feed] = abs(feed.value or 0.0) or nominal
            unit = fs.extraction.mscontactor
            for component in (
                unit.heterogeneous_reaction_extent,
                unit.aqueous_heterogeneous_reactions_generation,
                unit.organic_heterogeneous_reactions_generation,
            ):
                for index, variable in component.items():
                    # A transfer is a difference of flows, which can round to zero at the starting point.
                    amounts[variable] = inventory[index[-1]]
        for variable in model.component_data_objects(Var):
            if variable.parent_component().local_name == "split_fraction":
                magnitude = 1.0
            else:
                magnitude = amounts.get(variable, abs(variable.value or 0.0))
            if (
                not magnitude
                and not variable.fixed
                and variable.lb is not None
                and variable.ub is not None
            ):
                magnitude = variable.ub - variable.lb
            self.set_variable_scaling_factor(
                variable, self._inverse_magnitude(magnitude), overwrite=overwrite
            )

    def constraint_scaling_routine(self, model, overwrite=False, submodel_scalers=None):
        fs = model.fs
        outlets = ComponentMap()
        if hasattr(fs, "stage"):
            unit = fs.extraction.mscontactor
            for k in fs.stages:
                reactions = unit.heterogeneous_reactions[fs.time.first(), k]
                for s, row in reactions.equilibrium_constraint.items():
                    outlets[row] = fs.stage[k].outlet[s]
        for equation in model.component_data_objects(Constraint, active=True):
            if equation in outlets:
                # Scale by the dissolved or outlet amount without evaluating ePC-SAFT at nominal inputs.
                factor = self.get_scaling_factor(outlets[equation])
            else:
                terms = self.get_sum_terms_nominal_values(equation)
                factor = self._inverse_magnitude(max(map(abs, terms), default=0.0))
            self.set_constraint_scaling_factor(equation, factor, overwrite=overwrite)
        for objective in model.component_data_objects(Objective, active=True):
            expr = objective.expr
            while expr.is_named_expression_type():
                expr = expr.expr
            if isinstance(expr, DivisionExpression):
                numerator, denominator = expr.args
                magnitude = sum(
                    map(abs, self.get_sum_terms_nominal_values(numerator))
                ) / (abs(sum(self.get_sum_terms_nominal_values(denominator))) or 1.0)
            else:
                magnitude = (
                    sum(map(abs, self.get_sum_terms_nominal_values(expr)))
                    if expr.is_potentially_variable()
                    else abs(value(expr))
                )
            get_scaling_factor_suffix(objective.parent_block())[objective] = (
                self._inverse_magnitude(magnitude)
            )

    def limit_variable_scaling(self, model, dual_error_amplification):
        # Raw dual residual = scaled residual times variable scale / objective scale.
        objective = next(model.component_data_objects(Objective, active=True), None)
        objective_factor = (
            1.0
            if objective is None
            else get_scaling_factor_suffix(objective.parent_block())[objective]
        )
        limit = dual_error_amplification * objective_factor
        for variable in model.component_data_objects(Var):
            if self.get_scaling_factor(variable) > limit:
                self.set_variable_scaling_factor(variable, limit, overwrite=True)


def solve(
    model,
    directory,
    *,
    wall_seconds=EXTRACTION_WALL_SECONDS,
    hessian="exact",
    max_iterations=50,
):
    """Run IPOPT once on the model scaled by the IDAES suffixes."""
    directory = Path(directory).resolve()
    options = {
        "print_user_options": "yes",
        "hessian_approximation": hessian,
        "bound_relax_factor": 0.0,
        "nlp_scaling_method": "none",
        "tol": 1e-11,
        "constr_viol_tol": RELATIVE_CLOSURE_TOLERANCE
        / max(1.0, value(model.fs.washed_feed_l_per_raw_l)),
        "dual_inf_tol": 1e-7,
        "compl_inf_tol": 1e-7,
        "max_iter": max_iterations,
        "acceptable_iter": 0,
        "bound_push": 1e-8,
        "bound_frac": 1e-8,
        "mu_init": 1e-6,
        "max_cpu_time": float(wall_seconds),
    }
    if len(model.fs.stages) == 1:
        options["expect_infeasible_problem"] = "yes"
    started = time.monotonic()
    scaler = SolventExtractionScaler(
        overwrite=True,
        max_variable_scaling_factor=2.0**14,
        max_constraint_scaling_factor=2.0**33,
        min_variable_scaling_factor=2.0**-33,
        min_constraint_scaling_factor=2.0**-33,
    )
    dual_error_amplification = 2.0 ** math.ceil(
        math.log2(options["dual_inf_tol"] / options["tol"])
    )
    scaler.scale_model(
        model,
        second_stage_fill_in=[
            lambda m: scaler.limit_variable_scaling(m, dual_error_amplification)
        ],
    )
    for name in ("dual", "ipopt_zL_out", "ipopt_zU_out"):
        if not hasattr(model, name):
            setattr(model, name, Suffix(direction=Suffix.IMPORT))
    # IPOPT tests the input-space absolute tolerances before its internal scaling.
    scaled = TransformationFactory("core.scale_model").create_using(model, rename=False)
    left = wall_seconds - (time.monotonic() - started)
    if left <= 0:
        raise TimeoutError("candidate wall budget exhausted")
    options["max_cpu_time"] = left
    model.case.solved_values = None
    attempt, result = "user-scaling", _ipopt(scaled, directory, options)
    attempts = [_attempt(attempt, result, directory)]
    optimal = _optimal(result)
    model.case.solution = {
        "termination": "optimal" if optimal else "unresolved",
        "kkt": None,
        "scaled_kkt": _scaled_kkt(directory / "ipopt.log"),
        "attempt": attempt,
        "solve_and_kkt_s": time.monotonic() - started,
        "options": options,
        "attempts": attempts,
    }
    if not isinstance(result, Exception) and len(result.solution):
        scaled.solutions.load_from(result, ignore_invalid_labels=True)
        _load_scaled_solution(model, scaled)
        try:
            model.case.solution["kkt"] = _kkt(model)
        except PyNumeroEvaluationError as error:
            model.case.solution["raw_kkt_unavailable"] = str(error)
        model.case.solution["solve_and_kkt_s"] = time.monotonic() - started
    if not optimal:
        raise RuntimeError(
            "IPOPT unresolved: "
            + (
                f"{type(result).__name__}: {result}"
                if isinstance(result, Exception)
                else str(result.solver.termination_condition)
            )
            + "; attempts: "
            + json.dumps(attempts)
        )
    model.case.solved_values = tuple(v.value for v in model.component_data_objects(Var))
    return model.case.solution


def configure_asl():
    """Locate the ASL library installed alongside IDAES solvers."""
    from pyomo.contrib.pynumero.asl import AmplInterface

    # IDAES installs its ASL beside IPOPT, which need not be on the process search path.
    if not AmplInterface.available():
        library = Path(idaes.bin_directory) / "libpynumero_ASL.so"
        if library.is_file():
            AmplInterface.libname = str(library)
