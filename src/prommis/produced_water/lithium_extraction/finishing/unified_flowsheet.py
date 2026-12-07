#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Mars Hill four-stage D2 plant and carbonate finishing on one steady-state flowsheet."""

import csv
from tempfile import TemporaryDirectory
from typing import Literal

import pyomo.environ as pe

import numpy as np

from prommis.produced_water.lithium_extraction.extraction import (
    d2ehdtpa_buphen_stage as d2_stage,
)
from prommis.produced_water.lithium_extraction.extraction import stage
from prommis.produced_water.lithium_extraction.finishing.finishing import (
    HOURS,
    LATENT,
    build_model,
    solve_model,
    water_saturation_bar,
)
from prommis.produced_water.lithium_extraction.paths import REPO_ROOT
from prommis.produced_water.lithium_extraction.process import (
    candidate,
    levelized_designs,
    mother_liquor_return,
)
from prommis.produced_water.lithium_extraction.process import waters as brines
from prommis.produced_water.lithium_extraction.process import (
    whole_process as full_process,
)
from prommis.produced_water.lithium_extraction.process.levelized_costing import attach

HERE = REPO_ROOT / "analyses/prototypes/end_to_end_battery_grade_sx"
UPSTREAM = ("O_A", "B", "S", "strip_aqueous_to_organic")


def build_unified(
    *,
    square=False,
    square_solver=None,
    upstream_free=(),
    initialize=False,
    finish_inputs=None,
    process_inputs=None,
    record=None,
    job_inputs=None,
    objective_inputs=None,
    bleed_return: Literal["none", "extraction", "carbonation"] = "none",
    bleed_return_fraction: float = 0.0,
):
    """Build the coupled plant and optionally return a fraction of the finishing bleed.

    Return cooling enters the objective and finishing accounts when enabled.
    The solution report also includes combined balance diagnostics.
    """
    if bleed_return not in ("none", "extraction", "carbonation"):
        raise ValueError(f"Unknown finishing bleed destination: {bleed_return!r}")
    if not 0 <= bleed_return_fraction <= 1:
        raise ValueError("Finishing bleed return fraction must lie in [0, 1]")
    if bleed_return == "none" and bleed_return_fraction:
        raise ValueError(
            "A positive finishing bleed return fraction requires a destination"
        )
    if record is None:
        _, record = levelized_designs.selected_plants()["MarsHill", "all_data"]
    job = record["candidate"] | (job_inputs or {})
    job["objective"] = job["objective"] | (objective_inputs or {})
    settings = job["process_assumptions"] | {
        "mother_liquor_return": record["mother_liquor_return"]["return_fraction"]
    }
    settings.update(process_inputs or {})
    model, raw, _, assumptions = candidate.build_d2(
        job | {"process_assumptions": settings}, retained=record, replay=True
    )
    fs = model.fs
    full_process.connect_units(
        model, initial=record["full_process"], assumptions=assumptions
    )
    for var in model.component_data_objects(pe.Var):
        if not var.fixed and var.name in record["state_at_release"]:
            var.set_value(record["state_at_release"][var.name], skip_validation=True)
    attach(model, job["objective"])
    if square:
        d2_stage.release(model, job["objective"], minimum_li_extraction=0)
        fs.design.li_target.deactivate()
        for key, setting in zip(UPSTREAM, (1.50, 1.0, 1.20, 0.22), strict=True):
            if key not in upstream_free:
                model.case.decisions[key].fix(setting)
        if square_solver is None:
            with TemporaryDirectory() as scratch:
                stage.solve(model, scratch, wall_seconds=120, debit=lambda _: None)
        else:
            pe.assert_optimal_termination(square_solver.solve(model))
    for objective in model.component_data_objects(pe.Objective, active=True):
        objective.deactivate()
    fs.crude_mol_h = pe.Expression(
        expr=fs.carbonation.product_mol * 1000 * job["objective"]["capacity_m3_h"]
    )
    production = fs.plant_production * fs.plant_costing.capacity_factor / 1000
    fs.finishing_feed_t_y = pe.Var(
        initialize=pe.value(production), domain=pe.PositiveReals
    )
    fs.crude_to_finishing = pe.Constraint(expr=fs.finishing_feed_t_y == production)
    mother = {
        "Na": fs.carbonation.mother["Na"] / fs.carbonation.water_kg,
        "K": 0.01,
        "Cl": fs.carbonation.nacl_mol_kg + 0.01,
    }
    with (HERE / "results/five_water_battery_grade.csv").open() as stream:
        baseline = next(
            r
            for r in csv.DictReader(stream)
            if r["water"] == "MarsHill" and r["route"] == "D2"
        )
    t = float(baseline["hot_C"])
    baseline["hot_excess_bar"] = float(
        baseline["hot_total_bar"]
    ) - water_saturation_bar(t)
    settings = (
        dict(zip(FINISH, SQUARE_FINISH, strict=True))
        if square
        else {k: float(baseline[k]) for k in FINISH}
    )
    build_model(
        fs.finishing_feed_t_y,
        fs.plant_costing.cost_of_production * 1000,
        mother,
        model=model,
        derivatives="exact",
        **(finish_inputs or {}),
    )
    pe.TransformationFactory("contrib.constraints_to_var_bounds").apply_to(
        fs.finishing_costing
    )
    controls = {k: model.case.decisions[k] for k in UPSTREAM}
    controls.update(finishing_controls(fs))
    pe.TransformationFactory("contrib.constraints_to_var_bounds").apply_to(
        fs.plant_costing
    )
    for key, var in controls.items():
        if key in UPSTREAM:
            var.fix(pe.value(var) if square else record["fixed_design"][key])
        else:
            var.fix(settings[key])
    fs.raw_to_crude = pe.Expression(
        expr=2 * fs.carbonation.product_mol / raw["mol"]["Li"]
    )
    fs.crude_kg_h = pe.Expression(expr=fs.finishing_feed_t_y * 1000 / HOURS)
    model.unified_candidate = job
    if bleed_return != "none":
        _connect_finishing_return(model, bleed_return, bleed_return_fraction)

    def initialize_finishing():
        """Seed the connected train from its fixed-control stand-alone solution."""
        finish_seed = build_model(
            pe.value(production),
            pe.value(fs.plant_costing.cost_of_production) * 1000,
            {k: pe.value(v) for k, v in mother.items()},
        )
        for key, var in finishing_controls(finish_seed.fs).items():
            var.fix(pe.value(controls[key]))
        solve_model(finish_seed)
        for v in finish_seed.component_data_objects(pe.Var):
            target = model.find_component(v.name)
            if target is not None and not target.fixed and v.value is not None:
                target.set_value(v.value, skip_validation=True)

    model.initialize_finishing = initialize_finishing
    if initialize:
        initialize_finishing()
    return model, controls


# A conservative bleed keeps the fixed finishing specification attainable as cake assay changes.
FINISH = (
    "cold_C",
    "hot_C",
    "cold_total_bar",
    "hot_excess_bar",
    "bleed_fraction",
    "sensible_recovery",
)
SQUARE_FINISH = (25.0, 90.0, 2.0, 0.20, 0.16, 0.85)


def finishing_controls(fs):
    return dict(
        cold_C=fs.bicarbonation.tc,
        hot_C=fs.decarbonation.th,
        cold_total_bar=fs.bicarbonation.pc,
        hot_excess_bar=fs.decarbonation.excess,
        bleed_fraction=fs.decarbonation.bleed,
        sensible_recovery=fs.economizer.hx,
    )


def _connect_finishing_return(m, route, fraction):
    fs = m.fs
    fs.finishing_return = b = pe.Block()
    b.fraction = pe.Param(mutable=True, within=pe.UnitInterval, initialize=fraction)
    hot = fs.economizer.hot_feed
    split = fs.decarbonation.bleed
    q = 1000 * m.unified_candidate["objective"]["capacity_m3_h"]
    b.volume = pe.Expression(expr=b.fraction * hot.liquid_m3_h * split / (1 - split))
    liters = b.volume * 1000 / q
    counts = {
        e: liters * hot.vars[e.lower() + "_mol_l"] for e in ("Li", "Na", "Cl", "K")
    }
    # KCl is a passive salt on the upstream Li/Na/Cl basis.
    counts["Cl"] -= counts["K"]
    counts["C"] = (counts["Li"] + counts["Na"] - counts["Cl"]) / 2
    counts["H2O"] = liters * hot.water_equiv_mol_l
    b.stream = pe.Expression(counts, initialize=counts)
    b.degassed_co2 = pe.Expression(expr=liters * hot.excess_co2_mol_l)
    if route == "extraction":
        loop = fs.mother_liquor_return
        conditioned = mother_liquor_return.condition(b.stream)
        for e, n in conditioned.items():
            target = loop.conditioned[e]
            target.set_value(target.expr + n)
    else:
        for e, eq in fs.carbonation.concentrate.items():
            inlet, concentrate = eq.expr.args
            eq.set_value(inlet == concentrate + b.stream[e])
    # Cool the returned hot bleed to the upstream 25 C utility basis.
    b.cool_MJ_h = pe.Expression(expr=b.volume * 4.18 * (fs.decarbonation.th - 25))
    dry_kg_h = fs.decarbonation.cake.lce_kg_h
    # USD/GJ times MJ/h per kg/h equals USD/t.
    b.cool_cost = pe.Expression(expr=0.35 * b.cool_MJ_h / dry_kg_h)
    m.obj.set_value(m.obj.expr + b.cool_cost / 1000)
    report_finishing = m.report_solution

    def report(log):
        row, costs, diag = report_finishing(log)
        cooling = pe.value(b.cool_cost)
        costs["Finishing bleed return cooling"] = cooling
        row["train_usd_t"] += cooling
        row["total_usd_t"] += cooling
        diag["finishing_return"] = _finishing_return_diagnostics(m, route, row, diag)
        return row, costs, diag

    m.report_solution = report


def _raffinate_tracer_fraction(fs, element, complex_id):
    """First pass of tagged aqueous feed, with isotopic mixing at each equilibrium contact."""
    aq = d2_stage.rc.ION[element][0]
    aqueous = np.array([pe.value(fs.stage[k].outlet[aq]) for k in fs.stages])
    organic = np.array([pe.value(fs.stage[k].outlet[complex_id]) for k in fs.stages])
    into_previous = organic[1:].copy()
    into_previous[-1] -= pe.value(fs.raffinate_entrained_organic[complex_id])
    balance = (
        np.diag(aqueous + organic)
        - np.diag(aqueous[:-1], -1)
        - np.diag(into_previous, 1)
    )
    feed = np.zeros(len(aqueous))
    feed[0] = 1
    tag = np.linalg.solve(balance, feed)
    exits = [
        aqueous[-1] * tag[-1],
        organic[0] * tag[0],
        (organic[-1] - into_previous[-1]) * tag[-1],
    ]
    assert np.isclose(sum(exits), 1) and min(exits) >= 0
    return exits[0]


def external_heat_terms(m, row):
    fs = m.fs
    hx = fs.economizer
    # Net utility heat across both plants. Condenser latent duty cancels hot-flash steam.
    upstream_heat = pe.value(m.case.plant_inputs["purchases"]["purchased_heat"][0])
    f = fs.finishing_costing
    supplied = (
        upstream_heat
        + row["steam_t_h"] * 1000 * LATENT
        - 1000 * pe.value(f.component("Cooling water service")[0])
    )
    primary = (
        pe.value(fs.plant_carbonation_heater.size)
        + pe.value(fs.crude_kg_h) * (1 / 0.895 - 1 / 0.995) * (317.5 / 136.1) * LATENT
    )
    delta_t = row["hot_C"] - row["cold_C"]
    net_sensible = (
        (row["circulation_m3_h"] - pe.value(hx.hot_feed.liquid_m3_h)) * 4.18 * delta_t
    )
    decomposition = (
        row["co2_return_kg_h"] / pe.value(fs.decarbonation.co2_capture) / 44.01 * 50
    )
    dry_heat = row["dry_product_kg_h"] * (0.105 / 0.895) * (317.5 / 136.1) * LATENT
    wash_heat = pe.value(fs.crude_kg_h) * 0.25 * 0.00418 * (70 - 25)
    return supplied, sum((primary, net_sensible, decomposition, dry_heat, wash_heat))


def _finishing_return_diagnostics(m, route, row, diag):
    fs, b = m.fs, m.fs.finishing_return
    c, loop = fs.carbonation, fs.mother_liquor_return
    q = m.unified_candidate["objective"]["capacity_m3_h"] * 1000
    ret = {e: pe.value(n) for e, n in b.stream.items()}
    purge = c.splitter.purge_state[0].flow_mol_comp
    # Fresh boundary is captured before the D2 reporter synchronizes inlet states.
    aq = m.case.physical_feed["model_feed"]
    raff = fs.stage[len(fs.stages)].outlet
    recycle = fs.organic_recycle
    r = {}
    carry = fs.cleanup.solute_loss_fraction
    for e, complex_id in (("Li", d2_stage.rc.COMPLEX["Li"]), ("Na", "naa")):
        cleanup = fs.strip.metals[e] + (
            fs.cleanup.naoh_mol + 2 * fs.cleanup.na2co3_mol if e == "Na" else 0
        )
        supply = aq[e] + (
            recycle.regeneration_naoh
            + fs.cleanup.naoh_mol
            + 2 * (fs.cleanup.na2co3_mol + c.carbonate_mol)
            if e == "Na"
            else 0
        )
        losses = (
            raff[d2_stage.rc.ION[e][0]]
            + fs.raffinate_entrained_organic[complex_id]
            + recycle.strip_loss[complex_id]
            + carry * cleanup
            + (1 - loop.fraction) * purge[e]
        )
        product = 2 * c.product_mol if e == "Li" else 0
        # Upstream uses inputs minus outputs. Finishing reports outputs minus inputs.
        r[e] = (
            pe.value(supply + ret[e] - losses - product)
            - diag["finishing_loop_mol_per_raw_l"][e]
        )
    acid = 2 * (loop.returned["C"] + (ret["C"] if route == "extraction" else 0))
    r["Cl"] = pe.value(
        aq["Cl"]
        + fs.strip.acid_mol
        + acid
        + ret["Cl"]
        - raff["chloride-anion"]
        - fs.strip.acid_mol * carry
        - (1 - loop.fraction) * purge["Cl"]
    )
    r["Cl"] -= diag["finishing_loop_mol_per_raw_l"]["Cl"]
    water = fs.cleanup.water
    fresh_carbon = water["concentrate_water_kg"]
    mw = brines.WATER_MOLAR_MASS_KG
    w_carbon = pe.value(
        fresh_carbon
        + (ret["H2O"] * mw if route == "carbonation" else 0)
        - purge["H2O"] * mw
    )
    w_mix = pe.value(
        (fs.boundary["water"] - aq["water"] - loop.conditioned["H2O"]) * mw
    )
    w_clean = pe.value(
        water["combined_filtrate_water_kg"]
        + water["concentrator_trim_water_kg"]
        - water["concentrator_vapor_kg"]
        - fresh_carbon
    )
    supplied, uses = external_heat_terms(m, row)
    return_cooling = pe.value(b.cool_MJ_h)
    supplied -= return_cooling
    uses -= return_cooling
    prep = fs.strip.preparation
    conditioning_carrier = loop.conditioned["HCl31_kg"] * (
        1 - mother_liquor_return.flowsheet.hcl_stock_fraction()
    )
    # Physical raw-to-raffinate water uses the retained inlet projection, which
    # cancels between raw and raffinate. Include hydrogen equivalents of purge.
    w_external = pe.value(
        (
            aq["water"]
            - raff["water"]
            - (1 - loop.fraction) * purge["H2O"]
            + ret["H2O"]
            + acid / 2
        )
        * mw
        + prep["stock_water_kg"]
        + prep["fresh_dilution_water_kg"]
        + conditioning_carrier
        + water["neutralization_reaction_water_kg"]
        + water["fresh_wash_water_kg"]
        + water["concentrator_trim_water_kg"]
        - water["concentrator_vapor_kg"]
        - water["final_cake_water_kg"]
    )
    return dict(
        first_pass_raffinate_pct={
            e: 100 * _raffinate_tracer_fraction(fs, e, s)
            for e, s in (("Na", "naa"), ("Li", d2_stage.rc.COMPLEX["Li"]))
        },
        balance_mol_raw_l=r,
        water_residual_kg_raw_l={
            "external": w_external - diag["finishing_loop_mol_per_raw_l"]["H"] * mw / 2,
            "carbonation": w_carbon,
            "extraction_mixer": w_mix,
            "concentrator": w_clean,
            "finishing": diag["finishing_loop_mol_per_raw_l"]["H"] * mw / 2,
        },
        heat_residual_MJ_h=supplied - uses,
        heat_net_MJ_h=supplied,
        return_mol_raw_l=ret,
        sx_li_transfer_pct=100
        * (
            1
            - pe.value(
                raff[d2_stage.rc.ION["Li"][0]] / fs.boundary[d2_stage.rc.ION["Li"][0]]
            )
        ),
        raffinate_na_mol_raw_l=pe.value(raff[d2_stage.rc.ION["Na"][0]]),
        sx_na_aqueous_out_to_in=pe.value(
            raff[d2_stage.rc.ION["Na"][0]] / fs.boundary[d2_stage.rc.ION["Na"][0]]
        ),
        raw_l_h=q,
        upstream_mother_na_mol_kg=pe.value(c.mother["Na"] / c.water_kg),
        upstream_mother_cl_mol_kg=pe.value(c.nacl_mol_kg),
        upstream_purge_to_extraction=pe.value(loop.fraction),
        inert_kcl_to_raffinate_mol_raw_l=ret["K"]
        * (1 if route == "extraction" else pe.value(loop.fraction)),
        inert_kcl_to_crude_bleed_mol_raw_l=ret["K"]
        * (0 if route == "extraction" else 1 - pe.value(loop.fraction)),
        return_cool_MJ_h=return_cooling,
        return_m3_h=pe.value(b.volume),
        excess_co2_vent_mol_h=pe.value(b.degassed_co2) * q,
    )
