#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
r"""
Produced-Water Lithium Solvent-Extraction Plant
===============================================

Author: Tanner Polley

This steady-state flowsheet recovers lithium from produced water as
battery-grade lithium carbonate.

Implementation
--------------

Countercurrent solvent extraction with D2EHDTPA and BuPhen transfers
lithium from the brine to the organic phase. Acid stripping recovers
the lithium and returns the regenerated solvent to extraction. Hardness
removal and mechanical vapor recompression concentrate the strip liquor
before lithium carbonate precipitation.

The finishing train washes the crude cake, dissolves it as bicarbonate,
polishes the liquor by ion exchange and precipitates lithium carbonate
by thermal decarbonation. A heat exchanger recovers sensible heat.
The finishing bleed can return to extraction or crude carbonation.

Degrees of Freedom
------------------

Fixing four upstream controls and six finishing controls gives a square
plant. Optimization releases all ten to minimize cost per tonne of product.

* Extraction and stripping use the organic-to-aqueous ratio, BuPhen
  molarity, extractant-to-lithium supply ratio and strip phase ratio.
* Finishing uses the two flash temperatures, bicarbonation pressure,
  decarbonation excess pressure, bleed fraction and heat recovery.

Default Flowsheet Specifications
--------------------------------

The integrated plant treats 1,000 :math:`\mathrm{m^3/h}` of Mars Hill
brine in four extraction stages. The product specifications require at
least 99.5 wt% lithium carbonate and at most 100 ppm sodium. The standalone
teaching cascade uses three stages and softened MS-2 brine.

Live solves require ``epcsaft >= 0.2.1``. IDAES releases without flash
phase routing also require ``epcsaft-pse`` for finishing.
"""

import logging
import os
import re
import tempfile
import warnings
from contextlib import contextmanager, redirect_stdout
from dataclasses import replace
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory

import pyomo.environ as pe

from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.models.costing import QGESS

from prommis.produced_water import (
    carbonation,
    cleanup_and_evaporation,
    costing,
    feeds,
    finishing,
    plant_duties,
    solvent_extraction,
)
from prommis.produced_water.feeds import (
    D2EHDTPA_BUPHEN,
    BrineFeed,
    OutsideDomain,
    SolventSystem,
    operating_window,
)
from prommis.produced_water.finishing_costing import HOURS
from prommis.produced_water.reporting import (
    costing_summary,
    detailed_stream_table,
    display_costing,
    display_results,
    input_register,
    stream_table,
    unit_inventory,
)

__all__ = [
    "BrineFeed",
    "SolventSystem",
    "D2EHDTPA_BUPHEN",
    "OutsideDomain",
    "operating_window",
    "build_extraction_cascade",
    "solve_extraction_cascade",
    "build_upstream",
    "add_finishing_package",
    "build",
    "set_operating_conditions",
    "set_scaling",
    "initialize_system",
    "solve_system",
    "add_costing",
    "optimize_model",
    "screen_operating_controls",
    "sweep_finishing_bleed",
    "input_register",
    "unit_inventory",
    "stream_table",
    "detailed_stream_table",
    "costing_summary",
    "display_results",
    "display_costing",
    "main",
]


def build_extraction_cascade(
    stages=None,
    *,
    O_A=None,
    B=None,
    S=None,
    solvent="D2EHDTPA-Figiel",
    site=None,
    brine=None,
    synthetic_softened=None,
    physical_water=False,
):
    """Build and initialize a standalone countercurrent extraction cascade.

    With no feed specified, use the softened MS2 teaching feed. Supplying a
    site or assay uses its reported ions unless synthetic softening is requested.
    For that feed, omitted controls are selected from the fresh-lithium basis.
    """
    system = (
        solvent
        if isinstance(solvent, SolventSystem)
        else SolventSystem(solvent, stages=3)
    )
    stages = system.stages if stages is None else stages
    chemistry = feeds.extraction_chemistry(
        system.name, ln_k=system.ln_K_Li_Mg_Ca, packet_id=system.packet_id
    )
    teaching_feed = brine is None and site is None
    if synthetic_softened is None:
        synthetic_softened = teaching_feed
    raw = feeds._resolve_brine(brine) or feeds.raw_feed(site or "MS2")
    feed = feeds.extraction_feed(
        raw,
        system.name,
        synthetic_softened=synthetic_softened,
        physical_water=physical_water,
    )
    limits = feeds.merge_design_range(feeds.CALIBRATED_RANGE, system.design_range)
    controls = {k: v for k, v in dict(B=B, S=S, O_A=O_A).items() if v is not None}
    lithium = feed["model_feed"]["Li"]
    if teaching_feed:
        controls = dict(B=1.0, S=1.5, O_A=1.8153) | controls
    elif len(controls) < 3:
        controls = feeds.square_recipe(
            lithium, limits, stages, design_point=controls, recycled_li_fraction=0.0
        )
        controls.pop("strip_aqueous_to_organic")
    design = controls | {
        "Sr_decade": 0.0,
        "site_basis_li_mol_l": lithium,
        "ln_K_Li_Mg_Ca": chemistry["ln_k"],
    }
    recycle_assumed = feeds.internal_organic_recycle_assumed(controls["O_A"])
    with equilibrium_output():
        model = solvent_extraction.build_cascade(
            feed,
            solvent=system.name,
            stages=stages,
            scenario=design,
            design_range=limits,
            packet_id=chemistry["packet"],
        )
    model.internal_organic_recycle_assumed = recycle_assumed
    return model


def solve_extraction_cascade(model):
    """Solve a standalone D2EHDTPA/BuPhen extraction cascade and return the solver result."""
    with TemporaryDirectory() as logs, equilibrium_output():
        result = solvent_extraction.solve(model, logs)
    model.internal_organic_recycle_assumed = feeds.internal_organic_recycle_assumed(
        pe.value(model.case.decisions["O_A"])
    )
    result["internal_organic_recycle_assumed"] = model.internal_organic_recycle_assumed
    return result


def _square_solver():
    # The public conda installation includes the executable IPOPT interface.
    # Keep the fixed upstream recipe near its initialized bound values.
    return pe.SolverFactory(
        "ipopt",
        options=dict(
            tol=1e-9,
            bound_relax_factor=0,
            bound_push=1e-11,
            bound_frac=1e-11,
            mu_init=1e-8,
            max_iter=90,
        ),
    )


def build_upstream(
    model=None,
    *,
    brine=None,
    site="MarsHill",
    solvent=None,
    stages=None,
    capacity_m3_h=1000,
    square_start=False,
    design_point=None,
    physical_water=False,
):
    """Build the upstream SX, strip, cleanup, MVR, and crude carbonation train onto ``model``.

    Pass a Pyomo ``ConcreteModel`` (with or without an existing ``FlowsheetBlock`` at ``m.fs``)
    or omit ``model`` to create one automatically.
    """
    raw = feeds._resolve_brine(brine)
    system = solvent or D2EHDTPA_BUPHEN
    if stages is not None:
        system = replace(system, stages=stages)
    window = operating_window(
        site if raw is None else raw,
        solvent=system,
        physical_water=physical_water,
        design_point=design_point,
    )
    if window["diagnostic"]:
        raise OutsideDomain(window["diagnostic"])

    if window["design_range_extrapolated"]:
        warnings.warn(
            "SolventSystem.design_range extends beyond the calibrated D2EHDTPA/BuPhen "
            "range. The resulting plant estimates are exploratory.",
            UserWarning,
            stacklevel=2,
        )

    with costing_output(), equilibrium_output():
        record = feeds.reference_plant()
        job, raw, custom = feeds.resolve_plant_inputs(
            record,
            brine=raw,
            site=site,
            solvent=None if solvent == D2EHDTPA_BUPHEN else solvent,
            stages=stages,
            objective_inputs={"capacity_m3_h": capacity_m3_h},
            design_point=design_point,
            physical_water=physical_water,
        )
        model, raw, assumptions = solvent_extraction.build_d2(
            job,
            record,
            brine=raw,
            custom=custom,
            model=model,
            physical_water=physical_water,
        )
        fs = model.fs
        cleanup_and_evaporation.connect_cleanup(
            model,
            record["full_process"],
            assumptions,
            seed_li_scale=(
                raw["mol"]["Li"] / record["fixed_design"]["site_basis_li_mol_l"]
                if custom
                else None
            ),
        )
        objective = job["objective"]
        if custom:
            # Solve the new duties before selecting equipment. Keep trace
            # inventories within the thermodynamic model's interval.
            solver = pe.SolverFactory(
                "ipopt",
                options=dict(
                    tol=1e-9,
                    max_iter=180,
                    bound_push=1e-11,
                    bound_frac=1e-11,
                    bound_relax_factor=0,
                ),
            )
            pe.assert_optimal_termination(solver.solve(model))
            if feeds.retain_cleanup_bank(job, record, raw, solvent, physical_water):
                reference_dry = record["full_process"]["cleanup"]["dry_sludge_kg"]
                objective["cleanup_thickener_count"] = plant_duties.thickener_count(
                    1000 * capacity_m3_h * reference_dry
                )
                objective["cleanup_thickener_rating"] = {"lower": False}
        else:
            state = record["state_at_release"]
            for var in model.component_data_objects(pe.Var):
                if not var.fixed and var.name in state:
                    var.set_value(state[var.name], skip_validation=True)

        costing.attach_levelized(model, objective)
        if square_start or custom:
            solvent_extraction.release(model, objective, minimum_li_extraction=0)
            fs.design.li_target.deactivate()
            for key, setting in job.get("fixed_design", feeds.PUBLISHED_RECIPE).items():
                model.case.decisions[key].fix(setting)
            pe.assert_optimal_termination(_square_solver().solve(model))
        for obj in model.component_data_objects(pe.Objective, active=True):
            obj.deactivate()
        pe.TransformationFactory("contrib.constraints_to_var_bounds").apply_to(
            fs.plant_costing
        )
        controls = {k: model.case.decisions[k] for k in feeds.PUBLISHED_RECIPE}
        for key, var in controls.items():
            var.fix(
                pe.value(var) if square_start or custom else record["fixed_design"][key]
            )
        fs.crude_mol_h = pe.Expression(
            expr=fs.carbonation.product_mol * 1000 * capacity_m3_h
        )
        fs.raw_to_crude = pe.Expression(
            expr=2 * fs.carbonation.product_mol / raw["mol"]["Li"]
        )
    model.unified_candidate = job
    model._upstream_context = {
        "raw": raw,
        "record": record,
        "job": job,
        "custom": custom,
        "square": square_start,
    }
    model.brine_window = window
    model.operating_controls = controls
    model.operating_basis = {name: pe.value(var) for name, var in controls.items()}
    return model


def add_finishing_package(
    model,
    *,
    finishing_return_route="none",
    bleed_return=None,
    square_start=None,
    flash_builder=None,
    crude_cake_mother_mol_kg=None,
    crude_cake_hardness_kg_kg=None,
):
    """Connect finishing to the crude carbonate production and assay on ``model``.

    The finishing bleed can return to extraction or carbonation. A supplied
    ``bleed_return`` takes precedence over ``finishing_return_route``.
    """
    with costing_output(), equilibrium_output():
        model, controls = finishing.attach_finishing(
            model,
            bleed_return=bleed_return or finishing_return_route,
            square=square_start,
            flash_builder=flash_builder,
            crude_cake_mother_mol_kg=crude_cake_mother_mol_kg,
            crude_cake_hardness_kg_kg=crude_cake_hardness_kg_kg,
        )
    model.operating_controls = controls
    model.operating_basis = {name: pe.value(var) for name, var in controls.items()}
    return model


def build(
    model=None,
    *,
    brine=None,
    site="MarsHill",
    solvent=None,
    stages=None,
    finishing_return_route="none",
    capacity_m3_h=1000,
    square_start=False,
    bleed_return=None,
    flash_builder=None,
    design_point=None,
    physical_water=False,
    crude_cake_mother_mol_kg=None,
    crude_cake_hardness_kg_kg=None,
):
    """Build the complete plant on ``model``, creating a model if omitted.

    Pass a Pyomo ``ConcreteModel`` as ``model`` (standard IDAES/PrOMMiS pattern), plus optional
    ``brine`` (:class:`BrineFeed` or ``{ion: mg_L}`` dict), ``site``, ``solvent``
    (:class:`SolventSystem`), or ``stages`` to customize the plant. A ``design_point``
    mapping overrides the selected square controls within the selected range.
    Set ``physical_water=True`` to use the feed water mass instead of the nominal
    calibration inventory. The optional crude-cake assays supply K and Cl in
    mol/kg of mother liquor and Ca and Mg in kg/kg of crude lithium carbonate.

    When the installed IDAES ``Flash`` accepts ``phase_outlet_map``, the two finishing
    flashes are IDAES ``Flash`` units on the ePC-SAFT electrolyte property package and the
    economizer is an IDAES ``HeatExchanger``. Otherwise the finishing train uses the
    reactive electrolyte flash and the algebraic economizer. ``flash_builder`` overrides
    the choice.
    """
    model = build_upstream(
        model,
        brine=brine,
        site=site,
        solvent=solvent,
        stages=stages,
        capacity_m3_h=capacity_m3_h,
        square_start=square_start,
        design_point=design_point,
        physical_water=physical_water,
    )
    return add_finishing_package(
        model,
        finishing_return_route=finishing_return_route,
        bleed_return=bleed_return,
        square_start=square_start,
        flash_builder=flash_builder,
        crude_cake_mother_mol_kg=crude_cake_mother_mol_kg,
        crude_cake_hardness_kg_kg=crude_cake_hardness_kg_kg,
    )


def set_operating_conditions(model, **settings):
    """Fix four upstream and six finishing controls at the build recipe, with optional overrides."""
    unknown = settings.keys() - model.operating_controls.keys()
    if unknown:
        raise ValueError(f"Unknown controls: {sorted(unknown)}")
    for name, var in model.operating_controls.items():
        var.fix(settings.get(name, model.operating_basis[name]))


def set_scaling(model):
    """Use IPOPT gradient scaling for the coupled balances and cost objective."""
    model.ipopt_scaling = {"nlp_scaling_method": "gradient-based"}


def initialize_system(model):
    """Initialize the finishing units from the retained upstream feed and cake assay."""
    with costing_output(), equilibrium_output():
        # Start the carbonation Li2CO3 solid amount at the ePC-SAFT value for the current NaCl molality.
        carbonation.seed_equilibrium(model.fs)
        model.initialize_finishing()


def solve_system(model):
    """Solve the coupled balances and return the finished product and cost accounts."""
    options = dict(
        tol=1e-8,
        max_iter=180,
        bound_relax_factor=0,
        bound_push=1e-11,
        bound_frac=1e-11,
        mu_init=1e-8,
        hessian_approximation="exact",
    )
    if degrees_of_freedom(model) == 0:
        # The closure report converts the flash residual to kg/h at plant scale.
        options.update(tol=1e-10, constr_viol_tol=1e-10, OF_acceptable_iter=0)
    with TemporaryDirectory() as scratch, equilibrium_output():
        log = Path(scratch) / "ipopt.log"
        result = pe.SolverFactory("ipopt").solve(
            model, options=options | model.ipopt_scaling, logfile=str(log)
        )
        pe.assert_optimal_termination(result)
        row, costs, diagnostics = model.report_solution(log.read_text())
    errors = finishing.failed_checks(row, diagnostics)
    if errors:
        raise ValueError(", ".join(errors))
    return row | {
        "overall_pct": pe.value(model.fs.raw_to_crude) * row["recovery_pct"],
        "dof": degrees_of_freedom(model),
        "water_mass_basis": model.case.physical_feed["water_mass_basis"],
        "water_mol_l": model.case.physical_feed["water_mol_l"],
        "design_range_extrapolated": getattr(model, "brine_window", {}).get(
            "design_range_extrapolated", False
        ),
        "internal_organic_recycle_assumed": feeds.internal_organic_recycle_assumed(
            pe.value(model.case.decisions["O_A"])
        ),
        "ipopt_iterations": diagnostics["ipopt_iterations"],
        "finishing_accounts": costs,
    }


def add_costing(model):
    """Combine the attached upstream and finishing accounts on an annual finished-product basis."""
    fs = model.fs
    fs.finished_t_y = pe.Expression(expr=fs.decarbonation.cake.lce_kg_h * HOURS / 1000)
    fs.delivered_cost_usd_y = pe.Expression(
        expr=model.obj.expr * 1000 * fs.finished_t_y
    )


def optimize_model(model, *, finishing_return_fraction=0.0, bleed_return_fraction=None):
    """Release the ten controls and minimize cost per tonne of finished carbonate."""
    if bleed_return_fraction is None:
        bleed_return_fraction = finishing_return_fraction
    if not 0 <= bleed_return_fraction <= 1:
        raise ValueError("Bleed return fraction must lie in [0, 1]")
    loop = model.fs.component("finishing_return")
    if loop is not None:
        loop.fraction.set_value(bleed_return_fraction)
    elif bleed_return_fraction:
        raise ValueError("Build with a bleed return destination first")
    controls = model.operating_controls
    ratio, supply = (controls[key] for key in ("O_A", "S"))
    seed_ratio = None
    if not model.fs.bicarbonation.k.is_variable_type() and all(
        var.fixed for var in controls.values()
    ):
        # Raise organic flow and site supply at constant square-recipe S/O/A.
        # Potassium-free finishing can select
        # a higher-cost basin when released directly from the square recipe.
        seed_ratio = min(ratio.ub, pe.value(ratio) * supply.ub / pe.value(supply))
    for var in controls.values():
        var.unfix()
    if seed_ratio is None or seed_ratio <= pe.value(ratio):
        return solve_system(model)

    start = [(var, var.value) for var in model.component_data_objects(pe.Var)]
    ratio.fix(seed_ratio)
    cost_limit = None
    try:
        solve_system(model)
        cost_limit = pe.value(model.obj)
    except (RuntimeError, ValueError) as exc:
        for var, value in start:
            var.set_value(value, skip_validation=True)
        warnings.warn(
            f"Solvent loading warm start failed: {exc}", UserWarning, stacklevel=2
        )
    finally:
        ratio.unfix()

    if cost_limit is None:
        return solve_system(model)
    # The feasible warm solve supplies a valid upper bound on minimum cost.
    ceiling = pe.Constraint(expr=model.obj.expr <= cost_limit)
    model.add_component("_optimization_cost_ceiling", ceiling)
    try:
        return solve_system(model)
    finally:
        model.del_component(ceiling)


def screen_operating_controls(model):
    """Optimize delivered cost with one operating control released at a time.

    Starting from the solved square plant, each control is released alone (one degree of
    freedom) and every solve restarts from the same square solution. The fixed recipe and
    the square solution are restored before returning.
    """
    controls = model.operating_controls
    for var in controls.values():
        var.fix()
    variables = list(model.component_data_objects(pe.Var))
    start = [var.value for var in variables]

    def restore():
        for var, value in zip(variables, start):
            var.set_value(value, skip_validation=True)

    base_cost = solve_system(model)["total_usd_t"]
    rows = []
    try:
        for name, var in controls.items():
            restore()
            base = pe.value(var)
            var.unfix()
            try:
                row = solve_system(model)
                optimum = pe.value(var)
            finally:
                var.fix(base)
            rows.append(
                {
                    "control": name,
                    "base": base,
                    "optimum": optimum,
                    "lower": var.lb,
                    "upper": var.ub,
                    "base_usd_t": base_cost,
                    "opt_usd_t": row["total_usd_t"],
                    "savings_usd_t": base_cost - row["total_usd_t"],
                    "overall_pct": row["overall_pct"],
                    "Na_ppm": row["Na_ppm"],
                }
            )
    finally:
        restore()
    return rows


def sweep_finishing_bleed(model, bleeds):
    """Evaluate delivered cost and sodium assay across fixed finishing-bleed fractions.

    Holds the other nine operating controls at their current values, temporarily relaxes
    product grade limits and restores the optimum for the current return fraction.
    A bleed that violates another operating limit can still be infeasible.
    """
    loop = model.fs.component("finishing_return")
    return_fraction = pe.value(loop.fraction) if loop is not None else 0.0
    bleed_control = model.operating_controls["bleed_fraction"]
    original_bleed = pe.value(bleed_control)
    limit_na = model.fs.product_handling.limit_Na
    grade_limits = [
        limit_na,
        model.fs.product_handling.limit_Cl,
        model.fs.product_handling.limit_K,
    ]
    grade_limits = [constraint for constraint in grade_limits if constraint.active]
    for control in model.operating_controls.values():
        control.fix()
    for constraint in grade_limits:
        constraint.deactivate()
    rows = []
    try:
        for bleed in bleeds:
            bleed_control.fix(bleed)
            row = solve_system(model)
            rows.append(
                {
                    "Bleed (%)": 100.0 * bleed,
                    "Cost (USD/t)": row["total_usd_t"],
                    "Na (ppm solids)": row["Na_ppm"],
                    "Na (mg/kg carbonate)": pe.value(limit_na.body),
                }
            )
    finally:
        for constraint in grade_limits:
            constraint.activate()
        bleed_control.fix(original_bleed)
        optimize_model(model, bleed_return_fraction=return_fraction)
    return rows


@contextmanager
def equilibrium_output():
    """Suppress routine ePC-SAFT ASL record-registration stderr messages while keeping errors."""
    with tempfile.TemporaryFile() as messages:
        stderr = os.dup(2)
        try:
            os.dup2(messages.fileno(), 2)
            yield
        finally:
            os.dup2(stderr, 2)
            os.close(stderr)
            messages.seek(0)
            for line in messages:
                if not re.fullmatch(
                    rb"epcsaft_(?:equilibrium|property) prepared record [0-9]+\s*",
                    line,
                ):
                    os.write(2, line)


@contextmanager
def costing_output():
    """Silence verbose REECosting parameter-register printing and symbolic-bound notices."""
    logger = logging.getLogger("idaes.core.base.costing_base")

    def bounds_notice(record):
        return not record.getMessage().startswith(
            "flow_expr is an expression with a lower bound"
        )

    logger.addFilter(bounds_notice)
    currency_logger = logging.getLogger(
        "idaes.prommis.costing.ree_costing_dictionaries"
    )

    def repeated_currency(record):
        return "already appear in Pyomo unit registry" not in record.getMessage()

    currency_logger.addFilter(repeated_currency)
    try:
        with StringIO() as sink, redirect_stdout(sink):
            # QGESS also writes its table through a module-level stdout import.
            previous = QGESS.stdout
            try:
                QGESS.stdout = sink
                yield
            finally:
                QGESS.stdout = previous
    finally:
        logger.removeFilter(bounds_notice)
        currency_logger.removeFilter(repeated_currency)


def main(*, bleed_return="none", bleed_return_fraction=0.0):
    """Build, solve, cost, and optimize the produced-water lithium extraction plant."""
    model = build(bleed_return=bleed_return)
    set_operating_conditions(model)
    set_scaling(model)
    initialize_system(model)
    solve_system(model)
    add_costing(model)
    return model, optimize_model(model, bleed_return_fraction=bleed_return_fraction)


if __name__ == "__main__":
    _, result = main()
    display_results(result)
    display_costing(result)
