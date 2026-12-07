#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Four-stage Mars Hill D2EHDTPA/BuPhen plant delivering battery-grade Li2CO3."""

from pathlib import Path
from tempfile import TemporaryDirectory

import pyomo.environ as pe

from idaes.core.util.model_statistics import degrees_of_freedom

from prommis.produced_water.lithium_extraction.finishing.finishing import (
    HOURS,
    failed_checks,
)


def build(
    *,
    finishing_return_route="none",
    capacity_m3_h=1000,
    square_start=False,
    bleed_return=None,
):
    """Connect the plant. A return line, when requested, starts at zero flow."""
    from prommis.produced_water.lithium_extraction.finishing.unified_flowsheet import (
        build_unified,
    )

    # The public conda installation includes the executable IPOPT interface.
    # Keep the fixed upstream recipe near its initialized bound values.
    solver = pe.SolverFactory(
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
    model, controls = build_unified(
        square=square_start,
        square_solver=solver,
        bleed_return=bleed_return or finishing_return_route,
        objective_inputs={"capacity_m3_h": capacity_m3_h},
    )
    model.operating_controls = controls
    model.operating_basis = {name: pe.value(var) for name, var in controls.items()}
    return model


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
    with TemporaryDirectory() as scratch:
        log = Path(scratch) / "ipopt.log"
        result = pe.SolverFactory("ipopt").solve(
            model, options=options | model.ipopt_scaling, logfile=str(log)
        )
        pe.assert_optimal_termination(result)
        row, costs, diagnostics = model.report_solution(log.read_text())
    errors = failed_checks(row, diagnostics)
    if errors:
        raise ValueError(", ".join(errors))
    return row | {
        "overall_pct": pe.value(model.fs.raw_to_crude) * row["recovery_pct"],
        "dof": degrees_of_freedom(model),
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
    for var in model.operating_controls.values():
        var.unfix()
    return solve_system(model)


def main(*, bleed_return="none", bleed_return_fraction=0.0):
    model = build(bleed_return=bleed_return)
    set_operating_conditions(model)
    set_scaling(model)
    initialize_system(model)
    solve_system(model)
    add_costing(model)
    return model, optimize_model(model, bleed_return_fraction=bleed_return_fraction)


if __name__ == "__main__":
    _, result = main()
    print(f"Delivered battery-grade carbonate: {result['total_usd_t']:,.2f} USD/t")
