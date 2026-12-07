#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Lithium carbonate solid–liquid equilibrium."""

import json
from functools import cache

try:
    from epcsaft import Mixture
except ModuleNotFoundError as exc:
    if exc.name != "epcsaft":
        raise
    raise ModuleNotFoundError(
        "Install the lithium tutorial environment (lithium_setup.md)."
    ) from exc
try:
    from epcsaft import equilibrium as eq
except ModuleNotFoundError as exc:
    if exc.name != "epcsaft":
        raise
    raise ModuleNotFoundError(
        "Install the lithium tutorial environment (lithium_setup.md)."
    ) from exc
try:
    from epcsaft.idaes import PropertyExternalFunction, asl_library
except ModuleNotFoundError as exc:
    if exc.name != "epcsaft":
        raise
    raise ModuleNotFoundError(
        "Install the lithium tutorial environment (lithium_setup.md)."
    ) from exc

from prommis.produced_water.lithium_extraction.paths import REPO_ROOT
from prommis.produced_water.lithium_extraction.thermodynamics import (
    li2co3_solubility as sle,
)

RESULTS = REPO_ROOT / "analyses/prototypes/li2co3_solubility/results"
ASSUMPTIONS = json.loads(
    (REPO_ROOT / "data/reference/thermodynamics/li2co3_carbonation.json").read_text()
)
PRESSURE_PA = 1e5  # Wang and the #517 sweep
EXCESS_CARBONATE_MOL_KG = sle.EXCESS_CARBONATE_MOL_KG
FEED_LI2CO3_MOL_KG = sle.LI2CO3_FEED_MOL_KG
MAX_NACL_MOL_KG = (
    6.0  # Last 0.1 mol/kg grid point below halite saturation at 343.15 K in #517.
)
_SOLID_AMOUNT = "epcsaft_equilibrium_solid_amount"


# #517 excess-carbonate sweep retained beside each fit (343.15 K, 0.5 mol/kg Na2CO3).
SWEEPS = {
    "343_15_k_fit.json": "343_15_k_excess_carbonate.csv",
    "343_15_k_fixed_li_pair_fit.json": "343_15_k_excess_carbonate_fixed_li_pair.csv",
    "343_15_k_wang_zhou_fit.json": "343_15_k_wang_zhou_excess_carbonate.csv",
    "joint_temperature_fit.json": "343_15_k_excess_carbonate_joint_fit.csv",
    "joint_temperature_wang_zhou_fit.json": "joint_temperature_wang_zhou_excess_carbonate.csv",
}


def fit_filename(assumptions):
    return assumptions.get("carbonation_fit", ASSUMPTIONS["carbonation_fit"])


@cache
def _model(filename):
    record = json.loads((RESULTS / filename).read_text())
    values = record["parameter_values"]
    li_pair = values.get("k_Li_CO3", record.get("fixed_k_Li_CO3") or 0.0)
    params = sle.parameters(
        lithium_carbonate_pair=li_pair, sodium_carbonate_pair=values["k_Na_CO3"]
    )
    slope = values.get("b_K", record.get("fixed_b_K", sle.LI2CO3_B))
    return Mixture(params), sle.solid(sle.LI2CO3, sle.li2co3_law(values["a"], slope))


@cache
def _record(temperature_k, filename):
    # Feed amounts are per kg water. Holding excess carbonate and total Li2CO3
    # fixed lets the solid amount determine the saturated dissolved Li2CO3.
    model, solid = _model(filename)
    excess = EXCESS_CARBONATE_MOL_KG
    li2co3 = sle.LI2CO3_FEED_MOL_KG
    anchor = 3.0
    state = sle.problem(temperature_k, PRESSURE_PA, anchor, excess, [solid])
    offset = (
        1 / model.parameters.molar_masses[0],
        2 * li2co3,
        2 * excess,
        0.0,
        excess + li2co3,
    )
    direction = (0.0, 0.0, 1.0, 1.0, 0.0)
    state.feed = eq.Amounts(
        dict(
            zip(
                sle.SPECIES,
                (n + anchor * s for n, s in zip(offset, direction, strict=True)),
                strict=True,
            )
        )
    )
    continuation = eq.Continuation(
        initial_step=0.25, minimum_step=1 / 64, max_steps=64, max_retries_per_step=4
    )
    return eq.asl_record(
        model, state, continuation, offset, [[s] for s in direction], [anchor], 0, 0.0
    )


def solid_amount_function():
    return PropertyExternalFunction(library=str(asl_library()), function=_SOLID_AMOUNT)


def dissolved_li2co3(function, temperature_k, nacl_mol_kg, assumptions):
    record = _record(temperature_k, fit_filename(assumptions))
    return sle.LI2CO3_FEED_MOL_KG - function(
        temperature_k, PRESSURE_PA, nacl_mol_kg, record, "0"
    )


def saturation_problem(temperature_k, nacl_mol_kg, assumptions=None):
    """Mixture and solid–liquid equilibrium problem on a one-kg-water basis."""
    model, solid = _model(fit_filename(assumptions or {}))
    return model, sle.problem(
        temperature_k, PRESSURE_PA, nacl_mol_kg, EXCESS_CARBONATE_MOL_KG, [solid]
    )


def saturation_molality(temperature_k, nacl_mol_kg, assumptions=None):
    """Independent aqueous equilibrium solve in mol Li2CO3 per kg water."""
    model, problem = saturation_problem(temperature_k, nacl_mol_kg, assumptions)
    result = eq.solve_equilibrium(model, problem)
    if not result.success or result.solid_amounts[0] <= 0:
        raise ValueError(
            f"Li2CO3 saturation unavailable at {temperature_k} K, {nacl_mol_kg} mol/kg NaCl: {result.message}"
        )
    return sle.LI2CO3_FEED_MOL_KG - result.solid_amounts[0]
