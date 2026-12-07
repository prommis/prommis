#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Declared stoichiometric solids in the Option 1 aqueous model."""

import json
from math import log, radians, sin

try:
    from epcsaft import GAS_CONSTANT_J_PER_MOL_K, Parameters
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

from prommis.produced_water.lithium_extraction.thermodynamics.hbta_topo_aqueous_packet import (
    shared_parameter_path,
)

WATER = "water"
LI = "lithium-cation"
NA = "sodium-cation"
CL = "chloride-anion"
CARBONATE = "carbonate-anion"
SPECIES = (WATER, LI, NA, CL, CARBONATE)
LI2CO3 = "Li2CO3"
NACL = "NaCl"
P0 = 101325.0
EXCESS_CARBONATE_MOL_KG = 0.5
LI2CO3_FEED_MOL_KG = 0.65
T0 = 343.15
BASIS = "molality-infinite-dilution"
LI2CO3_VOLUME = (
    8.35884 * 4.97375 * 6.19377 * sin(radians(114.789)) * 1e-30 * 6.02214076e23 / 4
)
# Wang et al., Eq. (18) and Table 4, approximate starting law around T0.
LI2CO3_A = -13.457416 - 0.0794774 * log(T0)
LI2CO3_B = 2055.8035 + 0.0794774 * T0
# Clarke–Glew Table 34 at 298.15 K, constant dissolution heat capacity.
HALITE_T = 298.15
HALITE_C = -134.03 / GAS_CONSTANT_J_PER_MOL_K
HALITE_B = -(3858.4 + 134.03 * HALITE_T) / GAS_CONSTANT_J_PER_MOL_K
HALITE_A = 9038.7 / (GAS_CONSTANT_J_PER_MOL_K * HALITE_T) - HALITE_B / HALITE_T


def halite_parameters():
    return Parameters.from_json(shared_parameter_path(), components=[WATER, NA, CL])


def parameters(*, lithium_carbonate_pair=0.0, sodium_carbonate_pair=-1.0):
    document = json.loads(shared_parameter_path().read_text())
    document["sources"].append(
        {"source_id": "pabsch-figiel-2022", "doi": "10.1021/acs.jced.2c00203"}
    )
    provenance = {
        "source_id": "pabsch-figiel-2022",
        "locator": "Table 2 and Born equation",
    }

    def value(number, unit, source=None):
        return {
            "value": {"magnitude": number, "unit": unit},
            "provenance": provenance if source is None else source,
        }

    def coefficient(identity, family, number, unit, source=None):
        return {"identity": identity, "family": family, **value(number, unit, source)}

    document["components"].append(
        {
            "component_id": CARBONATE,
            "name": "carbonate anion",
            "formula": "CO3-2",
            "fixed": {"charge_number": value(-2, "elementary-charge")},
            "coefficients": [
                coefficient(f"component/{CARBONATE}/{name}", name, number, unit, source)
                for name, number, unit, source in (
                    ("segment_count", 1.0, "dimensionless", provenance),
                    ("segment_diameter", 2.4422, "angstrom", provenance),
                    ("dispersion_energy_over_k", 249.26, "kelvin", provenance),
                    ("born_diameter", 2.4422, "angstrom", provenance),
                    (
                        "packing_diameter",
                        0.88 * 2.4422,
                        "angstrom",
                        {
                            "source_id": "figiel-yu-held-2025",
                            "locator": "Eq. (4) and Pabsch 2022 Table 2 sigma",
                        },
                    ),
                    (
                        "debye_huckel_diameter",
                        0.88 * 2.4422,
                        "angstrom",
                        {
                            "source_id": "figiel-yu-held-2025",
                            "locator": "Eq. (4) and Pabsch 2022 Table 2 sigma",
                        },
                    ),
                    (
                        "solvation_factor",
                        1.0,
                        "dimensionless",
                        {
                            "source_id": "figiel-yu-held-2025",
                            "locator": "Model Parameters paragraph, factor 1 for ions",
                        },
                    ),
                )
            ],
        }
    )
    for partner, interaction, locator in (
        (WATER, -0.25, "Table 2"),
        (NA, sodium_carbonate_pair, "Table 8 and #517 fit"),
        (
            LI,
            lithium_carbonate_pair,
            "#517 fit, initialized at geometric-mean dispersion",
        ),
    ):
        a, b = sorted((CARBONATE, partner))
        document["pairs"].append(
            {
                "component_id_a": a,
                "component_id_b": b,
                "coefficients": [
                    coefficient(
                        f"pair/{a}/{b}/k_ij",
                        "k_ij",
                        interaction,
                        "dimensionless",
                        {"source_id": "pabsch-figiel-2022", "locator": locator},
                    )
                ],
            }
        )
    return Parameters.from_mapping(document, components=SPECIES)


def li2co3_law(a=LI2CO3_A, b=LI2CO3_B, *, maximum_temperature=363.15):
    return eq.ReactionLogPolynomial(a, b, 0, 0, T0, 283.15, maximum_temperature, BASIS)


def halite_law(a=HALITE_A, b=HALITE_B):
    return eq.ReactionLogPolynomial(a, b, HALITE_C, 0, HALITE_T, 283.15, 363.15, BASIS)


def solid(name, law, amount=eq.Free()):
    formula, volume = {
        LI2CO3: ({LI: 2, CARBONATE: 1}, LI2CO3_VOLUME),
        NACL: ({NA: 1, CL: 1}, 27.1e-6),
    }[name]
    reference = eq.ReactionReference(
        eq.ReferenceSourceBasis.CommonMolalityInfiniteDilution, P0
    )
    return eq.Solid(
        name,
        formula=formula,
        reference=reference,
        molar_volume_m3_per_mol=volume,
        correlation=law,
        amount=amount,
    )


def problem(
    temperature,
    pressure,
    chloride,
    excess_carbonate,
    solids,
    *,
    li2co3_feed=LI2CO3_FEED_MOL_KG,
):
    ratios = {LI: 2, NA: 1, CL: 1, CARBONATE: 1}
    return aqueous_problem(
        temperature,
        pressure,
        {
            LI: 2 * li2co3_feed,
            NA: chloride + 2 * excess_carbonate,
            CL: chloride,
            CARBONATE: excess_carbonate + li2co3_feed,
        },
        ratios,
        solids,
    )


def aqueous_problem(temperature, pressure, molalities, reference_ratios, solids):
    support = [WATER, *(name for name, molality in molalities.items() if molality > 0)]
    return eq.Problem(
        T=temperature,
        P=pressure,
        phases=[eq.Phase("L", kind="liquid", support=support)],
        solids=solids,
        feed=eq.Molalities(molalities, solvent=(WATER,), solvent_mass_kg=1.0),
        neutral_reference=eq.NeutralReference(
            solvent=WATER,
            solute_molality_ratios=reference_ratios,
            standard_molality_mol_per_kg=1.0,
        ),
    )
