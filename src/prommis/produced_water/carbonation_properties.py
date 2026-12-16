#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Lithium carbonate solid–liquid equilibrium as an IDAES property package.

The carbonation liquor carries water, lithium, sodium, chloride and dissolved
carbonate as conserved molar flows on the repository's dimensionless mol/h
basis. Each state splits those flows into a saturated liquid and precipitated
Li2CO3 from the 343.15 K NaCl–Li2CO3–Na2CO3 equilibrium, evaluated by ePC-SAFT
through ``epcsaft_equilibrium_solid_amount`` with exact second derivatives. The
record holds the reference feed of 1 kg water, ``FEED_LI2CO3_MOL_KG`` total
Li2CO3 and ``EXCESS_CARBONATE_MOL_KG`` excess carbonate at the state's NaCl
molality, so the solid amount fixes the saturated dissolved Li2CO3 molality.
The reactor's mixer and splitter use
``fs.liquor_properties``, which has the same ``flow_mol_comp`` port.
"""

import json
from dataclasses import replace
from functools import cache
from math import radians, sin

import pyomo.environ as pe
from pyomo.common.config import ConfigValue
from pyomo.util.calc_var_value import calculate_variable_from_constraint

from idaes.core import (
    Component,
    LiquidPhase,
    MaterialBalanceType,
    MaterialFlowBasis,
    PhysicalParameterBlock,
    SolidPhase,
    StateBlock,
    StateBlockData,
    declare_process_block_class,
)

from prommis.produced_water import _DATA_DIR, chloride_parameters

WATER = "water"
LI = "lithium-cation"
NA = "sodium-cation"
CL = "chloride-anion"
CARBONATE = "carbonate-anion"
SPECIES = (WATER, LI, NA, CL, CARBONATE)
LI2CO3 = "Li2CO3"
P0 = 101325.0
EXCESS_CARBONATE_MOL_KG = 0.5
FEED_LI2CO3_MOL_KG = 0.65
T0 = 343.15
BASIS = "molality-infinite-dilution"
LI2CO3_VOLUME = (
    8.35884 * 4.97375 * 6.19377 * sin(radians(114.789)) * 1e-30 * 6.02214076e23 / 4
)
# Wang et al., Eq. (18) and Table 4, approximate starting law around T0.
LI2CO3_B = 2055.8035 + 0.0794774 * T0
PRESSURE_PA = 1e5
# Last 0.1 mol/kg grid point below halite saturation at 343.15 K.
MAX_NACL_MOL_KG = 6.0


def _engine():
    try:
        import epcsaft
        from epcsaft import equilibrium, idaes
    except ModuleNotFoundError as exc:
        if exc.name != "epcsaft":
            raise
        raise ModuleNotFoundError(
            "Install the lithium tutorial environment (lithium_setup.md)."
        ) from exc
    return epcsaft, equilibrium, idaes


def carbonate_parameters(*, lithium_carbonate_pair=0.0, sodium_carbonate_pair=-1.0):
    """Add the carbonate species and three interactions to a fresh chloride basis."""
    document = chloride_parameters.shared_parameters()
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
        (NA, sodium_carbonate_pair, "Table 8 and native refit"),
        (
            LI,
            lithium_carbonate_pair,
            "Native refit, initialized at geometric-mean dispersion",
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
    return document


def _carbonate_solid(a, b):
    """Li2CO3 dissolution at infinite dilution on the molality scale."""
    _, eq, _ = _engine()
    law = eq.ReactionLogPolynomial(a, b, 0, 0, T0, 283.15, 363.15, BASIS)
    reference = eq.ReactionReference(
        eq.ReferenceSourceBasis.CommonMolalityInfiniteDilution, P0
    )
    return eq.Solid(
        LI2CO3,
        formula={LI: 2, CARBONATE: 1},
        reference=reference,
        molar_volume_m3_per_mol=LI2CO3_VOLUME,
        correlation=law,
        amount=eq.Free(),
    )


def problem(
    temperature,
    pressure,
    chloride,
    excess_carbonate,
    solids,
    *,
    li2co3_feed=FEED_LI2CO3_MOL_KG,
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
    _, eq, _ = _engine()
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


def fit_filename(assumptions):
    return assumptions.get("carbonation_fit", "li2co3_343_15_k.json")


@cache
def _model(filename):
    epcsaft, _, _ = _engine()
    path = _DATA_DIR / "thermodynamics" / filename
    record = json.loads(path.read_text(encoding="utf-8"))
    values = record["parameter_values"]
    li_pair = values.get("k_Li_CO3", record.get("fixed_k_Li_CO3") or 0.0)
    document = carbonate_parameters(
        lithium_carbonate_pair=li_pair, sodium_carbonate_pair=values["k_Na_CO3"]
    )
    params = epcsaft.Parameters.from_mapping(document, components=SPECIES)
    slope = values.get("b_K", record.get("fixed_b_K", LI2CO3_B))
    return epcsaft.Mixture(params), _carbonate_solid(values["a"], slope)


def _record(model, solid, temperature_k, nacl_mol_kg):
    """ASL record of the solid amount per kg water, affine in the NaCl molality."""
    # Feed amounts are per kg water. Holding excess carbonate and total Li2CO3
    # fixed lets the solid amount determine the saturated dissolved Li2CO3.
    _, eq, _ = _engine()
    excess, li2co3 = EXCESS_CARBONATE_MOL_KG, FEED_LI2CO3_MOL_KG
    offset = (
        1 / model.parameters.molar_masses[0],
        2 * li2co3,
        2 * excess,
        0.0,
        excess + li2co3,
    )
    # NaCl enters as a neutral pair, so the affine feed map closes charge.
    matrix = ((0.0,), (0.0,), (1.0,), (1.0,), (0.0,))
    equilibrium = problem(temperature_k, PRESSURE_PA, nacl_mol_kg, excess, [solid])
    amounts = {
        j: offset[i] + matrix[i][0] * nacl_mol_kg
        for i, j in enumerate(model.component_ids)
    }
    return eq.asl_record(
        model,
        replace(equilibrium, feed=eq.Amounts(amounts)),
        eq.Continuation(
            initial_step=0.25, minimum_step=1 / 64, max_steps=64, max_retries_per_step=4
        ),
        offset,
        matrix,
        [nacl_mol_kg],
        0,
        0.0,
        warm_start=False,
    )


@declare_process_block_class("EpcsaftCarbonationParameterBlock")
class EpcsaftCarbonationParameterData(PhysicalParameterBlock):
    """Carbonation liquor and Li2CO3 solid at the fitted ePC-SAFT equilibrium."""

    CONFIG = PhysicalParameterBlock.CONFIG()
    CONFIG.declare("temperature", ConfigValue(domain=float, description="K"))
    CONFIG.declare(
        "fit", ConfigValue(domain=str, description="Retained carbonation fit file")
    )
    CONFIG.declare(
        "nacl_mol_kg",
        ConfigValue(domain=float, description="NaCl molality anchoring the record"),
    )
    CONFIG.declare(
        "molar_mass_kg_mol", ConfigValue(domain=dict, description="Per component")
    )

    def build(self):
        super().build()
        self._state_block_class = EpcsaftCarbonationStateBlock  # noqa: F821
        self.Liq = LiquidPhase()
        self.Sol = SolidPhase()
        for j in self.config.molar_mass_kg_mol:
            self.add_component(j, Component())
        model, solid = _model(self.config.fit)
        self.parameter_values = model.active_parameter_values
        self.record = _record(
            model, solid, self.config.temperature, self.config.nacl_mol_kg
        )
        _, _, adapter = _engine()
        self.solid_amount_function = adapter.PropertyExternalFunction(
            library=str(adapter.asl_library()),
            function="epcsaft_equilibrium_solid_amount",
        )

    def solid_mol_kg(self, nacl_mol_kg):
        """Li2CO3 solid per kg water of the reference feed at ``nacl_mol_kg``."""
        return self.solid_amount_function(
            self.config.temperature,
            PRESSURE_PA,
            nacl_mol_kg,
            *self.parameter_values,
            self.record,
            "0",
        )

    @classmethod
    def define_metadata(cls, obj):
        obj.add_default_units({"time": pe.units.hour})


@declare_process_block_class("EpcsaftCarbonationStateBlock", block_class=StateBlock)
class EpcsaftCarbonationStateData(StateBlockData):
    """Conserved liquor flows split into saturated liquid and Li2CO3 solid."""

    def build(self):
        super().build()
        params = self.params
        flows = self.flow_mol_comp = pe.Var(params.component_list, initialize=0.0)
        self.water_kg = pe.Expression(
            expr=flows["H2O"] * params.config.molar_mass_kg_mol["H2O"]
        )
        self.nacl_mol_kg = pe.Var(
            initialize=params.config.nacl_mol_kg, bounds=(0, MAX_NACL_MOL_KG)
        )
        self.solid_amount = pe.Var(initialize=0.0, doc="Solid per kg reference water")
        self.flow_mol_li2co3 = pe.Var(initialize=0.0, bounds=(0, None))
        self.salt_balance = pe.Constraint(
            expr=self.nacl_mol_kg * self.water_kg == flows["Cl"]
        )
        self.equilibrium = pe.Constraint(
            expr=self.solid_amount == params.solid_mol_kg(self.nacl_mol_kg)
        )
        self.lithium_solubility = pe.Constraint(
            expr=flows["Li"] - 2 * self.flow_mol_li2co3
            == 2 * (FEED_LI2CO3_MOL_KG - self.solid_amount) * self.water_kg
        )
        solid = {"Li": 2 * self.flow_mol_li2co3, "C": self.flow_mol_li2co3}
        self.flow_mol_phase_comp = pe.Expression(
            params.get_phase_component_set(),
            rule=lambda b, p, j: (
                flows[j] - solid.get(j, 0) if p == "Liq" else solid.get(j, 0)
            ),
        )

    def seed_equilibrium(self):
        """Set the NaCl molality, solid amount and Li2CO3 flow from the current flows."""
        for var, row in (
            (self.nacl_mol_kg, self.salt_balance),
            (self.solid_amount, self.equilibrium),
            (self.flow_mol_li2co3, self.lithium_solubility),
        ):
            calculate_variable_from_constraint(var, row)

    def define_state_vars(self):
        return {"flow_mol_comp": self.flow_mol_comp}

    def get_material_flow_terms(self, p, j):
        return self.flow_mol_phase_comp[p, j] * pe.units.mol / pe.units.hour

    def get_material_flow_basis(self):
        return MaterialFlowBasis.molar

    def default_material_balance_type(self):
        return MaterialBalanceType.componentTotal
