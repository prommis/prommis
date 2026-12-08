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
The package serves the carbonation reactor; its mixer and splitter stay on
``fs.liquor_properties``, which has the same ``flow_mol_comp`` port.
"""

import json
from dataclasses import replace
from functools import cache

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

try:
    from epcsaft import Mixture
    from epcsaft import equilibrium as eq
    from epcsaft.idaes import PropertyExternalFunction, asl_library
except ModuleNotFoundError as exc:
    if exc.name != "epcsaft":
        raise
    raise ModuleNotFoundError(
        "Install the lithium tutorial environment (lithium_setup.md)."
    ) from exc

from prommis.produced_water.extraction.stage import UNITS
from prommis.produced_water.paths import REPO_ROOT
from prommis.produced_water.thermodynamics import li2co3_solubility as sle

RESULTS = REPO_ROOT / "thermodynamics"
ASSUMPTIONS = json.loads(
    (REPO_ROOT / "reference/thermodynamics/li2co3_carbonation.json").read_text()
)
PRESSURE_PA = 1e5  # Wang and the sweep
EXCESS_CARBONATE_MOL_KG = sle.EXCESS_CARBONATE_MOL_KG
FEED_LI2CO3_MOL_KG = sle.LI2CO3_FEED_MOL_KG
MAX_NACL_MOL_KG = (
    6.0  # Last 0.1 mol/kg grid point below halite saturation at 343.15 K in.
)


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


def _record(model, solid, temperature_k, nacl_mol_kg):
    """ASL record of the solid amount per kg water, affine in the NaCl molality."""
    # Feed amounts are per kg water. Holding excess carbonate and total Li2CO3
    # fixed lets the solid amount determine the saturated dissolved Li2CO3.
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
    problem = sle.problem(temperature_k, PRESSURE_PA, nacl_mol_kg, excess, [solid])
    amounts = {
        j: offset[i] + matrix[i][0] * nacl_mol_kg
        for i, j in enumerate(model.component_ids)
    }
    return eq.asl_record(
        model,
        replace(problem, feed=eq.Amounts(amounts)),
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
        self.solid_amount_function = PropertyExternalFunction(
            library=str(asl_library()), function="epcsaft_equilibrium_solid_amount"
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
        obj.add_default_units(UNITS)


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
