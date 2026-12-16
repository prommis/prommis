#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Conserved-flow IDAES states for the Li–Na–K–Cl carbonate finishing liquor.

H/2, Li, C, Na, K and Cl are independent molar inventories. Oxygen follows
from charge neutrality for the specified aqueous, vapor and solid species.
A one-second reference interval maps the rates to the equilibrium solver's
extensive mole basis. Total physical moles must be computed from true species.

States built with ``has_phase_equilibrium=True`` (the Flash default) resolve the
liquid, vapor and solid amounts from the ePC-SAFT equilibrium. States built
without it, as in a heat exchanger, carry a single liquid phase of fixed
composition.

Only the liquid has an enthalpy, a sensible heat on the finishing train's
water-like basis of 4.18 MJ/(m3 K) relative to 25 C. ``vol_mol_liq`` sets the
liquid volume per mole of conserved inventory and so the heat capacity of the
stream. The flowsheet ties this volume to the ePC-SAFT liquid volume at the
flash outlet. Vapor and solid enthalpies are unsupported.
"""

from dataclasses import replace
from math import ulp

import pyomo.environ as pe
from pyomo.common.config import ConfigValue

from idaes.core import (
    Component,
    EnergyBalanceType,
    LiquidPhase,
    MaterialBalanceType,
    MaterialFlowBasis,
    PhysicalParameterBlock,
    SolidPhase,
    StateBlock,
    StateBlockData,
    VaporPhase,
    declare_process_block_class,
)
from idaes.core.util.exceptions import PropertyNotSupportedError
from idaes.core.util.initialization import fix_state_vars, revert_state_vars

from prommis.produced_water.costing import WATER_HEAT_CAPACITY_MJ_M3_K

u = pe.units
RATE = u.mol / u.s


def bicarbonate_model():
    """Load the optional lithium bicarbonate model when constructing a train."""
    try:
        from epcsaft.examples.li_bicarbonate import model
    except ModuleNotFoundError as exc:
        if exc.name != "epcsaft":
            raise
        raise ModuleNotFoundError(
            "Install the lithium tutorial environment (lithium_setup.md)."
        ) from exc
    return model


def _projection():
    """True-species coefficients of the independent material balances."""
    chem = bicarbonate_model()
    return {
        "water_equivalent": {chem.W: 1, chem.B: 0.5, chem.H: 1.5, chem.OH: 0.5},
        "lithium": {chem.LI: 1, "Li2CO3": 2},
        "carbon": {chem.C: 1, chem.GAS: 1, chem.B: 1, "Li2CO3": 1},
        "sodium": {chem.NA: 1},
        "potassium": {chem.K: 1},
        "chloride": {chem.CL: 1},
    }


def inventories(amounts):
    """Project true species amounts onto the independent material balances."""
    return {
        k: sum(a * amounts[j] for j, a in row.items() if j in amounts)
        for k, row in _projection().items()
        if any(j in amounts for j in row)
    }


def neutral_species(q):
    """Electroneutral true-species amounts from the conserved inventory mapping."""
    chem = bicarbonate_model()

    water, li, carbon, na = (
        q[name] for name in ("water_equivalent", "lithium", "carbon", "sodium")
    )
    k, cl = q.get("potassium", 0), q.get("chloride", 0)
    carbonate = (li + na + k - cl) / 2
    return {
        chem.W: water,
        chem.LI: li,
        chem.C: carbonate,
        chem.GAS: carbon - carbonate,
        chem.NA: na,
        chem.K: k,
        chem.CL: cl,
    }


@declare_process_block_class("EpcsaftElectrolyteParameterBlock")
class EpcsaftElectrolyteParameterData(PhysicalParameterBlock):
    """Thermodynamic parameters and the electroneutral feed-coordinate map."""

    CONFIG = PhysicalParameterBlock.CONFIG()
    CONFIG.declare("engine", ConfigValue(description="Lithium bicarbonate EOS mixture"))
    CONFIG.declare(
        "problem", ConfigValue(description="Liquid/vapor/solid equilibrium problem")
    )

    def build(self):
        super().build()
        # pylint: disable-next=import-error
        from epcsaft import equilibrium

        # pylint: disable-next=import-error
        from epcsaft.eos import property_asl_record

        chem = bicarbonate_model()

        engine, problem = self.config.engine, self.config.problem
        self._state_block_class = EpcsaftElectrolyteStateBlock
        self.Liq = LiquidPhase()
        self.Vap = VaporPhase()
        self.Sol = SolidPhase()
        compiled = equilibrium.compile_problem(engine, problem)
        self.feed_start = dict(
            zip(
                engine.component_ids,
                (x * compiled.feed_total for x in compiled.feed_composition),
                strict=True,
            )
        )
        self.anchor = inventories(self.feed_start)
        for k in self.anchor:
            self.add_component(k, Component())
        columns = [
            neutral_species({i: float(i == j) for i in self.anchor})
            for j in self.anchor
        ]
        matrix = [
            [column.get(j, 0) for column in columns] for j in engine.component_ids
        ]
        # Use the same arithmetic as the serialized affine feed map at its anchor.
        amounts = {
            j: sum(c * q for c, q in zip(row, self.anchor.values(), strict=True))
            for j, row in zip(engine.component_ids, matrix, strict=True)
        }
        self.record = equilibrium.asl_record(
            engine,
            replace(problem, feed=equilibrium.Amounts(amounts)),
            equilibrium.Continuation(),
            [0.0] * len(matrix),
            matrix,
            list(self.anchor.values()),
            engine.component_ids.index(chem.W),
            ulp(1.0),
        )
        self.density_record = property_asl_record(engine)
        self.cp_vol_liq = pe.Param(
            initialize=WATER_HEAT_CAPACITY_MJ_M3_K,
            units=u.MJ / u.m**3 / u.K,
            doc="Volumetric heat capacity of the liquor",
        )
        self.temperature_ref = pe.Param(
            initialize=298.15, units=u.K, doc="Enthalpy reference temperature"
        )
        self.vol_mol_liq = pe.Var(
            initialize=18,
            units=u.cm**3 / u.mol,
            doc="Liquid volume per mole of conserved inventory",
        )
        self.vol_mol_liq.fix()

    @classmethod
    def define_metadata(cls, meta):
        # A tonne mass basis puts energy in kJ and plant heat duties in kW.
        meta.add_default_units(
            {
                "time": u.s,
                "amount": u.mol,
                "temperature": u.K,
                "mass": u.Mg,
                "length": u.m,
            }
        )


class _StateBlock(StateBlock):
    def initialize(self, state_args=None, hold_state=False, **kwargs):
        flags = fix_state_vars(self, state_args)
        for state in self.values():
            state.seed_equilibrium()
        if hold_state:
            return flags
        self.release_state(flags)
        return None

    def release_state(self, flags, **kwargs):
        revert_state_vars(self, flags)


@declare_process_block_class("EpcsaftElectrolyteStateBlock", block_class=_StateBlock)
class EpcsaftElectrolyteStateData(StateBlockData):
    """Conserved molar flows, equilibrium phase amounts and liquid properties."""

    def build(self):
        super().build()
        chem = bicarbonate_model()

        # pylint: disable-next=import-error
        from epcsaft.idaes import PropertyExternalFunction, asl_library

        projection = _projection()
        params = self.params
        engine, problem = params.config.engine, params.config.problem
        ids = engine.component_ids
        self.flow_mol_comp = pe.Var(
            self.component_list, units=RATE, initialize=params.anchor, bounds=(0, None)
        )
        self.temperature = pe.Var(
            units=u.K, initialize=problem.T, bounds=(283.15, 368.15)
        )
        self.pressure = pe.Var(
            units=u.bar, initialize=problem.P / 1e5, bounds=(0.1, 10)
        )
        cp_mol = u.convert(
            params.cp_vol_liq * params.vol_mol_liq, to_units=u.kJ / u.mol / u.K
        )
        self.enth_mol_phase = pe.Expression(
            ["Liq"], rule=lambda b, p: cp_mol * (b.temperature - params.temperature_ref)
        )
        if not self.config.has_phase_equilibrium:
            # Single liquid phase at the inlet composition.
            self.flow_mol_phase_comp = pe.Expression(
                params.get_phase_component_set(),
                rule=lambda b, p, k: b.flow_mol_comp[k] if p == "Liq" else 0 * RATE,
            )
            return
        library = str(asl_library())
        self.fluid_amount = PropertyExternalFunction(
            library=library, function="epcsaft_equilibrium_phase_component_amount"
        )
        self.solid_amount = PropertyExternalFunction(
            library=library, function="epcsaft_equilibrium_solid_amount"
        )
        state = (self.temperature / u.K, u.convert(self.pressure, to_units=u.Pa) / u.Pa)
        args = (
            *state,
            *(self.flow_mol_comp[k] / RATE for k in self.component_list),
            *engine.active_parameter_values,
            params.record,
        )
        pairs = [("Liq", j) for j in ids] + [
            ("Vap", chem.W),
            ("Vap", chem.GAS),
            ("Sol", "Li2CO3"),
        ]

        def amount(b, phase, species):
            if phase == "Sol":
                return b.solid_amount(*args, "0") * RATE
            return (
                b.fluid_amount(
                    *args, "0" if phase == "Liq" else "1", str(ids.index(species))
                )
                * RATE
            )

        self.equilibrium_amount = pe.Expression(pairs, rule=amount)
        self.flow_mol_phase_comp_true = pe.Var(pairs, initialize=0, units=RATE)
        # Spectator ions stay nonnegative in trial steps, as the EOS requires.
        for j in (chem.NA, chem.K, chem.CL):
            if j in ids:
                self.flow_mol_phase_comp_true["Liq", j].setlb(0)
        self.speciation = pe.Constraint(
            pairs,
            rule=lambda b, p, j: b.flow_mol_phase_comp_true[p, j]
            == b.equilibrium_amount[p, j],
        )

        def projected(b, p, k):
            return sum(
                (
                    a * b.flow_mol_phase_comp_true[p, j]
                    for j, a in projection[k].items()
                    if (p, j) in b.flow_mol_phase_comp_true
                ),
                0 * RATE,
            )

        self.flow_mol_phase_comp = pe.Expression(
            params.get_phase_component_set(), rule=projected
        )
        # Reconstruct the dependent Li+ weight so density stays on the neutral
        # composition manifold during trial steps of the outer NLP.
        weights = {j: self.flow_mol_phase_comp_true["Liq", j] / RATE for j in ids}
        weights[chem.LI] = -sum(
            z * weights[j]
            for j, z in zip(ids, engine.parameters.charge_numbers, strict=True)
            if j != chem.LI and z
        )
        self.density_function = PropertyExternalFunction(
            library=library, function="epcsaft_pressure_property"
        )
        self.dens_mol_liq = pe.Expression(
            expr=self.density_function(
                *state,
                *weights.values(),
                *engine.active_parameter_values,
                params.density_record,
                "0",
                "0",
            )
            * u.mol
            / u.m**3
        )

    def seed_equilibrium(self):
        """Set true-species flows to their equilibrium values at this state."""
        if not self.config.has_phase_equilibrium:
            return
        for key, var in self.flow_mol_phase_comp_true.items():
            var.set_value(pe.value(self.equilibrium_amount[key]))

    def define_state_vars(self):
        return {
            k: getattr(self, k) for k in ("flow_mol_comp", "temperature", "pressure")
        }

    def get_material_flow_terms(self, phase, component):
        return self.flow_mol_phase_comp[phase, component]

    def get_material_flow_basis(self):
        return MaterialFlowBasis.molar

    def get_enthalpy_flow_terms(self, phase):
        if phase == "Liq":
            flow = sum(self.flow_mol_phase_comp["Liq", k] for k in self.component_list)
            return flow * self.enth_mol_phase["Liq"]
        if not self.config.has_phase_equilibrium:
            return 0 * u.kW
        raise PropertyNotSupportedError(
            f"{self.name} has no {phase} enthalpy; it needs ideal-state "
            "thermochemistry for the ePC-SAFT species."
        )

    def default_material_balance_type(self):
        return MaterialBalanceType.componentTotal

    def default_energy_balance_type(self):
        return EnergyBalanceType.enthalpyTotal
