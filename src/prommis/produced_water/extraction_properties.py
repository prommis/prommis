#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Molar flow states and extent reactions for the produced-water plant."""

from dataclasses import replace

from pyomo.common.config import ConfigValue
from pyomo.environ import (
    Constraint,
    Expression,
    NonNegativeReals,
    Set,
    Var,
    units,
    value,
)

from idaes.core import (
    Component,
    MaterialBalanceType,
    MaterialFlowBasis,
    Phase,
    PhysicalParameterBlock,
    ProcessBlockData,
    StateBlock,
    StateBlockData,
    declare_process_block_class,
)
from idaes.core.base.property_meta import HasPropertyClassMetadata
from idaes.core.util.misc import add_object_reference

UNITS = {
    "time": units.hour,
    "length": units.m,
    "mass": units.kg,
    "amount": units.mol,
    "temperature": units.K,
}


@declare_process_block_class("MolarFlowParameters")
class MolarFlowParametersData(PhysicalParameterBlock):
    """One phase whose state is the molar flow of each declared species."""

    CONFIG = PhysicalParameterBlock.CONFIG()
    CONFIG.declare("phase", ConfigValue(domain=str))
    CONFIG.declare("species", ConfigValue(domain=tuple))
    CONFIG.declare("molar_mass_kg_mol", ConfigValue(domain=dict, default=None))
    CONFIG.declare("declared_volume", ConfigValue(domain=bool, default=False))

    def build(self):
        super().build()
        self.add_component(self.config.phase, Phase())
        for s in self.config.species:
            self.add_component(s, Component())
        self._state_block_class = MolarFlowState  # noqa: F821 (declared by IDAES)

    @classmethod
    def define_metadata(cls, obj):
        obj.add_properties(
            {
                "flow_mol_comp": {"method": None},
                "flow_vol": {"method": "_flow_vol"},
                "conc_mass_comp": {"method": "_conc_mass_comp"},
            }
        )
        obj.add_default_units(UNITS)


@declare_process_block_class("MolarFlowState", block_class=StateBlock)
class MolarFlowStateData(StateBlockData):
    """Store component flows in mol/h on a nominal 1 L/h feed basis."""

    def build(self):
        super().build()
        self.flow_mol_comp = Var(self.params.component_list, initialize=0.0)

    def _flow_vol(self):
        if self.params.config.declared_volume:
            # The caller fixes the solution volume in L/h.
            self.flow_vol = Var(domain=NonNegativeReals, initialize=1.0)
            return
        # The liquor accounting declares 1 kg water per litre.
        self.flow_vol = Expression(
            expr=self.flow_mol_comp["H2O"] * self.params.config.molar_mass_kg_mol["H2O"]
        )

    def _conc_mass_comp(self):
        mass = self.params.config.molar_mass_kg_mol
        self.conc_mass_comp = Expression(
            self.params.component_list,
            rule=lambda b, j: b.flow_mol_comp[j] * mass[j] / b.flow_vol,
        )

    def get_material_flow_terms(self, p, j):
        return self.flow_mol_comp[j] * units.mol / units.hour

    def get_material_flow_basis(self):
        return MaterialFlowBasis.molar

    def default_material_balance_type(self):
        return MaterialBalanceType.componentTotal

    def define_state_vars(self):
        return {"flow_mol_comp": self.flow_mol_comp}


@declare_process_block_class("ExtentReactions")
class ExtentReactionsData(ProcessBlockData, HasPropertyClassMetadata):
    """Represent transfers by extents indexed by reaction, phase and species.

    The empty element list leaves PrOMMiS SolventExtraction without distribution-coefficient equations.
    """

    CONFIG = ProcessBlockData.CONFIG()
    CONFIG.declare("stoichiometry", ConfigValue(domain=dict))

    def build(self):
        super().build()
        self.reaction_stoichiometry = dict(self.config.stoichiometry)
        self.reaction_idx = Set(
            initialize=list(dict.fromkeys(r for r, _, _ in self.reaction_stoichiometry))
        )
        self.element_list = Set(initialize=[])

    @classmethod
    def define_metadata(cls, obj):
        obj.add_default_units(UNITS)

    def build_reaction_block(self, *args, **kwargs):
        return ExtentReactionBlock(
            *args, parameters=self, **kwargs
        )  # noqa: F821 (declared by IDAES)


@declare_process_block_class("ExtentReactionBlock")
class ExtentReactionBlockData(ProcessBlockData):
    CONFIG = ProcessBlockData.CONFIG()
    CONFIG.declare("parameters", ConfigValue())

    def build(self):
        super().build()
        add_object_reference(self, "params", self.config.parameters)


@declare_process_block_class("EpcsaftExtractionReactions")
class EpcsaftExtractionReactionsData(ExtentReactionsData):
    """Close each stage with the ePC-SAFT two-liquid equilibrium."""

    def build_reaction_block(self, *args, **kwargs):
        return EpcsaftExtractionReactionBlock(
            *args, parameters=self, **kwargs
        )  # noqa: F821 (declared by IDAES)


@declare_process_block_class("EpcsaftExtractionReactionBlock")
class EpcsaftExtractionReactionBlockData(ExtentReactionBlockData):
    def build_equilibrium(self, chemistry, controls, outlets, phases, first_order):
        """Match independent outlets to phase amounts at the entering flows."""
        try:
            from epcsaft import equilibrium
            from epcsaft.idaes import PropertyExternalFunction, asl_library
        except ModuleNotFoundError as exc:
            if exc.name != "epcsaft":
                raise
            raise ModuleNotFoundError(
                "Install the lithium tutorial environment (lithium_setup.md)."
            ) from exc
        engine, ids = chemistry.mixture, chemistry.mixture.component_ids
        anchor = [value(c) for c in controls]
        amounts = {}
        # Match the ePC-SAFT sequential affine feed-map accumulation at the anchor.
        for j, offset, row in zip(
            ids, chemistry.feed_offset, chemistry.feed_matrix, strict=True
        ):
            total = float(offset)
            for a, n in zip(row, anchor, strict=True):
                total += a * n
            amounts[j] = total
        record = equilibrium.asl_record(
            engine,
            replace(chemistry.problem, feed=equilibrium.Amounts(amounts)),
            chemistry.continuation,
            chemistry.feed_offset,
            chemistry.feed_matrix,
            anchor,
            ids.index(chemistry.identity_component),
            chemistry.minimum_gap,
            warm_start=False,
        )
        self.derivatives = "first_order" if first_order else "exact"
        self.phase_component_amount = PropertyExternalFunction(
            library=str(asl_library()),
            function="epcsaft_equilibrium_phase_component_amount"
            + ("_first_order" if first_order else ""),
        )
        args = (
            chemistry.problem.T,
            chemistry.problem.P,
            *controls,
            *engine.active_parameter_values,
            record,
        )
        self.equilibrium_amount = Expression(
            list(outlets),
            rule=lambda b, s: b.phase_component_amount(
                *args, str(phases[s]), str(ids.index(s))
            ),
        )
        self.equilibrium_constraint = Constraint(
            list(outlets),
            rule=lambda b, s: outlets[s] == b.equilibrium_amount[s],
        )
        self._outlets = outlets

    def seed_equilibrium(self):
        """Seed the outlets from equilibrium at the current entering flows."""
        for s, outlet in self._outlets.items():
            outlet.set_value(value(self.equilibrium_amount[s]))
