#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Countercurrent PrOMMiS SolventExtraction stages on the chemistry's declared species and balances.

Flows are mol/h at 1 L/h of the chemistry's nominal aqueous feed: raw brine in extraction-only scope and
washed feed in full-process scope, so each flow equals today's mol per nominal litre. The Engine record
is affine in those amounts, so the basis is never rescaled inside the stages.
"""

import json
import math
import os
import re
import shutil
import time
from dataclasses import KW_ONLY, dataclass, replace
from pathlib import Path

from pyomo.common.collections import ComponentMap
from pyomo.common.config import ConfigValue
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
    Set,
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
from idaes.core import (
    Component,
    FlowDirection,
    FlowsheetBlock,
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
from idaes.core.scaling import CustomScalerBase
from idaes.core.scaling.util import get_scaling_factor_suffix
from idaes.core.util.misc import add_object_reference

import numpy as np

from prommis.produced_water.process import design as references
from prommis.produced_water.process import feeds as records
from prommis.solvent_extraction.solvent_extraction import SolventExtraction

EXTRACTION_WALL_SECONDS = 1200


@dataclass
class Chemistry:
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
    # Opt-in: solution volume is a per-state flow the caller supplies, independent of the H2O amount.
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
    """Component molar flows in mol/h at the 1 L/h basis, carried as the repository's dimensionless amounts."""

    def build(self):
        super().build()
        self.flow_mol_comp = Var(self.params.component_list, initialize=0.0)

    def _flow_vol(self):
        if self.params.config.declared_volume:
            self.flow_vol = Var(
                domain=NonNegativeReals, initialize=1.0
            )  # L/h of solution, fixed by the caller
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
        return (
            self.flow_mol_comp[j] * units.mol / units.hour
        )  # IDAES balances carry the units

    def get_material_flow_basis(self):
        return MaterialFlowBasis.molar

    def default_material_balance_type(self):
        return MaterialBalanceType.componentTotal

    def define_state_vars(self):
        return {"flow_mol_comp": self.flow_mol_comp}


@declare_process_block_class("ExtentReactions")
class ExtentReactionsData(ProcessBlockData, HasPropertyClassMetadata):
    """Heterogeneous reactions whose extents are algebraic transfer coordinates, keyed (reaction, phase, species).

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
    """Extent reactions whose stage blocks close each stage with the native ePC-SAFT two-liquid equilibrium."""

    def build_reaction_block(self, *args, **kwargs):
        return EpcsaftExtractionReactionBlock(
            *args, parameters=self, **kwargs
        )  # noqa: F821 (declared by IDAES)


@declare_process_block_class("EpcsaftExtractionReactionBlock")
class EpcsaftExtractionReactionBlockData(ExtentReactionBlockData):
    def build_equilibrium(self, chemistry, controls, outlets, phases, first_order):
        """Equate each independent outlet ``outlets[s]`` to its Engine amount in phase ``phases[s]``.

        ``controls`` are the stage's entering flows; the Engine record anchors at their current values.
        """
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
        # Match the Engine's sequential affine feed-map accumulation at the anchor.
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
        """Set each bound outlet to the Engine amount at the current entering flows."""
        for s, outlet in self._outlets.items():
            outlet.set_value(value(self.equilibrium_amount[s]))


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
    """Aqueous flows forward from stage 1, organic backward from stage N; Engine outlets close each stage."""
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
    # Balance rows determine the pivot species; Engine equalities close the remaining degrees of freedom.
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
    model.case = records.Case()
    if model.component("fs") is None:
        model.fs = FlowsheetBlock(dynamic=False)
    fs = model.fs
    names = ("aqueous", "organic")
    fs.aqueous_properties = MolarFlowParameters(
        phase="aqueous", species=chemistry.supports[0]
    )  # noqa: F821 (declared by IDAES)
    fs.organic_properties = MolarFlowParameters(
        phase="organic", species=chemistry.supports[1]
    )  # noqa: F821 (declared by IDAES)
    stoichiometry = {
        (species[j], names[phases[s]], s): float(extents[i, r])
        for r, j in enumerate(independent)
        for i, s in enumerate(species)
        if extents[i, r]
    }
    fs.extents = EpcsaftExtractionReactions(
        stoichiometry=stoichiometry
    )  # noqa: F821 (declared by IDAES)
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
    # Litres of nominal aqueous stage feed per raw litre: 1 for raw brine, v for washed feed (item 5).
    fs.washed_feed_l_per_raw_l = Param(initialize=1.0, mutable=True)
    flows = {
        (k, s): getattr(unit, names[phases[s]])[0, k].flow_mol_comp[s]
        for k in fs.stages
        for s in species
    }
    feeds = {
        s: getattr(unit, names[phases[s]] + "_inlet_state")[0].flow_mol_comp[s]
        for s in species
    }
    for flow in (*flows.values(), *feeds.values()):
        flow.setlb(0.0)
    for s, flow in feeds.items():
        flow.fix(inlet[s])
    fs.boundary = Reference(feeds)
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
            feeds["water"] / raffinate_water_basis
            if raffinate_water_basis is not None
            else 1.0
        )
        fs.raffinate_entrained_fraction = Expression(
            expr=scale * raffinate_diluent_loss / feeds["diluent"]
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
        return flows[other, s] if other in fs.stages else feeds[s]

    model.case.incoming = incoming
    # Engine arguments are the entering flows themselves: a metal-free boundary feed is a fixed constant,
    # never a zero-bounded copy held by an equality, so the square model stays regular (version 1.0 fix).
    # Each stage record anchors at the declared feed inventory; initialize() then sets the stage profiles.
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
    """Set retained stage amounts and their extents; no surrogate, cascade sweep or equilibrium solve."""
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


def _scaled_kkt(logfile):
    """Read IPOPT's convergence errors in the explicitly scaled coordinates."""
    text = Path(logfile).read_text() if Path(logfile).is_file() else ""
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


def _kkt(model, nlp=None, *, record=None):
    """Record KKT residuals in the original model's coordinates."""
    if nlp is None:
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
    if record is not None:
        carbon = model.find_component("fs.neutral_projection.mapping[C]")
        if carbon is not None:
            record["neutral_projection_C_residual_mol_per_raw_l"] = value(
                carbon.body - carbon.lower
            )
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
    """One IPOPT run with its option file and log in ``directory``; the result, or the error IPOPT's exit raised."""
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / "ipopt.opt"
    path.write_text("".join(f"{key} {item}\n" for key, item in options.items()))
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
    except (
        ValueError
    ) as error:  # Pyomo refuses to load the point of an IPOPT error status
        if "bad status" not in str(error):
            raise
        return error


def _attempt(name, result, directory):
    """IPOPT's exit message and iteration count of one attempt, read from its log."""
    log = Path(directory) / "ipopt.log"
    text = log.read_text(errors="replace") if log.exists() else ""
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


def solved_values(model):
    """Every variable value; equal to the stored tuple only while the model still holds its accepted solve."""
    return tuple(v.value for v in model.component_data_objects(Var))


def _optimal(result):
    return (
        not isinstance(result, Exception)
        and check_optimal_termination(result)
        and "Optimal Solution Found" in str(result.solver.message)
    )


class SolventExtractionScaler(CustomScalerBase):
    """Use the initialized flowsheet to set order-of-magnitude IPOPT scales."""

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
                # Scale by the dissolved or outlet amount without evaluating the Engine at nominal inputs.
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
        # A raw dual residual is the scaled residual times the variable-to-objective scale ratio.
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
        "constr_viol_tol": references.RELATIVE_CLOSURE_TOLERANCE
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
            model.case.solution["kkt"] = _kkt(model, record=model.case.solution)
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
    model.case.solved_values = solved_values(model)
    return model.case.solution


def configure_asl():
    from pyomo.contrib.pynumero.asl import AmplInterface

    # IDAES installs its ASL beside IPOPT, which need not be on the process search path.
    if not AmplInterface.available():
        library = Path(idaes.bin_directory) / "libpynumero_ASL.so"
        if library.is_file():
            AmplInterface.libname = str(library)
