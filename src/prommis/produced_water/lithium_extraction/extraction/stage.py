"""Countercurrent PrOMMiS SolventExtraction stages on a chemistry owner's declared species and balances.

Flows are mol/h at 1 L/h of the owner's nominal aqueous feed: raw brine in extraction-only scope and
washed feed in full-process scope, so each flow equals today's mol per nominal litre. The Engine record
is affine in those amounts, so the basis is never rescaled inside the stages.
"""

import json
import math
import os
import re
import shutil
import time
from dataclasses import KW_ONLY, dataclass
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
    ExternalFunction,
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
from idaes.core.util.scaling import constraint_scaling_transform

import numpy as np

from prommis.produced_water.lithium_extraction.extraction.solve_budget import (
    EXTRACTION_WALL_SECONDS,
)
from prommis.produced_water.lithium_extraction.process import feeds as records
from prommis.produced_water.lithium_extraction.process import (
    retained_references as references,
)
from prommis.solvent_extraction.solvent_extraction import SolventExtraction


@dataclass
class Chemistry:
    species: tuple
    supports: tuple
    conservation: tuple
    charges: tuple
    control_species: tuple
    feed_offset: tuple
    feed_matrix: tuple
    record: str
    library: Path
    certify: object
    record_species: tuple = ()
    parameters: tuple = ()
    _: KW_ONLY
    # The record problem's fixed T [K] and P [Pa]: the Engine callback's leading arguments (ePC-SAFT #1098, #1250).
    temperature_k: float
    pressure_pa: float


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
    # Opt-in (#256): solution volume is a per-state flow the caller supplies, independent of the H2O amount.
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
        # The #176 liquor accounting declares 1 kg water per litre.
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


def extraction_feed(brine, solvent, scope, aqueous_support, unsupported):
    """Map the physical feed and verify it fits the declared aqueous species."""
    if "physical_feed" in brine:
        feed = dict(brine)
    else:
        feed = records.extraction_feed(brine, solvent, scope)
        feed["raw_brine"] = brine
    if "unavailable" in feed:
        raise ValueError(feed["unavailable"])
    carried = {records.SPECIES_LABELS[s] for s in aqueous_support}
    if any(n != 0 for s, n in feed["model_feed"].items() if s not in carried):
        raise ValueError(unsupported)
    return feed


def fixed_extraction_stages(chemistry, aqueous, organic, stages, feed, design, solvent):
    model = build_stages(chemistry, aqueous, organic, stages)
    model.case.physical_feed, model.case.design, model.case.solvent = (
        feed,
        dict(design),
        solvent,
    )
    return model


def outlet_extraction(model, result):
    """Calculate net extraction and loading and check the physical raffinate."""
    aqueous, organic = model.case.feeds
    final = result["outlet_mol_per_raw_l"]
    lithium = (final["lithium-carrier"] - organic["lithium-carrier"]) / aqueous[
        "lithium-cation"
    ]
    sodium = final["sodium-carrier"] - organic["sodium-carrier"]
    raffinate = dict(model.case.physical_feed["model_feed"])
    raffinate.update(
        {records.SPECIES_LABELS[s]: final[s] for s in model.case.chemistry.supports[0]}
    )
    r7 = references.check_r7(
        model.case.physical_feed,
        raffinate,
        balance_residuals_mol_per_raw_l=result["balance_residuals_mol_per_raw_l"],
        balance_inventory_mol_per_raw_l=result["balance_inventory_mol_per_raw_l"],
        strict_certificate=result["strict_certificate"],
    )
    design = model.case.design
    inventory = design["organic_to_aqueous_ratio"] * design["extractant_mol_l"]
    loadings = [
        row["outlet_mol_per_raw_l"]["lithium-carrier"] / inventory
        for row in result["stages"]
    ]
    return lithium, sodium, r7, loadings


def build_stages(
    chemistry,
    aqueous_feed,
    organic_feed,
    stages,
    *,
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
        raise ValueError("owner conservation rows must be independent")
    independent = [j for j in range(len(species)) if j not in pivots]
    # One extent per independent species, N = [-B_p^-1 B_i; I], so outlets conserve every owner row.
    extents = np.zeros((len(species), len(independent)))
    extents[pivots] = -np.linalg.solve(basis[:, pivots], basis[:, independent])
    extents[independent, range(len(independent))] = 1.0
    if np.abs(basis @ extents).max() > 1e-12 or np.linalg.matrix_rank(extents) != len(
        species
    ) - len(basis):
        raise ValueError(
            "extent stoichiometry must span the null space of the owner conservation rows"
        )
    phases = {
        name: p for p, support in enumerate(chemistry.supports) for name in support
    }
    if set(phases) != set(species) or sum(map(len, chemistry.supports)) != len(species):
        raise ValueError("this stage requires disjoint, complete owner phase supports")
    inlet = {
        s: float(aqueous_feed.get(s, 0.0) + organic_feed.get(s, 0.0)) for s in species
    }
    if any(not np.isfinite(n) or n < 0 for n in inlet.values()):
        raise ValueError("owner feed must be finite and nonnegative")
    model = ConcreteModel()
    model.case = records.Case()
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
    fs.extents = ExtentReactions(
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
    # Litres of nominal aqueous stage feed per raw litre: 1 for raw brine, v for washed feed (#211 item 5).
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
    if chemistry.library is not None:
        function = "epcsaft_equilibrium_phase_component_amount"
        fs.response = ExternalFunction(
            library=str(chemistry.library),
            function=function + "_first_order" if first_order else function,
        )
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
    for k in fs.stages:
        chemistry = chemistries[k - 1]
        block = fs.stage[k]
        record_species = chemistry.record_species or species
        for s in set(species) - set(record_species):
            block.outlet[s].fix(0.0)
        block.equilibrium = Constraint(
            [
                j
                for j in independent
                if species[j] in record_species and chemistry.library
            ],
            rule=lambda b, j, k=k, c=chemistry, names=record_species: b.outlet[
                species[j]
            ]
            == fs.response(
                c.temperature_k,
                c.pressure_pa,
                *(incoming(k, s) for s in c.control_species),
                c.record,
                str(phases[species[j]]),
                str(names.index(species[j])),
            ),
        )
    model.feasibility = Objective(expr=0.0)
    return model


def initialize(model, profiles):
    """Set owner-retained stage amounts and their extents; no surrogate, cascade sweep or equilibrium solve."""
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
            for k in fs.stages:
                for j, equation in fs.stage[k].equilibrium.items():
                    outlets[equation] = fs.stage[k].outlet[
                        model.case.chemistry.species[j]
                    ]
        if hasattr(fs, "carbonation") and hasattr(fs.carbonation, "lithium_solubility"):
            carbon = fs.carbonation
            mother = carbon.reactor.cv_aqueous.properties_out[0].flow_mol_comp
            outlets[carbon.lithium_solubility] = mother["Li"]
            outlets[carbon.excess_carbonate] = mother["C"]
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
    fixed_replay=False,
    debit=None,
    max_iterations=50,
    max_evaluations=512,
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
    if model.case.start_at_bound:
        # IPOPT shifts a point at a bound before solving. The fixed replay
        # starts at an attained state, so keep this shift at primal precision.
        options["bound_push"] = options["bound_frac"] = options["constr_viol_tol"]
    if len(model.fs.stages) == 1:
        options["expect_infeasible_problem"] = "yes"
    if (
        model.case.start_at_bound
        and model.case.initial_accounts is not None
        and hasattr(model.fs, "plant_sizing")
        and not (hasattr(model, "rule") and model.rule.active)
    ):
        # Use the circulating chloride flow as the scale of its arc
        # equality. The unit nominal feed sets the absolute scale near zero.
        mother = model.fs.carbonation.mother_liquor
        chloride = [
            value(port.vars["flow_mol_comp"][0, "Cl"])
            for port in (mother.source, mother.destination)
        ]
        constraint_scaling_transform(
            mother.expanded_block.flow_mol_comp_equality[0, "Cl"],
            1 / max(1.0, *map(abs, chloride)),
        )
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
    if fixed_replay or debit is not None:
        if debit is not None:
            debit("user-scaling")
        return _bounded_fixed_solve(
            model, scaled, directory, options, max_evaluations=max_evaluations
        )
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


def _bounded_fixed_solve(model, scaled, directory, options, *, max_evaluations):
    """Count full NLP evaluations, including trial points, under #447's single start."""
    from pyomo.contrib.pynumero.algorithms.solvers.cyipopt_solver import CyIpoptSolver
    from pyomo.contrib.pynumero.interfaces.cyipopt_interface import CyIpoptNLP

    try:
        import cyipopt
    except ModuleNotFoundError as exc:
        if exc.name != "cyipopt":
            raise
        raise ModuleNotFoundError(
            "Install the lithium tutorial environment (lithium_setup.md)."
        ) from exc

    configure_asl()

    def progress():
        rows = (
            re.findall(
                r"^\s*\d+r?\s+-?[0-9.e+-]+\s+[0-9.e+-]+\s+[0-9.e+-]+.*$",
                log.read_text(),
                re.MULTILINE,
            )
            if log.is_file()
            else []
        )
        return dict(
            last_iteration=rows[-1].strip() if rows else None,
            primal_infeasibility_history=[float(line.split()[2]) for line in rows],
        )

    def retain_primal(primals, amounts, *, source):
        variables, constraints = nlp.get_pyomo_variables(), nlp.get_pyomo_constraints()
        model.case.solution.update(
            last_state={
                v.name: float(x / factors[v])
                for v, x in zip(variables, primals, strict=True)
                if np.isfinite(x)
            },
            last_state_source=source,
        )
        if amounts is None:
            return
        lower, upper = nlp.constraints_lb(), nlp.constraints_ub()
        violations = np.maximum(np.maximum(lower - amounts, amounts - upper), 0.0)
        raw_violations = violations / np.array([factors[c] for c in constraints])
        worst = sorted(
            np.flatnonzero(np.isfinite(raw_violations)),
            key=lambda i: raw_violations[i],
            reverse=True,
        )[:8]
        from idaes.core.util.scaling import (
            get_constraint_transform_applied_scaling_factor,
        )

        model.case.solution["largest_constraint_violations"] = {
            constraints[i].name: float(raw_violations[i]) for i in worst
        }
        residuals = []
        for i in worst:
            c = model.find_component(constraints[i].name)
            scale = factors[
                constraints[i]
            ] * get_constraint_transform_applied_scaling_factor(c, default=1.0)
            residuals.append(
                dict(
                    name=c.name,
                    residual=float(violations[i] / scale),
                    value=float(amounts[i] / scale),
                    lower=float(lower[i] / scale) if np.isfinite(lower[i]) else None,
                    upper=float(upper[i] / scale) if np.isfinite(upper[i]) else None,
                    scaled_residual=float(violations[i]),
                    scale_factor=scale,
                    units=str(units.get_units(c.body)),
                )
            )
        model.case.solution["constraint_residuals"] = residuals

    class CountedNLP(PyomoNLP):
        evaluations = 0
        evaluation_errors = 0
        last_evaluation_error = None
        last_constraints = None

        def __getattribute__(self, name):
            method = super().__getattribute__(name)
            if name in (
                "evaluate_objective",
                "evaluate_grad_objective",
                "evaluate_constraints",
                "evaluate_jacobian",
                "evaluate_hessian_lag",
            ):

                def counted(*args, **kwargs):
                    if self.evaluations >= max_evaluations:
                        raise RuntimeError(
                            f"IPOPT exhausted {max_evaluations} NLP evaluations"
                        )
                    self.evaluations += 1
                    try:
                        result = method(*args, **kwargs)
                        if name == "evaluate_constraints":
                            self.last_constraints = (
                                self.get_primals().copy(),
                                result.copy(),
                            )
                        return result
                    except PyNumeroEvaluationError as error:
                        self.evaluation_errors += 1
                        self.last_evaluation_error = dict(
                            method=name,
                            message=str(error),
                            primals={
                                var.name: (
                                    float(v / factors[var])
                                    if np.isfinite(v)
                                    else str(v)
                                )
                                for var, v in zip(
                                    self.get_pyomo_variables(),
                                    self.get_primals(),
                                    strict=True,
                                )
                            },
                        )
                        raise

                return counted
            return method

    started = time.monotonic()
    directory.mkdir(parents=True, exist_ok=True)
    log = directory.resolve() / "ipopt.log"
    nlp = CountedNLP(scaled)
    factors = scaled.component_scaling_factor_map
    name = "user-scaling"
    try:
        problem = CyIpoptNLP(nlp, halt_on_evaluation_error=False)
        x, info = CyIpoptSolver(problem, options | {"output_file": str(log)}).solve()
    except (RuntimeError, PyNumeroEvaluationError) as error:
        model.case.solution = {
            "termination": "unresolved",
            "attempt": name,
            "full_nlp_evaluations": nlp.evaluations,
            "full_nlp_evaluation_limit": max_evaluations,
            "reason": str(error),
            "options": options,
            "kkt": None,
            "scaled_kkt": _scaled_kkt(log),
            "evaluation_errors": nlp.evaluation_errors,
            "last_evaluation_error": nlp.last_evaluation_error,
        }
        if model.case.plant_inputs is not None:
            model.case.solution.update(progress())
            point = nlp.last_constraints or (nlp.get_primals(), None)
            retain_primal(*point, source="last completed constraint evaluation")
        raise
    variables, constraints = nlp.get_pyomo_variables(), nlp.get_pyomo_constraints()
    for variable, amount, zl, zu in zip(
        variables, x, info["mult_x_L"], info["mult_x_U"], strict=True
    ):
        variable.set_value(float(amount), skip_validation=True)
        scaled.ipopt_zL_out[variable], scaled.ipopt_zU_out[variable] = float(
            zl
        ), -float(zu)
    for constraint, dual in zip(constraints, info["mult_g"], strict=True):
        scaled.dual[constraint] = -float(dual)
    _load_scaled_solution(model, scaled)
    attempt = _attempt(name, Exception(info["status_msg"].decode()), directory)
    model.case.solution = {
        "termination": "optimal" if info["status"] == 0 else "unresolved",
        "attempt": name,
        "solve_and_kkt_s": time.monotonic() - started,
        "options": options,
        "attempts": [attempt],
        "full_nlp_evaluations": nlp.evaluations,
        "full_nlp_evaluation_limit": max_evaluations,
        "evaluation_errors": nlp.evaluation_errors,
        "last_evaluation_error": nlp.last_evaluation_error,
        "ipopt_version": ".".join(map(str, cyipopt.IPOPT_VERSION)),
        "washed_feed_l_per_raw_l": value(model.fs.washed_feed_l_per_raw_l),
    }
    raw_nlp = PyomoNLP(model)
    try:
        model.case.solution["kkt"] = _kkt(model, raw_nlp, record=model.case.solution)
    except PyNumeroEvaluationError as error:
        model.case.solution.update(kkt=None, raw_kkt_unavailable=str(error))
    model.case.solution.update(
        scaled_kkt=_scaled_kkt(log), solve_and_kkt_s=time.monotonic() - started
    )
    if info["status"] != 0:
        if model.case.plant_inputs is not None:
            model.case.solution.update(progress())
            # IPOPT can return a zero-filled constraint vector on a CPU stop.
            # Re-evaluate its returned primal for diagnosis outside the solver budget.
            nlp.set_primals(x)
            try:
                amount = PyomoNLP.evaluate_constraints(nlp)
            except PyNumeroEvaluationError as error:
                amount = None
                model.case.solution["returned_constraint_evaluation"] = str(error)
            retain_primal(x, amount, source="IPOPT returned primal")
            objective = next(model.component_data_objects(Objective, active=True))
            product = model.fs.carbonation.product_mol
            model.case.solution["returned_quantities"] = {
                name: v
                for name, expr in (
                    ("objective", objective),
                    ("li2co3_mol_per_raw_l", product),
                )
                if (v := value(expr, exception=False)) is not None and math.isfinite(v)
            }
        raise RuntimeError(
            f"IPOPT unresolved: {attempt}; {nlp.evaluations} NLP evaluations"
        )
    try:
        model.case.solution.update(
            outlet_jacobian(model, raw_nlp, options["constr_viol_tol"])
        )
    except PyNumeroEvaluationError:
        model.case.solution.update(
            termination="unresolved",
            evaluation_errors=nlp.evaluation_errors,
            last_evaluation_error=nlp.last_evaluation_error,
        )
        raise
    model.case.solution["full_nlp_evaluations"] = nlp.evaluations
    model.case.solved_values = solved_values(model)
    return model.case.solution


def outlet_jacobian(model, nlp, constraint_tolerance):
    """Propagate local equality residuals to the raw-litre extraction outlets."""
    from scipy.sparse.linalg import splu

    equality = nlp.constraints_lb() == nlp.constraints_ub()
    variables = nlp.get_pyomo_variables()
    included = np.ones(len(variables), dtype=bool)
    if model.case.plant_inputs is not None and hasattr(model, "rule"):
        # Evaluate state sensitivity conditional on the attained operating settings.
        controls = {id(v) for v in model.case.decisions.values()}
        controls.add(id(model.fs.mother_liquor_return.fraction))
        inputs = model.case.plant_inputs
        if not (inputs["mvr_configuration"] or inputs.get("three_effect")) and hasattr(
            model.fs, "concentration"
        ):
            controls.discard(id(model.fs.strip.aqueous_to_organic))
        included = np.array([id(v) not in controls for v in variables])
        target = getattr(model.fs.design, "li_target", None)
        equality = equality & np.array(
            [c is not target for c in nlp.get_pyomo_constraints()]
        )
    from pyomo.core.base.suffix import SuffixFinder

    finder = SuffixFinder("scaling_factor", 1.0, model)
    scales = np.array([finder.find(c) for c in nlp.get_pyomo_constraints()])
    jacobian = (
        nlp.evaluate_jacobian()
        .multiply(scales[:, None])
        .tocsc()[equality, :][:, included]
        .tocsc()
    )
    columns = {id(variables[j]): k for k, j in enumerate(np.flatnonzero(included))}
    factor = value(model.fs.washed_feed_l_per_raw_l)
    propagation = {}
    extraction_bound = None
    cost_bounds, duty_bounds = {}, {}
    strip_water_gap_bound = None
    if jacobian.shape[0] == jacobian.shape[1]:
        try:
            lu = splu(jacobian)
        except RuntimeError:
            pass  # Leave the conditioning unresolved in the record.
        else:
            for k in model.fs.stages:
                for name, stream in model.fs.stage[k].outlet.items():
                    if id(stream) in columns:
                        delta = np.zeros(jacobian.shape[1])
                        delta[columns[id(stream)]] = 1.0
                        gain = float(np.linalg.norm(lu.solve(delta, trans="T"), ord=1))
                        propagation[f"{k}/{name}"] = (
                            gain * constraint_tolerance * factor
                        )
            if model.case.plant_inputs is not None:
                # At fixed settings J dx = dr. For each cost line propagate its own
                # absolute residual bound using the transposed equality system.
                from pyomo.core.expr.calculus.derivatives import differentiate
                from pyomo.core.expr.visitor import identify_variables

                p = model.fs.plant_costing
                cf = value(p.capacity_factor)
                terms = {
                    "capital": 1e6 * p.annualized_cost,
                    "fixed": 1e6 * p.total_fixed_OM_cost,
                    "overhead": 1e6 * cf * p.plant_overhead_cost[0],
                }
                terms.update(
                    {
                        k: 1e6 * cf * v
                        for (_, k), v in p.variable_operating_costs.items()
                    }
                )
                product = (
                    model.case.plant_inputs["dry_kg_h"]
                    * model.case.plant_inputs["operating_hours"]
                    / 1000
                )

                def bound(expr):
                    vs = [
                        v
                        for v in identify_variables(expr, include_fixed=False)
                        if id(v) in columns
                    ]
                    grad = np.zeros(jacobian.shape[1])
                    if vs:
                        for v, g in zip(
                            vs, differentiate(expr, wrt_list=vs), strict=True
                        ):
                            grad[columns[id(v)]] = value(g)
                    return (
                        float(np.linalg.norm(lu.solve(grad, trans="T"), ord=1))
                        * constraint_tolerance
                    )

                cost_bounds = {
                    name: bound(expr)
                    for name, expr in (terms | {"product_t_y": product}).items()
                }
                if model.case.initial_accounts is not None:
                    from prommis.produced_water.lithium_extraction.process import (
                        waters as brines,
                    )

                    fs = model.fs
                    gross = fs.strip_liquid.properties_out[0].flow_mol_phase_comp[
                        "Liq", "H2O"
                    ]
                    gap = (
                        gross * 3600 * brines.WATER_MOLAR_MASS_KG
                        - fs.concentration.net_water_kg
                    )
                    strip_water_gap_bound = bound(gap)
                inputs = model.case.plant_inputs
                if "required_equipment" in inputs:
                    mvr = inputs["mvr_configuration"]
                    n_dryer = inputs["dryer_configuration"][0]
                    dry = inputs["dry_kg_h"]
                    duties = {
                        k: s for k, (_, s, _) in inputs["required_equipment"].items()
                    } | dict(
                        dryer_vapor_kg_h=dry * (1 / 0.895 - 1 / 0.995) / n_dryer,
                        dryer_discharge_kg_h=dry / 0.995 / n_dryer,
                    )
                    vapor = inputs["mvr_vapor_bound_basis_kg_h"]
                    if vapor is None:
                        vapor = inputs["mvr_vapor_kg_h"]
                    duties["mvr_vapor_kg_h"] = vapor / mvr[0] if mvr else vapor
                    if mvr:
                        duties["mvr_liquid_m3_h"] = inputs["mvr_feed_m3_h"] / mvr[0]
                    duty_bounds = {name: bound(expr) for name, expr in duties.items()}
            final = model.fs.stage[len(model.fs.stages)].outlet
            if "lithium-cation" in final and "lithium-cation" in model.fs.boundary:
                last = final["lithium-cation"]
                inlet = model.fs.boundary["lithium-cation"]
                li = value(inlet)
            else:
                li = 0.0
            if li > 0 and id(last) in columns:
                # The mixed volume cancels in the extraction fraction. Propagate
                # both Li quantities through the same fixed-control equations.
                delta = np.zeros(jacobian.shape[1])
                delta[columns[id(last)]] = -1 / li
                if id(inlet) in columns:
                    delta[columns[id(inlet)]] += value(last) / li**2
                extraction_bound = (
                    float(np.linalg.norm(lu.solve(delta, trans="T"), ord=1))
                    * constraint_tolerance
                )
    return {
        **(
            {
                "plant_line_jacobian_bounds": cost_bounds,
                "plant_duty_jacobian_bounds": duty_bounds,
            }
            if model.case.plant_inputs is not None
            else {}
        ),
        **(
            {"strip_water_gap_bound_kg_per_raw_l": strip_water_gap_bound}
            if strip_water_gap_bound is not None
            else {}
        ),
        "outlet_jacobian_bound_mol_per_raw_l": propagation,
        "extraction_jacobian_bound": extraction_bound,
        "residual_jacobian_shape": list(jacobian.shape),
    }


def report(model, *, certify=True):
    """Recompute conservation and owner strict certificates from the solved connected streams."""
    if model.case.solution is None:
        raise ValueError("report requires a solved model")
    chemistry, rows, residuals, inventories = model.case.chemistry, [], {}, {}
    model.case.feeds = tuple(
        {s: value(model.fs.boundary[s]) for s in feed} for feed in model.case.feeds
    )
    for k in model.fs.stages:
        chemistry = model.case.chemistries[k - 1]
        inlet = {s: float(value(model.case.incoming(k, s))) for s in chemistry.species}
        inlet.update(
            {s: value(model.case.incoming(k, s)) for s, _ in chemistry.parameters}
        )
        outlet = {
            s: float(value(model.fs.stage[k].outlet[s])) for s in chemistry.species
        }
        balances = {
            str(r): sum(
                c * (outlet[s] - inlet[s])
                for s, c in zip(chemistry.species, row, strict=True)
            )
            for r, row in enumerate(chemistry.conservation)
        }
        residuals.update({f"stage{k}/{r}": n for r, n in balances.items()})
        inventories.update(
            {
                f"stage{k}/{r}": math.fsum(
                    abs(c * amount[s])
                    for s, c in zip(chemistry.species, row, strict=True)
                    for amount in (inlet, outlet)
                )
                for r, row in enumerate(chemistry.conservation)
            }
        )
        certificate = (
            chemistry.certify(inlet, outlet) if certify else {"status": "deferred"}
        )
        terminal = {}
        if k == len(model.fs.stages):
            unit = model.fs.extraction.mscontactor
            for name, support in zip(
                ("aqueous", "organic"), chemistry.supports, strict=True
            ):
                for s in support:
                    material = getattr(unit, name + "_material_balance")[0, k, s]
                    generation = getattr(
                        unit, name + "_heterogeneous_reaction_constraint"
                    )[0, k, name, s]
                    g = getattr(unit, name + "_heterogeneous_reactions_generation")[
                        0, k, name, s
                    ]
                    terminal[s] = {
                        "material": -value(material.body - material.lower),
                        "generation": value(generation.body - generation.lower),
                        "extent_generation": value(g)
                        - value(generation.body - generation.lower),
                    }
            for j, constraint in model.fs.stage[k].equilibrium.items():
                terminal[chemistry.species[j]]["equilibrium"] = value(
                    constraint.body - constraint.lower
                )
        charges = [
            sum(
                chemistry.charges[chemistry.species.index(s)] * outlet[s]
                for s in support
            )
            for support in chemistry.supports
        ]
        rows.append(
            {
                "stage": k,
                "inlet_mol_per_raw_l": inlet,
                "outlet_mol_per_raw_l": outlet,
                "balance_residuals_mol_per_raw_l": balances,
                "phase_charge_eq_per_raw_l": charges,
                "certificate": certificate,
                "terminal_residuals_mol_per_nominal_l": terminal,
            }
        )
    final = {
        s: rows[-1 if s in chemistry.supports[0] else 0]["outlet_mol_per_raw_l"][s]
        for s in chemistry.species
    }
    inlet = {
        s: sum(feed.get(s, 0.0) for feed in model.case.feeds) for s in chemistry.species
    }
    entrained = (
        {s: value(n) for s, n in model.fs.raffinate_entrained_organic.items()}
        if len(rows) > 1 and hasattr(model.fs, "raffinate_entrained_organic")
        else {}
    )
    residuals.update(
        {
            f"global/{r}": sum(
                c * (final[s] + entrained.get(s, 0.0) - inlet[s])
                for s, c in zip(chemistry.species, row, strict=True)
            )
            for r, row in enumerate(chemistry.conservation)
        }
    )
    inventories.update(
        {
            f"global/{r}": math.fsum(
                abs(c * amount.get(s, 0.0))
                for s, c in zip(chemistry.species, row, strict=True)
                for amount in (inlet, final, entrained)
            )
            for r, row in enumerate(chemistry.conservation)
        }
    )
    return {
        "stages": rows,
        "outlet_mol_per_raw_l": final,
        "solve": model.case.solution,
        "balance_inventory_mol_per_raw_l": inventories,
        "balance_residuals_mol_per_raw_l": residuals,
        "strict_certificate": all(
            r["certificate"]["status"] == "evaluated"
            and r["certificate"]["outlet_max_difference_mol_per_raw_l"] <= 1e-9
            for r in rows
        ),
    }
