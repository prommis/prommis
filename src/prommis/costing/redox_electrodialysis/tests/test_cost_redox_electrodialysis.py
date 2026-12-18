#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################


from pyomo.environ import (
    ConcreteModel,
    Var,
    Constraint,
    Expression,
    Param,
    value,
    assert_optimal_termination,
)
from pyomo.environ import units as pyunits
from pyomo.util.check_units import assert_units_consistent, assert_units_equivalent
from pyomo.util.calc_var_value import calculate_variable_from_constraint

import pytest
import re

from idaes.core import FlowsheetBlock, UnitModelBlock, UnitModelCostingBlock
from idaes.core.solvers import get_solver
from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.core.util import DiagnosticsToolbox
from idaes.core.util.exceptions import ConfigurationError

from prommis.costing.redox_electrodialysis.cost_redox_electrodialysis import (
    RedoxElectrodialysisCosting,
    RedoxElectrodialysisCostingData,
)
from prommis.costing.redox_electrodialysis.cost_redox_ed_flowsheet import (
    build_flowsheet,
)


def base_model():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)

    m.fs.redoxED = UnitModelBlock()

    m.fs.redoxED.cell_width = Var(
        initialize=0.1,
        units=pyunits.m,
        doc="Width of a diluate/concentrate channel",
    )

    m.fs.redoxED.cell_length = Var(
        initialize=0.5,
        units=pyunits.m,
        doc="Length of a diluate/concentrate channel",
    )
    m.fs.redoxED.power_electrical = Var(
        initialize=0.35,
        units=pyunits.kW,
        doc="Direct current electrical load of the stack",
    )
    m.fs.redoxED.cell_width.fix()
    m.fs.redoxED.cell_length.fix()
    m.fs.redoxED.power_electrical.fix()

    m.fs.costing = RedoxElectrodialysisCosting()

    return m


@pytest.fixture(scope="module")
def model():
    return build_flowsheet()


@pytest.mark.unit
def test_build(model):

    assert isinstance(model.fs.redoxED.costing.capital_cost, Var)
    assert isinstance(model.fs.redoxED.costing.fixed_operating_cost, Var)
    assert isinstance(model.fs.redoxED.costing.variable_operating_cost, Var)
    assert isinstance(model.fs.redoxED.costing.capital_cost_constraint, Constraint)
    assert isinstance(
        model.fs.redoxED.costing.fixed_operating_cost_constraint, Constraint
    )
    assert isinstance(
        model.fs.redoxED.costing.variable_operating_cost_constraint, Constraint
    )
    assert isinstance(model.fs.redoxED.costing.aem_cost, Expression)
    assert isinstance(model.fs.redoxED.costing.cem_cost, Expression)
    assert isinstance(model.fs.redoxED.costing.spacer_cost, Expression)
    assert isinstance(model.fs.redoxED.costing.electrode_cost, Expression)
    assert isinstance(model.fs.redoxED.costing.current_collector_cost, Expression)
    assert isinstance(model.fs.redoxED.costing.rectifier_cost, Expression)
    assert isinstance(model.fs.redoxED.costing.pump_cost, Expression)
    assert isinstance(model.fs.redoxED.costing.electrolyte_charge_cost, Expression)
    assert isinstance(model.fs.redoxED.costing.aem_reference_cost, Param)
    assert isinstance(model.fs.redoxED.costing.cem_reference_cost, Param)
    assert isinstance(model.fs.redoxED.costing.spacer_reference_cost, Param)
    assert isinstance(model.fs.redoxED.costing.electrode_reference_cost, Param)
    assert isinstance(model.fs.redoxED.costing.current_collector_reference_cost, Param)
    assert isinstance(model.fs.redoxED.costing.rectifier_reference_cost, Param)
    assert isinstance(model.fs.redoxED.costing.pump_reference_cost, Param)
    assert isinstance(model.fs.redoxED.costing.pump_base_capacity, Param)
    assert isinstance(model.fs.redoxED.costing.pump_scaling_exponent, Param)
    assert isinstance(model.fs.redoxED.costing.redox_channel_hardware_factor, Param)
    assert isinstance(model.fs.redoxED.costing.cell_pair_hardware_factor, Param)
    assert isinstance(model.fs.redoxED.costing.factor_membrane_replacement, Param)
    assert isinstance(model.fs.redoxED.costing.factor_electrode_replacement, Param)
    assert isinstance(model.fs.redoxED.costing.rectifier_efficiency, Param)
    assert isinstance(model.fs.redoxED.costing.pump_efficiency, Param)
    assert isinstance(model.fs.redoxED.costing.annual_operating_hours, Param)
    assert isinstance(model.fs.redoxED.costing.factor_maintenance_labor_chemical, Param)
    assert isinstance(model.fs.redoxED.costing.factor_electrolyte_replacement, Param)
    assert isinstance(model.fs.redoxED.costing.num_redox_pumps, Param)
    assert isinstance(model.fs.redoxED.costing.num_process_pumps, Param)

    assert degrees_of_freedom(model) == 0


@pytest.mark.unit
def test_structural_issues(model):
    dt = DiagnosticsToolbox(model)
    dt.assert_no_structural_warnings()


@pytest.mark.unit
def test_units(model):
    assert_units_consistent(model)


@pytest.mark.component
@pytest.mark.solver
def test_solve(model):
    solver = get_solver()
    results = solver.solve(model, tee=False)

    assert_optimal_termination(results)


@pytest.mark.component
@pytest.mark.solver
def test_numerical_issues(model):
    dt = DiagnosticsToolbox(model)
    dt.assert_no_numerical_warnings()


@pytest.mark.component
@pytest.mark.solver
def test_solutions(model):

    assert_units_equivalent(model.fs.redoxED.costing.capital_cost, pyunits.USD_May_2026)
    assert_units_equivalent(
        model.fs.redoxED.costing.fixed_operating_cost,
        pyunits.USD_May_2026 / pyunits.year,
    )
    assert_units_equivalent(
        model.fs.redoxED.costing.variable_operating_cost,
        pyunits.USD_May_2026 / pyunits.year,
    )
    assert value(model.fs.redoxED.costing.aem_area) == pytest.approx(0.5, rel=1e-4)
    assert value(model.fs.redoxED.costing.cem_area) == pytest.approx(0.55, rel=1e-4)
    assert value(model.fs.redoxED.costing.spacer_area) == pytest.approx(1.0, rel=1e-4)
    assert value(model.fs.redoxED.costing.electrode_area) == pytest.approx(
        0.1, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.pump_power) == pytest.approx(
        0.035714, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.stack_power) == pytest.approx(
        0.36842, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.aem_cost) == pytest.approx(450.31, rel=1e-4)
    assert value(model.fs.redoxED.costing.cem_cost) == pytest.approx(
        436.27119, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.spacer_cost) == pytest.approx(
        14.22222, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.cell_pair_hardware_cost) == pytest.approx(
        450.40170, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.electrode_cost) == pytest.approx(
        300.84563, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.current_collector_cost) == pytest.approx(
        18.11473, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.redox_channel_hardware_cost) == pytest.approx(
        150.42282, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.rectifier_cost) == pytest.approx(
        37.02650, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.pump_cost) == pytest.approx(
        29830.63053, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.FerroCN_charge_cost) == pytest.approx(
        1.72485, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.FerriCN_charge_cost) == pytest.approx(
        37.86720, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.edta_charge_cost) == pytest.approx(
        8.76, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.electrolyte_charge_cost) == pytest.approx(
        48.35205, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.capital_cost) == pytest.approx(
        31736.59737, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.membrane_replacement_cost) == pytest.approx(
        177.31624, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.electrode_replacement_cost) == pytest.approx(
        60.16913, rel=1e-4
    )
    assert value(
        model.fs.redoxED.costing.maintenance_labor_chemical_cost
    ) == pytest.approx(916.47512, rel=1e-4)
    assert value(
        model.fs.redoxED.costing.electrolyte_replacement_cost
    ) == pytest.approx(96.7041, rel=1e-4)
    assert value(model.fs.redoxED.costing.stack_electricity_cost) == pytest.approx(
        256.59947, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.pump_operating_cost) == pytest.approx(
        24.874438, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.fixed_operating_cost) == pytest.approx(
        1153.96048, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.variable_operating_cost) == pytest.approx(
        378.17800, rel=1e-4
    )


@pytest.mark.unit
def test_missing_electrolyte_price():
    for e in ["FerroCN", "FerriCN", "edta"]:
        model = base_model()

        with pytest.raises(
            ConfigurationError,
            match=re.escape(
                f"{e}_charge_mass was given, but no price for '{e}' is available."
            ),
        ):
            model.fs.redoxED.costing = UnitModelCostingBlock(
                flowsheet_costing_block=model.fs.costing,
                costing_method=RedoxElectrodialysisCostingData.cost_redox_electrodialysis,
                costing_method_arguments={f"{e}_charge_mass": 1 * pyunits.kg},
            )


@pytest.fixture(scope="module")
def minimal_configuration_model():
    """Build costing with no optional rectifier, pumps, or electrolyte charge."""
    model = base_model()
    model.fs.redoxED.costing = UnitModelCostingBlock(
        flowsheet_costing_block=model.fs.costing,
        costing_method=RedoxElectrodialysisCostingData.cost_redox_electrodialysis,
        costing_method_arguments={"has_rectifier": False},
    )

    return model


@pytest.mark.unit
def test_minimal_configuration_build(minimal_configuration_model):

    assert degrees_of_freedom(minimal_configuration_model.fs.redoxED.costing) == 0


@pytest.mark.unit
def test_minimal_configuration_structural_issues(minimal_configuration_model):
    dt = DiagnosticsToolbox(minimal_configuration_model)
    dt.assert_no_structural_warnings()


@pytest.mark.unit
def test_minimal_configuration_units(minimal_configuration_model):
    assert_units_consistent(minimal_configuration_model)


@pytest.mark.component
@pytest.mark.solver
def test_minimal_configuration_solve(minimal_configuration_model):
    solver = get_solver()
    results = solver.solve(minimal_configuration_model, tee=False)
    assert_optimal_termination(results)


@pytest.mark.component
@pytest.mark.solver
def test_minimal_configuration_numerical_issues(minimal_configuration_model):
    dt = DiagnosticsToolbox(minimal_configuration_model)
    dt.assert_no_numerical_warnings()


@pytest.mark.component
@pytest.mark.solver
def test_minimal_configuration_solutions(minimal_configuration_model):

    model = minimal_configuration_model

    assert value(model.fs.redoxED.costing.rectifier_cost) == 0
    assert value(model.fs.redoxED.costing.pump_cost) == 0
    assert value(model.fs.redoxED.costing.pump_power) == 0
    assert value(model.fs.redoxED.costing.pump_operating_cost) == 0
    assert value(model.fs.redoxED.costing.electrolyte_charge_cost) == 0
    assert value(model.fs.redoxED.costing.electrolyte_replacement_cost) == 0
    assert value(model.fs.redoxED.costing.stack_power) == pytest.approx(0.35, rel=1e-4)
    assert value(model.fs.redoxED.costing.aem_cost) == pytest.approx(45.03100, rel=1e-4)
    assert value(model.fs.redoxED.costing.cem_cost) == pytest.approx(79.32203, rel=1e-4)
    assert value(model.fs.redoxED.costing.electrode_cost) == pytest.approx(
        300.84563, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.stack_electricity_cost) == pytest.approx(
        243.76949, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.capital_cost) == pytest.approx(
        658.04606, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.fixed_operating_cost) == pytest.approx(
        92.02515, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.variable_operating_cost) == pytest.approx(
        243.76949, rel=1e-4
    )


@pytest.mark.unit
def test_pump_flow_without_pressure_drop():
    model = base_model()
    model.fs.redoxED.costing = UnitModelCostingBlock(
        flowsheet_costing_block=model.fs.costing,
        costing_method=RedoxElectrodialysisCostingData.cost_redox_electrodialysis,
        costing_method_arguments={
            "redox_circulation_flow_vol": 10 * pyunits.L / pyunits.min
        },
    )
    assert value(model.fs.redoxED.costing.pump_cost) == pytest.approx(
        9943.54351, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.pump_power) == 0
    assert value(model.fs.redoxED.costing.pump_operating_cost) == 0


@pytest.mark.unit
def test_no_maintenance_labor_chemical():
    model = base_model()
    model.fs.redoxED.costing = UnitModelCostingBlock(
        flowsheet_costing_block=model.fs.costing,
        costing_method=RedoxElectrodialysisCostingData.cost_redox_electrodialysis,
        costing_method_arguments={"include_maintenance_labor_chemical": False},
    )

    assert not hasattr(model.fs.redoxED.costing, "maintenance_labor_chemical_cost")

    calculate_variable_from_constraint(
        model.fs.redoxED.costing.fixed_operating_cost,
        model.fs.redoxED.costing.fixed_operating_cost_constraint,
    )

    assert value(model.fs.redoxED.costing.fixed_operating_cost) == pytest.approx(
        value(
            model.fs.redoxED.costing.membrane_replacement_cost
            + model.fs.redoxED.costing.electrode_replacement_cost
        ),
        rel=1e-4,
    )
