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

import pytest

from idaes.core import FlowsheetBlock, UnitModelBlock, UnitModelCostingBlock
from idaes.core.solvers import get_solver
from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.core.util import DiagnosticsToolbox

from prommis.costing.redox_electrodialysis.cost_redox_electrodialysis import (
    RedoxElectrodialysisCosting,
    RedoxElectrodialysisCostingData,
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
    model = base_model()
    return model


@pytest.mark.unit
def test_build(model):
    model.fs.redoxED.costing = UnitModelCostingBlock(
        flowsheet_costing_block=model.fs.costing,
        costing_method=RedoxElectrodialysisCostingData.cost_redox_electrodialysis,
        costing_method_arguments={
            "has_rectifier": True,
            "num_aem": 10,
            "num_cem": 11,
            "redox_circulation_flow_vol": 10 * pyunits.L / pyunits.min,
            "redox_circulation_pressure_drop": 0.5 * pyunits.bar,
            "process_flow_vol": 10 * pyunits.L / pyunits.min,
            "process_pressure_drop": 0.5 * pyunits.bar,
            "resource_prices": {
                "FerroCN": 2.15 * pyunits.USD_2018 / pyunits.kg,
                "FerriCN": 67.62 * pyunits.USD_May_2026 / pyunits.kg,
                "edta": 3.00 * pyunits.USD_May_2026 / pyunits.kg,
            },
            "FerroCN_charge_mass": 0.56 * pyunits.kg,
            "FerriCN_charge_mass": 0.56 * pyunits.kg,
            "edta_charge_mass": 2.92 * pyunits.kg,
        },
    )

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
    assert isinstance(model.fs.costing.aem_reference_cost, Param)
    assert isinstance(model.fs.costing.cem_reference_cost, Param)
    assert isinstance(model.fs.costing.spacer_reference_cost, Param)
    assert isinstance(model.fs.costing.electrode_reference_cost, Param)
    assert isinstance(model.fs.costing.current_collector_reference_cost, Param)
    assert isinstance(model.fs.costing.rectifier_reference_cost, Param)
    assert isinstance(model.fs.costing.pump_reference_cost, Param)
    assert isinstance(model.fs.costing.pump_base_capacity, Param)
    assert isinstance(model.fs.costing.pump_scaling_exponent, Param)
    assert isinstance(model.fs.costing.redox_channel_hardware_factor, Param)
    assert isinstance(model.fs.costing.cell_pair_hardware_factor, Param)
    assert isinstance(model.fs.costing.factor_membrane_replacement, Param)
    assert isinstance(model.fs.costing.factor_electrode_replacement, Param)
    assert isinstance(model.fs.costing.rectifier_efficiency, Param)
    assert isinstance(model.fs.costing.pump_efficiency, Param)
    assert isinstance(model.fs.costing.annual_operating_hours, Param)
    assert isinstance(model.fs.costing.factor_maintenance_labor_chemical, Param)
    assert isinstance(model.fs.costing.factor_electrolyte_replacement, Param)
    assert isinstance(model.fs.costing.num_redox_pumps, Param)
    assert isinstance(model.fs.costing.num_process_pumps, Param)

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
    assert (
        pyunits.get_units(model.fs.redoxED.costing.capital_cost) == pyunits.USD_May_2026
    )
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
    assert value(model.fs.redoxED.costing.electrode_area) == pytest.approx(
        0.1, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.stack_power) == pytest.approx(
        0.3684, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.capital_cost) == pytest.approx(
        31736.60, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.fixed_operating_cost) == pytest.approx(
        1153.96, rel=1e-4
    )
    assert value(model.fs.redoxED.costing.variable_operating_cost) == pytest.approx(
        378.18, rel=1e-4
    )
