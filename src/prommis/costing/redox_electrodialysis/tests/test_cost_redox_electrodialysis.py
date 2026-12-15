#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################


from pyomo.environ import ConcreteModel, Var, assert_optimal_termination
from pyomo.environ import units as pyunits
from pyomo.util.check_units import assert_units_consistent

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


@pytest.mark.component
def test_redox_ed_costing(model):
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
                "FerriCN": 70.85 * pyunits.USD_May_2026 / pyunits.kg,
                "edta": 3.00 * pyunits.USD_May_2026 / pyunits.kg,
            },
            "FerroCN_charge_mass": 0.56 * pyunits.kg,
            "FerriCN_charge_mass": 0.56 * pyunits.kg,
            "edta_charge_mass": 2.92 * pyunits.kg,
        },
    )
