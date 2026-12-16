#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################


import textwrap
from sys import stdout

from pandas import DataFrame
from pyomo.environ import ConcreteModel, Var, assert_optimal_termination, value
from pyomo.environ import units as pyunits
from pyomo.util.check_units import assert_units_consistent

from idaes.core import FlowsheetBlock, UnitModelBlock, UnitModelCostingBlock
from idaes.core.solvers import get_solver
from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.core.util import DiagnosticsToolbox
from idaes.core.util.tables import stream_table_dataframe_to_string

from prommis.costing.redox_electrodialysis.cost_redox_electrodialysis import (
    RedoxElectrodialysisCosting,
    RedoxElectrodialysisCostingData,
)


def build_flowsheet():

    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)

    m.fs.redoxED = UnitModelBlock()

    m.fs.redoxED.cell_width = Var(
        initialize=0.1, units=pyunits.m, doc="Width of a diluate/concentrate channel,"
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
    m.fs.redoxED.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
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

    return m


def report(self, export=False):
    """
    self: flowsheet-level costing block
    export: generate csv results file to redox-mediated electrodialysis
      costing results
    """

    var_dict = {}

    cost_units = str(pyunits.get_units(self.capital_cost))
    annual_cost_units = str(pyunits.get_units(self.fixed_operating_cost))

    # design basis
    if hasattr(self, "aem_area"):
        var_dict["Total AEM Area [m^2]"] = value(self.aem_area)

    if hasattr(self, "cem_area"):
        var_dict["Total CEM Area [m^2]"] = value(self.cem_area)

    if hasattr(self, "electrode_area"):
        var_dict["Total Electrode Area [m^2]"] = value(self.electrode_area)

    if hasattr(self, "spacer_area"):
        var_dict["Total Electrode Area [m^2]"] = value(self.spacer_area)

    if hasattr(self, "stack_power"):
        var_dict["Stack Power Purchased [kW]"] = value(
            pyunits.convert(self.stack_power, to_units=pyunits.kW)
        )

    if hasattr(self, "pump_power"):
        var_dict["Pump Shaft Power [kW]"] = value(self.pump_power)

    # capital cost
    if hasattr(self, "capital_cost"):
        var_dict[f"Total Capital Cost [{cost_units}]"] = value(self.capital_cost)

    if hasattr(self, "aem_cost"):
        var_dict[f"AEM Cost [{cost_units}]"] = value(self.aem_cost)

    if hasattr(self, "cem_cost"):
        var_dict[f"CEM Cost [{cost_units}]"] = value(self.cem_cost)

    if hasattr(self, "spacer_cost"):
        var_dict[f"Spacer Cost [{cost_units}]"] = value(self.spacer_cost)

    if hasattr(self, "cell_pair_hardware_cost"):
        var_dict[f"Cell Pair Hardware Cost [{cost_units}]"] = value(
            self.cell_pair_hardware_cost
        )

    if hasattr(self, "electrode_cost"):
        var_dict[f"Electrode Cost [{cost_units}]"] = value(self.electrode_cost)

    if hasattr(self, "current_collector_cost"):
        var_dict[f"Current Collector Cost [{cost_units}]"] = value(
            self.current_collector_cost
        )

    if hasattr(self, "redox_channel_hardware_cost"):
        var_dict[f"Redox Channel Hardware Cost [{cost_units}]"] = value(
            self.redox_channel_hardware_cost
        )

    if hasattr(self, "rectifier_cost"):
        var_dict[f"Rectifier Cost [{cost_units}]"] = value(self.rectifier_cost)

    if hasattr(self, "pump_cost"):
        var_dict[f"Pump Cost [{cost_units}]"] = value(self.pump_cost)

    if hasattr(self, "electrolyte_charge_cost"):
        var_dict[f"Initial Electrolyte Charge Cost [{cost_units}]"] = value(
            self.electrolyte_charge_cost
        )

        var_dict[f"FerroCN Charge Cost [{cost_units}]"] = value(
            self.FerroCN_charge_cost
        )

        var_dict[f"FerriCN Charge Cost [{cost_units}]"] = value(
            self.FerriCN_charge_cost
        )

        var_dict[f"EDTA Charge Cost [{cost_units}]"] = value(self.edta_charge_cost)

    # fixed O&M cost
    if hasattr(self, "fixed_operating_cost"):
        var_dict[f"Total Fixed O&M Cost [{annual_cost_units}]"] = value(
            self.fixed_operating_cost
        )

    if hasattr(self, "membrane_replacement_cost"):
        var_dict[f"Membrane Replacement Cost [{annual_cost_units}]"] = value(
            self.membrane_replacement_cost
        )

    if hasattr(self, "electrode_replacement_cost"):
        var_dict[f"Electrode Replacement Cost [{annual_cost_units}]"] = value(
            self.electrode_replacement_cost
        )

    if hasattr(self, "maintenance_labor_chemical_cost"):
        var_dict[f"Maintenance, Labor and Chemical Cost [{annual_cost_units}]"] = value(
            self.maintenance_labor_chemical_cost
        )

    # variable O&M cost
    if hasattr(self, "variable_operating_cost"):
        var_dict[f"Total Variable O&M Cost [{annual_cost_units}]"] = value(
            self.variable_operating_cost
        )

    if hasattr(self, "stack_electricity_cost"):
        var_dict[f"Stack Electricity Cost [{annual_cost_units}]"] = value(
            self.stack_electricity_cost
        )

    if hasattr(self, "pump_operating_cost"):
        var_dict[f"Pump Electricity Cost [{annual_cost_units}]"] = value(
            self.pump_operating_cost
        )

    if hasattr(self, "electrolyte_replacement_cost"):
        var_dict[f"Electrolyte Replacement Cost [{annual_cost_units}]"] = value(
            self.electrolyte_replacement_cost
        )

    # total annual operating cost
    if hasattr(self, "fixed_operating_cost") and hasattr(
        self, "variable_operating_cost"
    ):
        var_dict[f"Total Annual Operating Cost [{annual_cost_units}]"] = value(
            self.fixed_operating_cost + self.variable_operating_cost
        )

    self.report_dir = {}
    self.report_dir["Value"] = {}
    self.report_dir["pos"] = {}

    count = 1
    for k, v in var_dict.items():
        self.report_dir["Value"][k] = value(v)
        self.report_dir["pos"][k] = count
        count += 1

    df = DataFrame.from_dict(self.report_dir, orient="columns")
    del df["pos"]
    if export:
        df.to_csv(f"{self.parent_block().local_name}_redoxED_costing_report.csv")

    print("\n" + "=" * 84)
    print("Redox-mediated electrodialysis costing report")
    print("-" * 84)
    stdout.write(
        textwrap.indent(
            stream_table_dataframe_to_string(df, float_format="{:.2f}".format), " " * 4
        )
    )
    print("\n" + "=" * 84 + "\n")


def main():
    m = build_flowsheet()
    dof = degrees_of_freedom(m)

    if dof != 0:
        raise ValueError(f"Expected 0 degrees of freedom, found {dof}")

    dt = DiagnosticsToolbox(m)

    dt.assert_no_structural_warnings()

    solver = get_solver()
    results = solver.solve(m, tee=True)
    assert_units_consistent(m)
    assert_optimal_termination(results)
    dt.assert_no_numerical_warnings()

    report(m.fs.redoxED.costing, export=False)

    return m


if __name__ == "__main__":
    m = main()
