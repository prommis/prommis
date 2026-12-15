#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""
costing method for the redox-mediated electrodialysis (Redox-ED) unit model.
"""

__author__ = "A. Ojo, B. Paul"
__version__ = "1.0.0"

from pyomo.core.base.units_container import InconsistentUnitsError
from pyomo.environ import Constraint, NonNegativeReals, Param, Var, value
from pyomo.environ import units as pyunits, floor

import idaes.logger as idaeslog
from idaes.core import (
    declare_process_block_class,
    FlowsheetCostingBlockData,
)
from idaes.core.util.exceptions import ConfigurationError
from idaes.core.util.math import smooth_min


from prommis.costing.ree_costing_dictionaries import (
    load_default_resource_prices,
    register_ree_currency_units,
)

_log = idaeslog.getLogger(__name__)


def custom_REE_plant_currency_units():
    """
    Define conversion rates for US Dollars based on CE Index.
    """
    register_ree_currency_units()
    if "USD_May_2026" in pyunits._pint_registry:  # pylint: disable=protected-access
        # Assume that custom REE plant units have already been registered
        # Log a message and end
        _log.debug(
            "Custom REE plant currency units (USD_May_2026) "
            "already appear in Pyomo unit registry. Assuming repeated "
            "call of custom_power_plant_currency_units."
        )
    else:
        pyunits.load_definitions_from_strings(
            [
                # from https://www.chemengonline.com/plant-cost-index-beta/ as of 09/01/2026
                "USD_May_2026 = 500/864.0 * USD_CE500",
            ]
        )


def _add_scalable_cost_params(
    blk,
    item,
    reference_cost,
    reference_cost_units,
    base_capacity=None,
    base_capacity_units=None,
    scaling_exponent=None,
):
    """
    This adds the parameters needed by the cost items for the economic of scales approach.

    Linear (``base capacity`` is None): ``<item>_reference_cost`` has a unit price e.g. USD/m**2.

    Power law (``base capacity`` given): ``<item>_reference_cost`` is the total cost at ``<item>_base_capacity``,
        scaled by ``(capacity/base_capacity)**<item>_exponent``.



    Args:
        blk: A costing block where costing variables and constraints can be added to.
        item: prefix for the parameter names, e.g. "aem".
        reference_cost: default value for <item>_reference_cost.
        reference_cost_units: unit for <item>_capital_cost, e.g. USD_May_2026/m**2 (linear)
            or USD_2016 (power law).
        base_capacity: capacity at which ``reference_cost`` was quoted.
        base_capacity_units: unit of ``base_capacity``, e.g. gal/min.
        scaling_exponent: power-law exponent. This is required with ``base_capacity``.

    Raises:
        ConfigurationError: if the power-law arguments are incomplete.
    """

    setattr(
        blk,
        f"{item}_reference_cost",
        Param(
            mutable=True,
            initialize=reference_cost,
            units=reference_cost_units,
            doc=f"Reference cost of {item}",
        ),
    )

    if base_capacity is None:
        if scaling_exponent is not None:
            raise ConfigurationError(
                f"{item}: scaling_exponent requires base_capacity."
            )
    else:
        if base_capacity_units is None or scaling_exponent is None:
            raise ConfigurationError(
                f"{item}: base_capacity requires base_capacity_units and scaling_exponent."
            )

        setattr(
            blk,
            f"{item}_base_capacity",
            Param(
                mutable=True,
                initialize=base_capacity,
                units=base_capacity_units,
                doc=f"Reference size that {item}_capital_cost is quoted at",
            ),
        )

        setattr(
            blk,
            f"{item}_scaling_exponent",
            Param(
                mutable=True,
                initialize=scaling_exponent,
                units=pyunits.dimensionless,
                doc=f"Cost-scaling exponent for {item}",
            ),
        )


def _redox_resource_price(prices, key, argument):
    """
    Looks up a redox electrolyte price.

    Args:
        prices: a price dictionary similar to "load_default_resource_prices()".
        key: the price to look up e.g. "FerroCN"
        argument: the ``cost_redox_electrodialysis`` argument that requires this price.

    Raises:
        ConfigurationError: if ``key`` is not in ``prices``

    """
    if key not in prices:
        raise ConfigurationError(
            f"{argument} was given, but no price for '{key}' is available. "
            f"The costing dictionary has no '{key}' entry, so it must be "
            "supplied explicitly, e.g. cost_redox_electrodialysis(..., "
            f"resource_prices={{'{key}': 1.5 * pyunits.USD_2023 / pyunits.kg}})."
        )
    return prices[key]


def _scaled_cost(blk, item, new_capacity, to_units):
    """
    Calculate the cost of a scalable item added by "_add_scalable_cost_params".

        linear: reference_cost * new_capacity

        power law: reference_cost * (new_capacity/base_capacity)**scaling_exponent
    """

    reference_cost = getattr(blk, f"{item}_reference_cost")
    base_capacity = getattr(blk, f"{item}_base_capacity", None)

    if base_capacity is None:
        return pyunits.convert(
            reference_cost * new_capacity,
            to_units=to_units,
        )

    scaling_exponent = getattr(blk, f"{item}_scaling_exponent")

    capacity_ratio = (
        pyunits.convert(new_capacity, to_units=pyunits.get_units(base_capacity))
        / base_capacity
    )

    return pyunits.convert(
        reference_cost * capacity_ratio**scaling_exponent, to_units=to_units
    )


def _pump_capital_cost(p, num_pumps, flow_vol, to_units):
    """
    Capital cost of identical pumps. Zero if no flow is given.
    """
    if flow_vol is None:
        return 0 * to_units
    else:
        return num_pumps * _scaled_cost(p, "pump", flow_vol, to_units)


def _pump_shaft_power(p, num_pumps, flow_vol, pressure_drop):
    """Shaft power of identical pumps. Zero if flow or head is missing"""

    if flow_vol is None or pressure_drop is None:
        return 0 * pyunits.kW
    else:
        return pyunits.convert(
            num_pumps * (flow_vol * pressure_drop) / p.pump_efficiency,
            to_units=pyunits.kW,
        )


@declare_process_block_class("RedoxElectrodialysisCosting")
class RedoxElectrodialysisCostingData(FlowsheetCostingBlockData):
    """Costing package for Redox-ED equipment and annual operating costs."""

    custom_REE_plant_currency_units()

    def build_global_params(self):
        """Define base currency, annual cost period, and equipment cost parameters."""
        self.base_currency = pyunits.USD_May_2026

        self.base_period = pyunits.year

        # AEM: https://www.fuelcellearth.com/fuel-cell-products/piperion-anion-exchange-membrane-20-microns-self-supporting/
        _add_scalable_cost_params(
            self,
            "aem",
            reference_cost=900.62,
            reference_cost_units=pyunits.USD_May_2026 / pyunits.m**2,
            base_capacity_units=pyunits.m**2,
        )

        # CEM: Seepana, M.M., Pandey, J. and Shukla, A., 2017. Design and synthesis of highly stable poly
        # (tetrafluoroethylene)-zirconium phosphate (PTFE-ZrP) ion-exchange membrane for vanadium redox flow battery (VRFB).
        # Ionics, 23(6), pp.1471-1480.
        _add_scalable_cost_params(
            self,
            "cem",
            reference_cost=650,
            reference_cost_units=pyunits.USD_2021 / pyunits.m**2,
            base_capacity_units=pyunits.m**2,
        )

        # Spacer: Wright, Natasha C. "Design of spiral-wound electrodialysis modules."
        # Desalination 458 (2019): 54-65.
        _add_scalable_cost_params(
            self,
            "spacer",
            reference_cost=10,
            reference_cost_units=pyunits.USD_2019 / pyunits.m**2,
            base_capacity_units=pyunits.m**2,
        )

        # Electrode: https://watertap.readthedocs.io/en/stable/technical_reference/costing/electrodialysis.html
        _add_scalable_cost_params(
            self,
            "electrode",
            reference_cost=2100,
            reference_cost_units=pyunits.USD_2018 / pyunits.m**2,
            base_capacity_units=pyunits.m**2,
        )

        # Current collector: Hugo, Yohanes Antonius, et al.
        # "Techno-economic analysis of a kilo-watt scale hydrogen-bromine flow battery system for sustainable energy storage."
        # Processes 8.11 (2020): 1492.
        _add_scalable_cost_params(
            self,
            "current_collector",
            reference_cost=125,
            reference_cost_units=pyunits.USD_2020 / pyunits.m**2,
            base_capacity_units=pyunits.m**2,
        )

        # Rectifier: Mongird et al. 2020, PNNL/DOE DOE/PA-0204, Table 4
        _add_scalable_cost_params(
            self,
            "rectifier",
            reference_cost=73,
            reference_cost_units=pyunits.USD_2020 / pyunits.kW,
            base_capacity_units=pyunits.kW,
        )

        _add_scalable_cost_params(
            self,
            "pump",
            reference_cost=21757.00,
            reference_cost_units=pyunits.USD_2016,
            base_capacity_units=pyunits.gal / pyunits.min,
            base_capacity=70.0,
            scaling_exponent=0.3814,
        )

        self.redox_channel_hardware_factor = Param(
            initialize=0.5,
            mutable=True,
            units=pyunits.dimensionless,
            doc="Redox channel hardware (frames, gaskets and other items in the redox sides) "
            "cost, as a fraction of the electrode's cost",
        )
        self.cell_pair_hardware_factor = Param(
            initialize=0.5,
            mutable=True,
            units=pyunits.dimensionless,
            doc="cost of gaskets, frames, and other auxiliary components for "
            "the diluate/concentrate channels as a fraction of membrane and spacer costs.",
        )
        self.factor_membrane_replacement = Param(
            initialize=0.2,
            mutable=True,
            units=pyunits.year**-1,
            doc="Fraction of installed membrane (AEM and CEM) value replaced per year",
        )
        self.factor_electrode_replacement = Param(
            initialize=0.2,
            mutable=True,
            units=pyunits.year**-1,
            doc="Fraction of installed electrode value replaced per year",
        )
        self.rectifier_efficiency = Param(
            initialize=0.95,
            mutable=True,
            units=pyunits.dimensionless,
            doc="AC-to-DC rectifier efficiency",
        )
        self.pump_efficiency = Param(
            initialize=0.7,
            mutable=True,
            units=pyunits.dimensionless,
            doc="Combined pump and motor efficiency. Converts hydraulic "
            "power into shaft power",
        )
        self.annual_operating_hours = Param(
            initialize=8000,
            mutable=True,
            units=pyunits.hr / pyunits.year,
            doc="Hours the stack runs per year",
        )
        self.factor_maintenance = Param(
            initialize=0.02,
            mutable=True,
            units=pyunits.year**-1,
            doc="Annual maintenance cost as a fraction of equipment cost."
            "This excludes membranes and electrodes since they are replaced separately",
        )
        self.operator_hours = Param(
            initialize=2000,
            mutable=True,
            units=pyunits.hr / pyunits.year,
            doc="Annual operator hours that is attributed to the redox-ED unit."
            "Assumed a quarter of an operator's attention all through the year.",
        )
        self.factor_maintenance_labor_chemical = Param(
            initialize=0.03,
            domain=NonNegativeReals,
            doc="Maintenance-labor-chemical factor [fraction of investment cost/year]",
            units=pyunits.year**-1,
        )
        self.factor_electrolyte_replacement = Param(
            initialize=2,
            mutable=True,
            units=pyunits.year**-1,
            doc="Electrolyte inventory replacements per year",
        )
        self.num_redox_pumps = Param(
            initialize=1,
            mutable=True,
            units=pyunits.dimensionless,
            doc="Number of redox electrolyte circulation pumps",
        )
        self.num_process_pumps = Param(
            initialize=2,
            mutable=True,
            units=pyunits.dimensionless,
            doc="Number of process-stream pumps (one dilute, one concentrate)",
        )

    @staticmethod
    def cost_redox_electrodialysis(
        blk,
        has_rectifier=True,
        resource_prices=None,
        redox_circulation_flow_vol=None,
        redox_circulation_pressure_drop=None,
        process_flow_vol=None,
        process_pressure_drop=None,
        num_aem=1,
        num_cem=2,
        FerroCN_charge_mass=None,
        FerriCN_charge_mass=None,
        edta_charge_mass=None,
    ):
        """
        Costing method for the Redox-ED unit.

        The unit model must provide ``cell_width``, ``cell_length`` and
        ``power_electrical`` (direct current load of the stack).

        Args:
            blk: A unit-level costing block where costing variables and
                constraints can be added to.
            has_rectifier: if True (default), include a rectifier capital cost.
                Rectifier converts AC to DC.
            resource_prices: dict of prices that override or extend ``load_default_resource_prices()``.
            redox_circulation_flow_vol: volumetric flow per redox circulation pump.
                If None, no redox pump is costed.
            redox_circulation_pressure_drop: pressure drop around the redox loop.
                If None, the redox pump has a capital cost but no operating cost.
            process_flow_vol: volumetric flow per diluate/concentrate pump.
                If None, no process pump is costed.
            process_pressure_drop: pressure drop across the diluate/concentrate channels.
                If None, the process pumps have a capital cost but no operating cost.
            num_aem: number of anion exchange membranes in the stack
            num_cem: number of cation exchange membranes in the stack.
            FerroCN_charge_mass: mass of Ferrocyanide ([Fe(CN)_6]^4-) in the initial electrolyte charge.
                Specifying this quantity requires specifying the price in ``resource_prices``.
            FerriCN_charge_mass: mass of Ferricyanide ([Fe(CN)_6]^3-) in the initial electrolyte charge.
                Specifying this quantity requires specifying the price in ``resource_prices``.
            edta_charge_mass: mass of edta in the initial electrolyte charge.
                Specifying this quantity requires specifying the price in ``resource_prices``.
        """

        p = blk.costing_package

        redoxED_resource_prices = load_default_resource_prices()
        if resource_prices is not None:
            redoxED_resource_prices.update(resource_prices)

        base_currency = p.base_currency
        base_period = p.base_period

        @blk.Expression(doc="Total area of all anion exchange membranes")
        def aem_area(b):
            return num_aem * b.unit_model.cell_width * b.unit_model.cell_length

        @blk.Expression(doc="Total area of all cation exchange membranes")
        def cem_area(b):
            return num_cem * b.unit_model.cell_width * b.unit_model.cell_length

        @blk.Expression(doc="Total electrode area (cathode + anode)")
        def electrode_area(b):
            return 2 * b.unit_model.cell_width * b.unit_model.cell_length

        @blk.Expression(doc="Cost of all anion exchange membranes")
        def aem_cost(b):
            return _scaled_cost(p, "aem", b.aem_area, base_currency)

        @blk.Expression(doc="Cost of all cation exchange membranes")
        def cem_cost(b):
            return _scaled_cost(p, "cem", b.cem_area, base_currency)

        @blk.Expression(doc="Total active area of diluate/concentrate pair spacers")
        def spacer_area(b):
            return (
                2
                * smooth_min(num_aem, num_cem, eps=1e-4)
                * b.unit_model.cell_width
                * b.unit_model.cell_length
            )

        @blk.Expression(doc="Cost of diluate/concentrate spacers")
        def spacer_cost(b):
            return _scaled_cost(p, "spacer", b.spacer_area, base_currency)

        @blk.Expression(
            doc="This includes gaskets, frames, and other auxiliary"
            "items for the diluate/concentrate channels"
        )
        def cell_pair_hardware_cost(b):
            return p.cell_pair_hardware_factor * (
                b.aem_cost + b.cem_cost + b.spacer_cost
            )

        @blk.Expression(doc="Cost of electrode")
        def electrode_cost(b):
            return _scaled_cost(p, "electrode", b.electrode_area, base_currency)

        @blk.Expression(doc="Cost of the two current collectors")
        def current_collector_cost(b):
            return _scaled_cost(
                p,
                "current_collector",
                b.electrode_area,
                base_currency,
            )

        @blk.Expression(
            doc="This includes gaskets, frames, and other auxiliary"
            "items for both anode and cathode redox channels"
        )
        def redox_channel_hardware_cost(b):
            return p.redox_channel_hardware_factor * b.electrode_cost

        @blk.Expression(doc="Cost of the rectifier (AC to DC converter)")
        def rectifier_cost(b):
            if not has_rectifier:
                return 0 * base_currency
            else:
                return _scaled_cost(
                    p, "rectifier", b.unit_model.power_electrical, base_currency
                )

        @blk.Expression(doc="Capital cost of the redox circulation and process pumps")
        def pump_cost(b):
            return _pump_capital_cost(
                p, p.num_redox_pumps, redox_circulation_flow_vol, base_currency
            ) + _pump_capital_cost(
                p, p.num_process_pumps, process_flow_vol, base_currency
            )

        @blk.Expression(doc="Shaft power of the redox circulation and process pumps")
        def pump_power(b):
            return _pump_shaft_power(
                p,
                p.num_redox_pumps,
                redox_circulation_flow_vol,
                redox_circulation_pressure_drop,
            ) + _pump_shaft_power(
                p, p.num_process_pumps, process_flow_vol, process_pressure_drop
            )

        @blk.Expression(doc="Cost of the initial FerroCN charge")
        def FerroCN_charge_cost(b):
            if FerroCN_charge_mass is None:
                return 0 * base_currency
            else:
                return pyunits.convert(
                    _redox_resource_price(
                        redoxED_resource_prices, "FerroCN", "FerroCN_charge_mass"
                    )
                    * FerroCN_charge_mass,
                    to_units=base_currency,
                )

        @blk.Expression(doc="Cost of the initial FerriCN charge")
        def FerriCN_charge_cost(b):
            if FerriCN_charge_mass is None:
                return 0 * base_currency
            else:
                return pyunits.convert(
                    _redox_resource_price(
                        redoxED_resource_prices, "FerriCN", "FerriCN_charge_mass"
                    )
                    * FerriCN_charge_mass,
                    to_units=base_currency,
                )

        @blk.Expression(doc="Cost of the initial EDTA charge")
        def edta_charge_cost(b):
            if edta_charge_mass is None:
                return 0 * base_currency
            else:
                return pyunits.convert(
                    _redox_resource_price(
                        redoxED_resource_prices, "edta", "edta_charge_mass"
                    )
                    * edta_charge_mass,
                    to_units=base_currency,
                )

        @blk.Expression(doc="cost of the initial redox electrolyte charge")
        def electrolyte_charge_cost(b):
            return b.FerroCN_charge_cost + b.FerriCN_charge_cost + b.edta_charge_cost

        blk.capital_cost = Var(
            initialize=1e5,
            within=NonNegativeReals,
            units=base_currency,
            doc="Equipment cost of the Redox-ED stack unit.",
        )

        @blk.Constraint()
        def capital_cost_constraint(b):
            return b.capital_cost == (
                b.aem_cost
                + b.cem_cost
                + b.spacer_cost
                + b.cell_pair_hardware_cost
                + b.electrode_cost
                + b.current_collector_cost
                + b.redox_channel_hardware_cost
                + b.rectifier_cost
                + b.pump_cost
                + b.electrolyte_charge_cost
            )

        @blk.Expression(doc="Annual membrane replacement cost")
        def membrane_replacement_cost(b):
            return pyunits.convert(
                p.factor_membrane_replacement * (b.aem_cost + b.cem_cost),
                to_units=base_currency / base_period,
            )

        @blk.Expression(doc="Annual electrode replacement cost")
        def electrode_replacement_cost(b):
            return pyunits.convert(
                p.factor_electrode_replacement * b.electrode_cost,
                to_units=base_currency / base_period,
            )

        @blk.Expression(
            doc="Annual maintenance, labor and other chemical cost. "
            "This excludes membranes and electrodes since they are replaced separately"
        )
        def maintenance_labor_chemical_cost(b):
            return pyunits.convert(
                p.factor_maintenance_labor_chemical
                * (b.capital_cost - b.aem_cost - b.cem_cost - b.electrode_cost),
                to_units=base_currency / base_period,
            )

        blk.fixed_operating_cost = Var(
            initialize=1e4,
            within=NonNegativeReals,
            bounds=(0, None),
            units=base_currency / base_period,
            doc="Annual membrane and electrode replacement cost, "
            "maintenance and labor cost.",
        )

        @blk.Constraint()
        def fixed_operating_cost_constraint(b):
            return b.fixed_operating_cost == (
                b.membrane_replacement_cost
                + b.electrode_replacement_cost
                + b.maintenance_labor_chemical_cost
            )

        @blk.Expression(doc="Annual electrolyte makeup and replacement cost")
        def electrolyte_replacement_cost(b):
            return pyunits.convert(
                p.factor_electrolyte_replacement * b.electrolyte_charge_cost,
                to_units=base_currency / base_period,
            )

        @blk.Expression(
            doc="Power purchase to run the stack. "
            "If stack has a rectifier, the loss due to the rectifier is considered."
        )
        def stack_power(b):
            if not has_rectifier:
                return b.unit_model.power_electrical
            else:
                return b.unit_model.power_electrical / p.rectifier_efficiency

        @blk.Expression(doc="Annual stack electricity cost")
        def stack_electricity_cost(b):
            return pyunits.convert(
                redoxED_resource_prices["power"]
                * b.stack_power
                * p.annual_operating_hours,
                to_units=base_currency / base_period,
            )

        @blk.Expression(doc="Annual redox circulation pumping electricity cost")
        def pump_operating_cost(b):
            return pyunits.convert(
                redoxED_resource_prices["power"]
                * b.pump_power
                * p.annual_operating_hours,
                to_units=base_currency / base_period,
            )

        blk.variable_operating_cost = Var(
            initialize=1e4,
            within=NonNegativeReals,
            bounds=(0, None),
            units=base_currency / base_period,
            doc="Annual electricity (stack and pumps) and electrolyte replacement cost",
        )

        @blk.Constraint()
        def variable_operating_cost_constraint(b):
            return b.variable_operating_cost == (
                b.stack_electricity_cost
                + b.pump_operating_cost
                + b.electrolyte_replacement_cost
            )
