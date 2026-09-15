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
    base_capacity_units,
    base_capacity=None,
    scaling_exponent=1.0,
):
    """
    This adds the scalable parameters needed by the cost items for the economic of scales approach.

    <item>_reference_cost - price at the reference size
    <item>_base_capacity - the capacity the reference cost was quoted at.
    <item>_exponent - cost-scaling exponent (default: 1.0 = linear)


    Args:
        blk: A costing block where costing variables and constraints can be added to.
        item: prefix for the parameter names, e.g. "aem"
        reference_cost: default value for <item>_reference_cost
        reference_cost_units: unit for <item>_capital_cost, e.g. USD_May_2026/m**2
        base_capacity_units: unit for <item>_reference_size, e.g. m**2

        base_capacity: If <item>_capital_cost is a quote for a specific size.
        scaling_exponent: default is 1.0 (linear scaling)
    """

    setattr(
        blk,
        f"{item}_reference_cost",
        Param(
            mutable=True,
            initialize=reference_cost,
            units=reference_cost_units,
            doc=f"{item} capital cost",
        ),
    )

    if base_capacity is not None:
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
        key: the price to look up e.g. "iron_ii"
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
    else:
        return prices[key]


def _scaled_cost(blk, item, new_capacity, to_units):
    """
    Calculate the cost of a scalable item added by "_add_scalable_cost_params":

        estimated_cost = reference_cost * (new_capacity/base_capacity)**cost_exponent
    """

    reference_cost = getattr(blk, f"{item}_reference_cost")
    base_capacity = getattr(blk, f"{item}_base_capacity", None)
    scaling_exponent = getattr(blk, f"{item}_scaling_exponent")

    if base_capacity is None:
        if value(scaling_exponent) != 1:
            raise ConfigurationError(
                f"{item}: base_capacity must be specified "
                "when scaling_exponent is not 1."
            )
        return pyunits.convert(
            reference_cost * new_capacity,
            to_units=to_units,
        )

    scale_factor = (new_capacity / base_capacity) ** scaling_exponent

    try:

        return pyunits.convert(
            reference_cost * scale_factor,
            to_units=to_units,
        )
    except InconsistentUnitsError:
        return pyunits.convert(
            reference_cost * base_capacity * scale_factor, to_units=to_units
        )


@declare_process_block_class("RedoxElectrodialysisCosting")
class RedoxElectroldialysisCostingData(FlowsheetCostingBlockData):
    """Costing package for Redox-ED equipment and annual operating costs."""

    custom_REE_plant_currency_units()

    def build_global_params(self):
        """Define base currency, annual cost period, and equipment cost parameters."""
        self.base_currency = pyunits.USD_May_2026

        self.base_period = pyunits.year

        _add_scalable_cost_params(
            self,
            "aem",
            reference_cost=900.62,
            reference_cost_units=pyunits.USD_May_2026 / pyunits.m**2,
            base_capacity_units=pyunits.m**2,
        )
        _add_scalable_cost_params(
            self,
            "cem",
            reference_cost=650,
            reference_cost_units=pyunits.USD_2021 / pyunits.m**2,
            base_capacity_units=pyunits.m**2,
        )
        _add_scalable_cost_params(
            self,
            "electrode",
            reference_cost=2100,
            reference_cost_units=pyunits.USD_2018 / pyunits.m**2,
            base_capacity_units=pyunits.m**2,
        )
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

        self.redox_channel_structure_factor = Param(
            initialize=0.5,
            mutable=True,
            units=pyunits.dimensionless,
            doc="Redox channel structure cost, as a fraction of the electrode's cost",
        )
        self.diluate_concentrate_channel_structure_factor = Param(
            initialize=0.5,
            mutable=True,
            units=pyunits.dimensionless,
            doc="Diluate/concentrate channel structure cost, "
            "as a fraction of the membrane cost (one diluate and "
            "one concentrate channel per cell pair, i.e. one process channel per membrane)",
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
            doc="Combined pump and motor efficiency. Converts hydraulic power into shaft power",
        )
        self.annual_operating_hours = Param(
            initialize=8000,
            mutable=True,
            units=pyunits.hr / pyunits.year,
            doc="Hours the stack runs per year",
        )
        self.num_pumps = Param(
            initialize=2,
            mutable=True,
            units=pyunits.dimensionless,
            doc="Number of redox circulation pumps",
        )

    @staticmethod
    def cost_redox_electrodialysis(
        blk,
        has_rectifier=False,
        resource_prices=None,
        redox_circulation_flow_vol=None,
        redox_circulation_pressure_drop=None,
        num_aem=1,
        num_cem=2,
        fe2_charge_mass=None,
        fe3_charge_mass=None,
        edta_charge_mass=None,
    ):
        """
        Costing method for the Redox-ED unit.

        Args:
            blk: A unit-level costing block where costing variables and
             constraints can be added to.
            has_rectifier: include a rectifier capital cost.Rectifier converts AC to DC. Defaults to False.
            resource_prices: dict to override default resource prices (electricity, Fe2+, Fe3+, EDTA)
            from ``ree_costing_dictionaries.load_default_resource_prices()``.
            redox_circulation_flow_vol: volumetric flow through redox circulation loops.
                Assume equal volumetric flowrate for circulating electrolyte from anode
                and cathode redox channels.
            redox_circulation_pressure_drop: pressure drop around the redox circulation loops.
                if None, pump gets a capital cost but no operating cost.
            num_aem: number of anion exchange mmebranes in the stack
            num_cem: number of cation exchange membranes in the stack.
                (Note, a stack needs 2N+1 membranes e.g. num_cem=N+1m num_aem=N)
            fe2_charge_mass: mass of fe2+ in the initial electrolyte charge.
                Specifying this quantity requires specifying the price in ``resource_prices``.
            fe3_charge_mass: mass of fe3+ in the initial electrolyte charge.
                Specifying this quantity requires specifying the price in ``resource_prices``.
            edta_makeup_flow_mass: mass of edta in the initial electrolyte charge.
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

        @blk.Expression(doc="Cost of all anion exchange membranes")
        def electrode_cost(b):
            return _scaled_cost(p, "electrode", b.electrode_area, base_currency)

        @blk.Expression(
            doc="Structure cost of the cathode and anode redox channels,"
            " which house the two electrodes"
        )
        def redox_channel_cost(b):
            return p.redox_channel_structure_factor * b.electrode_cost

        @blk.Expression(
            doc="Structure cost of the diluate and concentrate channels,"
            " which sit between the membranes"
        )
        def diluate_concentrate_channel_cost(b):
            return p.diluate_concentrate_channel_structure_factor * (
                b.aem_cost + b.cem_cost
            )

        @blk.Expression(doc="Cost of the rectifier (AC to DC converter)")
        def rectifier_cost(b):
            if not has_rectifier:
                return 0 * base_currency
            else:
                return _scaled_cost(
                    p, "rectifier", b.unit_model.power_electrical, base_currency
                )

        @blk.Expression(doc="Capital cost of the two redox circulation pumps")
        def pump_cost(b):
            if redox_circulation_flow_vol is None:
                return 0 * base_currency
            else:
                return p.num_pumps * _scaled_cost(
                    p, "pump", redox_circulation_flow_vol, base_currency
                )

        @blk.Expression(doc="Cost of the initial Fe2+ charge")
        def fe2_charge_cost(b):
            if fe2_charge_mass is None:
                return 0 * base_currency
            else:
                return pyunits.convert(
                    _redox_resource_price(
                        redoxED_resource_prices, "iron_ii", "fe2_charge_mass"
                    )
                    * fe2_charge_mass,
                    to_units=base_currency,
                )

        @blk.Expression(doc="Cost of the initial Fe3+ charge")
        def fe3_charge_cost(b):
            if fe3_charge_mass is None:
                return 0 * base_currency
            else:
                return pyunits.convert(
                    _redox_resource_price(
                        redoxED_resource_prices, "iron_iii", "fe3_charge_mass"
                    )
                    * fe3_charge_mass,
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
            return b.fe2_charge_cost + b.fe3_charge_cost + b.edta_charge_cost

        # Currently excludes tanks, piping, instrumentation, feed pumps and
        # installation.
        blk.capital_cost = Var(
            initialize=1e5,
            within=NonNegativeReals,
            bounds=(0, None),
            units=base_currency,
            doc="Equipment cost of the Redox-ED stack",
        )

        @blk.Constraint()
        def capital_cost_constraint(b):
            return b.capital_cost == (
                b.aem_cost
                + b.cem_cost
                + b.electrode_cost
                + b.redox_channel_cost
                + b.diluate_concentrate_channel_cost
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

        blk.fixed_operating_cost = Var(
            initialize=1e4,
            within=NonNegativeReals,
            bounds=(0, None),
            units=base_currency / base_period,
            doc="Membrane and electrode replacement cost",
        )

        # To Do
        # Equipment replacement (e.g. tubing etc)

        @blk.Constraint()
        def fixed_operating_cost_constraint(b):
            return b.fixed_operating_cost == (
                b.membrane_replacement_cost + b.electrode_replacement_cost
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

        @blk.Expression(doc="Shaft power drawn by the two redox circulation pumps")
        def pump_power(b):
            if (
                redox_circulation_flow_vol is None
                or redox_circulation_pressure_drop is None
            ):
                return 0 * pyunits.kW
            else:
                return pyunits.convert(
                    p.num_pumps
                    * redox_circulation_flow_vol
                    * redox_circulation_pressure_drop
                    / p.pump_efficiency,
                    to_units=pyunits.kW,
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
            doc="Electricity cost for the stack and the circulation pumps",
        )

        @blk.Constraint()
        def variable_operating_cost_constraint(b):
            return b.variable_operating_cost == (
                b.stack_electricity_cost + b.pump_operating_cost
            )
