#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Steady-state incremental finishing screen. Rates are per operating hour."""

import pyomo.environ as pe
from pyomo.environ import log
from pyomo.util.calc_var_value import calculate_variable_from_constraint

from idaes.core import UnitModelBlock
from idaes.models.unit_models.heat_exchanger import HeatExchangerData

from prommis.costing.ree_costing import (
    REECosting,
    REECostingData,
    REEUnitModelCostingBlock,
)
from prommis.produced_water.costing import (
    CRF,
    DRYER_HEAT_FACTOR,
    GAS_USD_MCF,
    INDUSTRIAL_ELECTRICITY_USD_KWH,
    INPUTS,
    PRICES,
    USEFUL_HEAT_MJ_MCF,
    WATER_HEAT_CAPACITY_MJ_M3_K,
)
from prommis.produced_water.costing import WATER_LATENT_HEAT_MJ_KG as LATENT
from prommis.produced_water.costing import WATER_USD_GAL, purchase_price

HOURS = INPUTS["operating_hours"]
BASE_STEAM = 1000 * LATENT * GAS_USD_MCF / USEFUL_HEAT_MJ_MCF
COOLING_USD_GJ = 0.35
WATER_HEAT_CAPACITY_MJ_KG_K = 0.00418


def costing(
    fs,
    feed_t_y,
    dry,
    liquid,
    purge,
    recovery,
    gross_co2,
    makeup_co2,
    recycle_co2,
    hot_return,
    vapor_water,
    tc,
    th,
    pc,
    ph,
    wash_ratio=0.25,
    unit_prices=None,
):
    """Size finishing equipment and register 2023 USD accounts with PrOMMiS."""
    fs.finishing_costing = REECosting(
        CEPCI_year="2023", has_fixed_OM=True, has_variable_OM=True
    )
    plant = fs.finishing_costing
    u = pe.units
    plant.fixed_charge_factor.set_value(CRF)
    plant.tasc_toc_factor.set_value(1)
    plant.capacity_factor.set_value(HOURS / 8766)
    for role in plant.operators_per_shift:
        plant.operators_per_shift[role].set_value(int(role == "operator"))
    steam = BASE_STEAM
    feed = feed_t_y * 1000 / HOURS
    hx = fs.economizer
    exchanger = isinstance(hx, HeatExchangerData)
    if exchanger:
        # The IDAES HeatExchanger solves both liquor enthalpy balances on the
        # flashes' one-batch-per-second basis.
        batches = 1000 * fs.bicarbonation.circulation
        hx.hot_out_C = pe.Expression(
            expr=hx.hot_side.properties_out[0].temperature / u.K - 273.15
        )
        hx.recovered_MJ_h = pe.Expression(
            expr=batches * u.convert(hx.heat_duty[0] * u.s, to_units=u.MJ) / u.MJ
        )
    else:
        hx.hot_out_C = pe.Expression(expr=th - recovery * (th - tc))
        hx.recovered_MJ_h = pe.Expression(
            expr=hx.hot_feed.liquid_m3_h
            * WATER_HEAT_CAPACITY_MJ_M3_K
            * (th - hx.hot_out_C)
        )
    recovered = hx.recovered_MJ_h
    compressor_kw = (
        (recycle_co2 + makeup_co2) / 44.01 * 8.314 * 298 * log(pc / ph) / (0.70 * 3600)
    )
    wash = wash_ratio * feed / 1000
    wet_cake_water = dry * 0.105 / 0.895
    sensible = liquid * 1000 * WATER_HEAT_CAPACITY_MJ_KG_K * (th - tc)
    decomposition = gross_co2 / 44.01 * 50  # MJ/kmol CO2 released
    stripper = sensible - recovered + decomposition
    dryer = wet_cake_water * DRYER_HEAT_FACTOR * LATENT
    wash_heat = wash * 1000 * WATER_HEAT_CAPACITY_MJ_KG_K * (70 - 25)
    # Reflux condensed overhead; dryer evaporation is made up with DI water.
    hot_vapor = vapor_water
    overhead_heat = hot_vapor * LATENT
    stripper += overhead_heat
    # With 25 C utilities, mechanically chill the remaining recycle trim
    # and ambient makeup. A 3 K cooling-water approach and COP 3 are assumed.
    hx.trim_MJ_h = pe.Expression(
        expr=hot_return * WATER_HEAT_CAPACITY_MJ_M3_K * (hx.hot_out_C - tc)
    )
    trim = hx.trim_MJ_h

    def positive(x):
        return (x + (x * x + 1e-8) ** 0.5) / 2

    chilled = trim - positive(
        trim - hot_return * WATER_HEAT_CAPACITY_MJ_M3_K * positive(28 - tc)
    )
    chilled += purge * WATER_HEAT_CAPACITY_MJ_M3_K * positive(25 - tc)
    bed = liquid / 10  # m3, 10 bed volumes/h, duty + regenerating spare
    carbon = liquid / 12
    regen_m3_h = bed / 72  # one bed regenerated per 72 operating hours
    di = wash + purge + wet_cake_water / 1000 + 5 * regen_m3_h
    # Small pressure drop pumps, three transfers, 2 bar each.
    pumps = liquid * 3 * 2e5 / (3600 * 0.70 * 1000)
    equipment = []

    def unit(step, name, duty, units, ref, cost, exponent=0.6, account="", count=1):
        parent = (
            fs.hot_wash,
            fs.bicarbonation,
            fs.ix_polishing,
            fs.decarbonation,
            fs.product_handling,
        )[step - 1]
        if name == "Feed-effluent exchanger":
            parent = fs.economizer
        item = UnitModelBlock()
        parent.add_component(name.lower().replace(" ", "_").replace("-", "_"), item)
        if account:
            unit_basis = {
                "gal": u.gal,
                "hp": u.hp,
                "MBTU/hr": u.MBTU / u.hr,
                "ton/hr": u.ton / u.hr,
                "gal/min": u.gal / u.min,
            }[units]
            item.size = pe.Expression(expr=duty * unit_basis)
            item.costing = REEUnitModelCostingBlock(
                flowsheet_costing_block=plant,
                costing_method=REECostingData.get_equipment_costing,
                costing_method_arguments=dict(
                    cost_accounts=[account],
                    scaled_param=item.size,
                    n_equip=count,
                    scale_down_parallel_equip=False,
                    CEPCI_year="2023",
                ),
            )
            bec = item.costing.bare_erected_cost[account]
            calculate_variable_from_constraint(
                bec, item.costing.bare_erected_cost_eq[account]
            )
            installed = u.convert(bec * plant.Lang_factor, u.USD_2023)
        else:
            item.installed_package = pe.Expression(
                expr=count * cost * (duty / ref) ** exponent * u.USD_2023
            )
            installed = item.installed_package
        equipment.append((step, installed, bool(account)))

    unit(
        1,
        "Repulp vessel",
        (wash + feed / 2100) * 0.5 / 0.8 * 264.172,
        "gal",
        0,
        0,
        account="4.1",
    )
    unit(1, "Agitator", (wash + feed / 2100) * 0.5 / 0.7457, "hp", 0, 0, account="5.2")
    unit(1, "Hot wash heater", wash_heat / 1055.056, "MBTU/hr", 0, 0, account="4.8")
    unit(1, "Wash belt filter", feed / 907.185, "ton/hr", 0, 0, account="4.7")
    unit(1, "DI polishing skid", di, "m3/h", 10, 120000)
    unit(2, "Stainless agitated pressure vessel", liquid * 1 / 0.8, "m3", 50, 1300000)
    unit(2, "Recycle gas compressor", compressor_kw, "kW", 75, 360000)
    unit(2, "Clarifying filter", liquid / 4, "m2", 12, 160000)
    unit(2, "Transfer pump", liquid * 4.40287, "gal/min", 0, 0, account="6.3", count=3)
    unit(3, "IX column and regeneration skid", bed, "m3 resin", 5, 210000, count=2)
    unit(3, "Carbon guard", carbon, "m3 carbon", 4, 120000)
    unit(4, "Agitated crystallizer", liquid * 1.5 / 0.8, "m3", 80, 1400000)
    unit(4, "Crystallizer steam heater", stripper / 3600, "MW", 3, 450000)
    unit(4, "CO2 reflux condenser", overhead_heat / 3600, "MW", 1, 215000)
    # Countercurrent, 1 kW/(m2 K), with the Chen approximation of the LMTD.
    if exchanger:
        hx.chen_lmtd_K = pe.Expression(expr=hx.delta_temperature[0] / u.K)
        area = batches / 3600 * hx.area / u.m**2
    else:
        dt1 = th - tc - recovered / (liquid * WATER_HEAT_CAPACITY_MJ_M3_K)
        dt2 = hx.hot_out_C - tc
        hx.chen_lmtd_K = pe.Expression(expr=(dt1 * dt2 * (dt1 + dt2) / 2) ** (1 / 3))
        area = recovered / (3.6 * hx.chen_lmtd_K)
    unit(4, "Feed-effluent exchanger", area, "m2", 100, 185000)
    unit(4, "Recycle trim cooler", trim / 3600, "MW", 3, 280000)
    unit(4, "Packaged chiller", chilled / 3600 + 1e-9, "MW cooling", 1, 350000)
    unit(4, "Purge collection", purge * 4, "m3", 25, 80000)
    unit(5, "Product centrifuge", dry / 1000, "t/h dry", 2, 480000)
    unit(5, "Indirect dryer", wet_cake_water, "kg/h evaporated", 300, 640000)
    unit(5, "Air classifier mill", dry / 1000, "t/h dry", 2, 680000)
    unit(5, "Magnetic separator", dry / 1000, "t/h dry", 2, 85000)
    unit(5, "Bagging line", dry / 1000, "t/h dry", 2, 220000)

    output = dry * HOURS / 1000
    costs = {}
    for step in range(1, 6):
        costs[f"Capital step {step}"] = (
            CRF
            * sum(price / u.USD_2023 for stage, price, _ in equipment if stage == step)
            / output
        )
    resin_fill = 2 * bed * 8500
    carbon_fill = carbon * 500 * 2.50
    costs["Media first fill"] = CRF * (resin_fill + carbon_fill) / output
    utilities = {
        "Chilling": chilled / (3.6 * 3),
        "Compression": compressor_kw,
        "Transfer pumps": pumps,
        "Milling": 70 * dry / 1000,
        "Dryer fans": 12 * dry / 1000,
        "Agitation and auxiliaries": liquid * 0.6 + feed / 1000 * 5,
    }
    # Each entry carries an hourly physical demand and a price per physical unit.
    rates = {
        name: (kw * u.kWh / u.hr, INDUSTRIAL_ELECTRICITY_USD_KWH * u.USD_2023 / u.kWh)
        for name, kw in utilities.items()
    }
    for name, heat in [
        ("Wash steam", wash_heat),
        ("Stripper steam", stripper),
        ("Dryer steam", dryer),
    ]:
        rates[name] = (
            heat / (1000 * LATENT) * u.tonne / u.hr,
            steam * u.USD_2023 / u.tonne,
        )
    rates["Water and DI polishing"] = (
        di * u.m**3 / u.hr,
        (WATER_USD_GAL * 264.172 + 0.65) * u.USD_2023 / u.m**3,
    )
    cooling = overhead_heat + trim
    rates["Cooling water service"] = (
        cooling / 1000 * u.GJ / u.hr,
        COOLING_USD_GJ * u.USD_2023 / u.GJ,
    )
    prices = PRICES | (unit_prices or {})
    purchases = {
        "CO2 makeup": (makeup_co2, u.kg, 0.14),
        "Resin replacement": (2 * bed / (4 * HOURS), u.m**3, 8500),
        "GAC replacement": (carbon * 500 / HOURS, u.kg, 2.50),
        "HCl regeneration": (
            regen_m3_h * 60 / 0.31,
            u.kg,
            prices.get("HCl regeneration", purchase_price("HCl", prices)),
        ),
        "NaOH regeneration": (
            regen_m3_h * 40,
            u.kg,
            prices.get("NaOH regeneration", purchase_price("NaOH", prices)),
        ),
        "Aqueous effluent": (purge + wash + 5 * regen_m3_h, u.m**3, 2),
        "Filter media and bags": (dry / 1000, u.tonne, 12),
    }
    for name, (demand, basis, price) in purchases.items():
        rates[name] = (demand * basis / u.hr, price * u.USD_2023 / basis)
    resources = {}
    for name, (flow, _) in rates.items():
        resources[name] = pe.Expression(fs.time, rule=lambda b, t, flow=flow: flow)
        plant.add_component(name, resources[name])
    plant.build_REE_process_costs(
        resources=resources,
        resource_prices={k: v[1] for k, v in rates.items()},
        chemicals=list(purchases),
        waste=[],
        annual_revenue=0 * u.USD_2023 / u.year,
        production_rate=dry * u.kg / u.hr,
        additional_chemicals_cost=(resin_fill + carbon_fill) * u.USD_2023,
    )
    plant.other_plant_costs.unfix()
    plant.packages_eq = pe.Constraint(
        expr=plant.other_plant_costs
        == u.convert(
            sum(price for _, price, uky in equipment if not uky), plant.CEPCI_units
        )
    )
    plant.maintenance_and_material_cost_eq.set_value(
        plant.maintenance_and_material_cost == 0.0275 * plant.total_TPC / u.year
    )
    annual = u.USD_2023 / u.year

    def per_output(amount):
        return u.convert(amount, annual) / annual / output

    for name in rates:
        costs[name] = per_output(
            plant.variable_operating_costs[0, name] * plant.capacity_factor
        )
    costs["Chemical and waste overhead"] = 0.2 * sum(costs[name] for name in purchases)
    costs["Operating labor"] = per_output(plant.annual_labor_cost)
    costs["QA and administration"] = per_output(
        plant.quality_assurance_and_control_cost + plant.admin_and_support_labor_cost
    )
    costs["Maintenance"] = per_output(plant.maintenance_and_material_cost)
    costs["Property tax and insurance"] = per_output(
        plant.property_taxes_and_insurance_cost
    )
    costs["Fixed overhead"] = per_output(
        0.2 * plant.capacity_factor * plant.total_fixed_OM_cost
    )
    plant.train_usd_t = pe.Expression(
        expr=per_output(
            plant.annualized_cost / u.year
            + plant.total_fixed_OM_cost
            + plant.capacity_factor * plant.total_variable_OM_cost[0]
        )
    )
    return (
        costs,
        u.convert(plant.total_TPC, u.USD_2023) / u.USD_2023,
        (stripper + dryer + wash_heat) / (1000 * LATENT),
    )


def add_return_cooling(m, b):
    """Charge the returned bleed for cooling to the upstream utility basis."""
    fs = m.fs
    b.cool_MJ_h = pe.Expression(
        expr=b.volume * WATER_HEAT_CAPACITY_MJ_M3_K * (fs.decarbonation.th - 25)
    )
    dry_kg_h = fs.decarbonation.cake.lce_kg_h
    # USD/GJ times MJ/h per kg/h equals USD/t.
    b.cool_cost = pe.Expression(expr=COOLING_USD_GJ * b.cool_MJ_h / dry_kg_h)
    m.obj.set_value(m.obj.expr + b.cool_cost / 1000)


def external_heat_terms(m, row):
    """Return net heat supplied and consumed across both plants in MJ/h."""
    fs = m.fs
    hx = fs.economizer
    # Net utility heat across both plants. Condenser latent duty cancels hot-flash steam.
    upstream_heat = pe.value(m.case.plant_inputs["purchases"]["purchased_heat"][0])
    f = fs.finishing_costing
    supplied = (
        upstream_heat
        + row["steam_t_h"] * 1000 * LATENT
        - 1000 * pe.value(f.component("Cooling water service")[0])
    )
    primary = (
        pe.value(fs.plant_carbonation_heater.size)
        + pe.value(fs.crude_kg_h) * (1 / 0.895 - 1 / 0.995) * DRYER_HEAT_FACTOR * LATENT
    )
    delta_t = row["hot_C"] - row["cold_C"]
    net_sensible = (
        (row["circulation_m3_h"] - pe.value(hx.hot_feed.liquid_m3_h))
        * WATER_HEAT_CAPACITY_MJ_M3_K
        * delta_t
    )
    decomposition = (
        row["co2_return_kg_h"] / pe.value(fs.decarbonation.co2_capture) / 44.01 * 50
    )
    dry_heat = row["dry_product_kg_h"] * (0.105 / 0.895) * DRYER_HEAT_FACTOR * LATENT
    wash_heat = pe.value(fs.crude_kg_h) * 0.25 * WATER_HEAT_CAPACITY_MJ_KG_K * (70 - 25)
    return supplied, sum((primary, net_sensible, decomposition, dry_heat, wash_heat))
