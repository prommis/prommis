#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Nameplate equipment and purchases for the two connected lithium circuits (#477).

Model flows are per raw litre. Liquid volumes in the sizing calculations are m3/h,
masses kg/h, heat MJ/h and power kW. All equipment sees the hourly nameplate duty.
"""

import math
from functools import cache
from importlib import import_module

from pyomo.environ import (
    Block,
    Constraint,
    ConstraintList,
    Expr_if,
    Param,
    Var,
    inequality,
)
from pyomo.environ import units as u
from pyomo.environ import value

from prommis.produced_water.lithium_extraction.process import (
    costing,
    flowsheet,
    optimization,
)
from prommis.produced_water.lithium_extraction.process import (
    plant_inventory as inventory,
)
from prommis.produced_water.lithium_extraction.process import waters as brines

SETTLER_LOADING_M3_H_M2 = 1.83
THICKENER_WORKING_FT3 = 1000.0
THICKENER_RESIDENCE_H = 3.0
THICKENER_SLURRY_KG_M3 = 60.0


def thickener_dry_capacity(count):
    volume = u.convert_value(
        count * THICKENER_WORKING_FT3, from_units=u.ft**3, to_units=u.m**3
    )
    return volume * THICKENER_SLURRY_KG_M3 / THICKENER_RESIDENCE_H


def thickener_power_kw(count, volume_per_vessel_ft3):
    return count * 0.0018963 * volume_per_vessel_ft3**1.2195


@cache
def sensible_heat_mj_kg():
    from idaes.models.properties.iapws95 import htpx

    p = 101325 * u.Pa
    return (htpx(T=343.15 * u.K, P=p) - htpx(T=298.15 * u.K, P=p)) / (
        1e6 * brines.WATER_MOLAR_MASS_KG
    )


def liquor_kg(stream):
    """Li, Na, Cl and carbonate equivalents from the carbonation outlet in mol/raw L."""
    masses = {e: brines.MOLAR_MASS[e] / 1000 for e in ("Li", "Na", "Cl")}
    masses.update(
        C=(brines.MOLAR_MASS["C"] + 3 * brines.MOLAR_MASS["O"]) / 1000,
        H2O=brines.WATER_MOLAR_MASS_KG,
    )
    return sum(stream[e] * masses[e] for e in masses if e in stream)


def set_hbta_concentrator(model, bypass):
    """Apply or reverse the zero-vapor configuration without rebuilding extraction."""
    fs = model.fs
    concentration = fs.concentration
    split = concentration.split_fraction
    concentrate, recycle = (
        split[0, branch, "H2O"] for branch in ("concentrate", "recycle")
    )
    water = concentration.recycle_state[0].flow_mol_comp["H2O"]
    strip = fs.strip.aqueous_to_organic
    if model.case.installed_concentrator is None:
        model.case.installed_concentrator = (
            concentration.available_strip_water.active,
            tuple(
                (v.fixed, v.lb, v.ub, value(v))
                for v in (concentrate, recycle, water, strip)
            ),
        )
    if bypass:
        concentration.available_strip_water.deactivate()
        concentrate.fix(1.0)
        recycle.setlb(None)
        water.setlb(None)
        strip.unfix()
        return
    active, states = model.case.installed_concentrator
    if active:
        concentration.available_strip_water.activate()
    else:
        concentration.available_strip_water.deactivate()
    for v, (fixed, lo, hi, initial) in zip(
        (concentrate, recycle, water, strip), states, strict=True
    ):
        v.setlb(lo)
        v.setub(hi)
        if fixed:
            v.fix(initial)
        else:
            v.unfix()
    if hasattr(model, "rule") and "strip_aqueous_to_organic" in model.case.decisions:
        strip.unfix()


def build(model, scenario):
    fs, q = model.fs, scenario["capacity_m3_h"]
    d2 = "B" in model.case.decisions
    carbon = fs.carbonation
    annual_hours = scenario["operating_hours"]
    if q <= 0 or not 0 < annual_hours <= 8766:
        raise ValueError("Invalid plant flow or operating hours")
    eq, buys, chemicals, waste = {}, {}, [], []
    thickeners, thickener_ratings = {}, {}
    fs.plant_sizing = b = Block()
    b.capacities = ConstraintList()
    b.solvent_prices = Param(
        tuple(scenario["prices"]), initialize=scenario["prices"], mutable=True
    )
    b.purchase_prices = Param(
        tuple(scenario["purchase_prices"]),
        initialize=scenario["purchase_prices"],
        mutable=True,
    )
    power = 0
    water = 0
    basis = costing.load_screening_cost_assumptions()

    def duty(name, expression, *, lower=None):
        # An explicit material or hydraulic rate keeps common physical flows
        # from being expanded throughout the nonlinear equipment equations.
        initial = value(expression) / q
        variable = Var(
            bounds=(lower, None),
            initialize=initial if lower is None else max(initial, lower),
        )
        b.add_component(name, variable)
        b.add_component(name + "_balance", Constraint(expr=variable == expression / q))
        return q * variable

    def account(name, code, size, unit, count=1):
        eq[name] = (code, size * unit, count)

    def mix(name, flow, residence, codes):
        nonlocal power
        volume = flow * residence
        stir = basis.mixer_power_density * volume
        power += stir + costing.hydraulics(flow, 0.0)["pump_power_kw"]
        account(name + "_tank", codes[0], volume, u.m**3)
        account(name + "_agitator", codes[1], stir, u.kW)
        account(name + "_pump", codes[2], flow, u.m**3 / u.hr)

    def separate(name, flow, dry, wet, codes):
        nonlocal power
        account(name + "_settler", codes[0], flow / SETTLER_LOADING_M3_H_M2, u.m**2)
        account(name + "_press", codes[1], wet * 3 / 1000, u.m**3)
        account(name + "_conveyor", codes[2], wet, u.kg / u.hr)
        underflow = dry / THICKENER_SLURRY_KG_M3
        rating = scenario.get(name + "_thickener_rating", {})
        solids_limited = rating.get("solids_limited", value(underflow) <= value(flow))
        if solids_limited:
            slurry = underflow
            if hasattr(underflow - flow, "is_expression_type"):
                b.capacities.add(underflow <= flow)
        else:
            slurry = flow
            if hasattr(flow - underflow, "is_expression_type"):
                b.capacities.add(flow <= underflow)
        ft3 = (
            slurry
            * THICKENER_RESIDENCE_H
            * u.convert_value(1, from_units=u.m**3, to_units=u.ft**3)
        )
        specified = scenario.get(name + "_thickener_count")
        n = specified or max(1, math.ceil(value(ft3) / THICKENER_WORKING_FT3))
        lower = rating.get("lower", bool(specified and n > 1))
        if hasattr(ft3, "is_expression_type"):
            b.capacities.add(ft3 <= THICKENER_WORKING_FT3 * n)
            if lower:
                b.capacities.add(THICKENER_WORKING_FT3 * (n - 1) <= ft3)
        thickeners[name] = n
        per = ft3 / n
        power_floor = rating.get("power_floor", value(per) < 10)
        if power_floor:
            if hasattr(per, "is_expression_type"):
                b.capacities.add(per <= 10)
            per = 10.0
        elif hasattr(per, "is_expression_type"):
            b.capacities.add(per >= 10)
        power += thickener_power_kw(n, per)
        thickener_ratings[name] = dict(
            count=n, lower=lower, solids_limited=solids_limited, power_floor=power_floor
        )

    if d2:
        aq, org = q * fs.aqueous_volume, q * fs.design.organic_volume
        strip = q * fs.strip.preparation["feed_volume_l"]
        regen = q * fs.organic_recycle.regeneration_water_kg
        water += q * (
            fs.strip.preparation["fresh_dilution_water_kg"]
            + fs.cleanup.water["fresh_wash_water_kg"]
            + fs.cleanup.water["concentrator_trim_water_kg"]
        )
        strip_org = q * fs.organic_recycle.loaded_volume_l
        regen_org = strip_org - q * fs.organic_recycle.strip_entrained_volume_l
        contacts = {}
        sludge = duty("cleanup_wet_kg_h", q * 1000 * fs.cleanup.wet_sludge_kg)
        dry = sludge * (1 - model.case.process_assumptions["moisture"])
        liquor = strip + q * fs.cleanup.naoh_mol * flowsheet.MASS_KG_PER_MOL["NaOH"]
        mix("cleanup_hydroxide", liquor, 0.5, ("8.1", "8.2", "8.3"))
        liquor += q * fs.cleanup.na2co3_mol * flowsheet.MASS_KG_PER_MOL["Na2CO3"]
        mix("cleanup_carbonate", liquor, 0.5, ("8.1", "8.2", "8.3"))
        separate("cleanup", liquor, dry, sludge, ("8.6", "8.4", "8.5"))
        # The conveyor cost raises this duty to a fractional power. Bound
        # its own variable so a trial can violate the material balance
        # without evaluating the equipment cost at a negative duty.
        regeneration = duty(
            "regeneration_caustic_kg_h",
            1000
            * q
            * fs.organic_recycle.regeneration_naoh
            * flowsheet.MASS_KG_PER_MOL["NaOH"],
            lower=0.0,
        )
        account("regeneration_caustic", "8.5", regeneration, u.kg / u.hr)
        mvr_feed = q * (
            fs.cleanup.water["combined_filtrate_water_kg"]
            + liquor_kg(fs.cleanup.liquor)
        )
    else:
        a = model.case.process_assumptions
        aq = q * fs.washed_feed_l_per_raw_l
        org = aq * model.case.decisions["organic_to_aqueous_ratio"]
        strip = q * fs.strip.gross_water_kg
        reactive_scrub = scenario.get("reactive_scrub")
        scrub = (
            q * reactive_scrub["wash_l_per_raw_l"]
            if reactive_scrub
            else q * fs.scrub.acid_mol / a["scrub_hcl_mol_l"]
        )
        regen = q * fs.saponification.naoh_mol / 2
        strip_org = regen_org = org
        contacts = {
            "scrub": (reactive_scrub["stages"] if reactive_scrub else 1, scrub, org)
        }
        stock_carrier = flowsheet.HCL_MOLAR_MASS_KG * (
            1 / flowsheet.hcl_stock_fraction() - 1
        )
        trim = fs.concentration.net_water_kg - stock_carrier * fs.strip.fresh_acid_mol
        water += (
            scrub
            - q * stock_carrier * fs.scrub.acid_mol
            + regen
            - q * fs.saponification.naoh_mol * flowsheet.MASS_KG_PER_MOL["NaOH"]
            + q * Expr_if(IF=trim > 0, THEN=trim, ELSE=0.0)
        )
        if hasattr(fs, "regeneration_wash"):
            wash = fs.regeneration_wash
            wash_liquid = q * wash["H2O"] * brines.WATER_MOLAR_MASS_KG
            contacts["regeneration_wash"] = 1, wash_liquid, org
            water += wash_liquid - q * stock_carrier * wash["Cl"]
        washed = model.case.washed
        water += q * washed["wash_water_mol"] * brines.WATER_MOLAR_MASS_KG
        for reagent, step in washed["steps"].items():
            flow = step["liquor_l"] * q
            mix(
                "softening_" + reagent,
                flow,
                0.1 if reagent == "HCl" else 0.5,
                ("8.1", "8.2", "8.3"),
            )
            dry = 1000 * q * step["solids_kg"]
            if dry:
                separate(
                    "softening_" + reagent,
                    flow,
                    dry,
                    dry / (1 - washed["moisture"]),
                    ("8.6", "8.4", "8.5"),
                )
        mvr_feed = q * liquor_kg(fs.concentration.mixed_state[0].flow_mol_comp)
        mix(
            "neutralization",
            mvr_feed + q * fs.neutralization.excluded_reaction_water_kg,
            0.1,
            ("6.1", "6.2", "6.3"),
        )
    contacts.update(
        extraction=(len(fs.stages), aq, org),
        strip=(1, strip, strip_org),
        regeneration=(1, regen, regen_org),
    )
    for name, (count, aq_flow, org_flow) in contacts.items():
        h = costing.hydraulics(aq_flow, org_flow)
        code = {
            "extraction": "5",
            "strip": "6",
            "scrub": "6",
            "regeneration": "7",
            "regeneration_wash": "6",
        }[name]
        account(name + "_stage", code + ".4", h["active_volume_m3"], u.m**3, count)
        account(name + "_pump", code + ".3", h["throughput_m3_h"], u.m**3 / u.hr, count)
        power += count * (h["pump_power_kw"] + h["mixer_power_kw"])
    fill = inventory.organic_volume(contacts, org, scenario["geometry"])
    account("surge", "5.1", fill["surge"], u.m**3)
    fill_mass = {
        k: n * sum(fill.values()) for k, n in inventory.formulation(model).items()
    }
    first_fill = sum(b.solvent_prices[k] * n for k, n in fill_mass.items())

    dry = duty("product_kg_h", 1000 * q * carbon.product_mol * costing.CARBONATE_KG_MOL)
    wet, discharged = dry / 0.895, dry / 0.995
    vapor = wet - discharged
    slurry = duty(
        "carbonation_m3_h",
        q * liquor_kg(carbon.reactor.cv_aqueous.properties_in[0].flow_mol_comp),
    )
    mix("carbonation", slurry, 4.5, ("9.1", "9.3", "9.4"))
    separate("product", slurry, dry, wet, ("9.7", "9.5", "9.6"))
    account("product_bin", "3.1", discharged * 3, u.kg)
    sensible = slurry * 1000 * sensible_heat_mj_kg()
    account("carbonation_heater", "4.8", sensible, u.MJ / u.hr)
    water += (wet - dry) / 1000
    # An equal volume of fresh wash displaces the interstitial liquor back to the mother stream.
    returned = fs.mother_liquor_return
    conditioned = q * liquor_kg(returned.conditioned)
    optimize_return = model.case.process_assumptions.get(
        "optimize_mother_liquor_return", False
    )
    condition_return = (
        optimize_return
        or not returned.fraction.fixed
        or value(returned.fraction) > 0
        or hasattr(returned, "acid_liquor")
    )
    if condition_return:
        mix("mother_conditioning", conditioned, 0.1, ("6.1", "6.2", "6.3"))

    mvr_feed = duty("mvr_liquid_m3_h", mvr_feed)
    vapor_kg_h = 1000 * q * optimization.evaporated_water(fs)
    installed = 0.0 * u.USD_2023
    mvr = None
    if not d2 and not scenario.get("frozen_plant"):
        set_hbta_concentrator(model, scenario.get("concentrator_absent"))
    three_effect = None
    concentrator = scenario.get("concentration_equipment") or {}
    if concentrator.get("kind") == "three_effect":
        # This optional alternative is outside the exported Mars Hill MVR configuration.
        three_effect_evaporator = import_module(".three_effect_evaporator", __package__)

        u_values = (
            three_effect_evaporator.GEANKOPLIS_U
            if concentrator.get("low_heat_transfer")
            else three_effect_evaporator.WATERTAP_U
        )
        b.evaporator = Block()
        concentrate = fs.carbonation.mixer.concentrate_state[0].flow_mol_comp
        three_effect = three_effect_evaporator.connect(
            b.evaporator, 1000 * mvr_feed, vapor_kg_h, concentrate, u_values
        )
        areas = three_effect["body_area_m2"]
        capital = concentrator.get("capital", "watertap")
        if capital == "watertap":
            installed = (
                three_effect_evaporator.watertap_usd_m2() * sum(areas) * u.USD_2023
            )
        else:
            lo, hi = three_effect_evaporator.TURTON_AREA_M2
            for area in areas:
                b.capacities.add(inequality(lo, area, hi))
            # Keep the logarithm defined during trial evaluations. Every
            # feasible duty still uses its actual area in Turton's equation.
            installed = (
                sum(
                    three_effect_evaporator.turton_usd(
                        Expr_if(IF=area >= lo, THEN=area, ELSE=lo), capital
                    )
                    for area in areas
                )
                * u.USD_2023
            )
    elif scenario.get("concentrator_absent"):
        if d2:
            b.capacities.add(
                fs.cleanup.water["combined_filtrate_water_kg"]
                <= fs.cleanup.water["concentrate_water_kg"]
            )
    else:
        feed_mgd = (
            mvr_feed
            * u.convert_value(1, from_units=u.m**3 / u.hr, to_units=u.gallon / u.day)
            / 1e6
        )
        mvr = n, segment = scenario.get(
            "mvr_configuration"
        ) or inventory.mvr_configuration(value(feed_mgd))
        lo, hi = ((0, 0.2), (0.2, 1), (1, 5))[segment]
        b.mvr_minimum_mgd = Param(initialize=lo * n, mutable=True)
        b.mvr_maximum_mgd = Param(initialize=hi * n, mutable=True)
        b.capacities.add((b.mvr_minimum_mgd, feed_mgd, b.mvr_maximum_mgd))
        if "mvr_vapor_rating_kg_h" in scenario:
            b.mvr_vapor_limit_kg_h = Param(
                initialize=n * scenario["mvr_vapor_rating_kg_h"], mutable=True
            )
            b.capacities.add(vapor_kg_h <= b.mvr_vapor_limit_kg_h)
        quote, reference_flow, exponent = inventory.mvr_quote(n, segment)
        b.mvr_reference_cost_musd = Param(initialize=quote, mutable=True)
        if segment:
            b.mvr_reference_flow_mgd = Param(initialize=reference_flow, mutable=True)
            b.mvr_quote_exponent = Param(initialize=exponent, mutable=True)
            quote_musd = (
                b.mvr_reference_cost_musd
                * (feed_mgd / b.mvr_reference_flow_mgd) ** b.mvr_quote_exponent
            )
        else:
            quote_musd = b.mvr_reference_cost_musd
        installed = u.convert(quote_musd * 1e6 * u.USD_2009, u.USD_2023)
        power += costing.evaporation_purchases(vapor_kg_h, {"kind": "mvr"})[2]
    trains, size = scenario.get("dryer_configuration") or inventory.dryer_configuration(
        value(vapor), value(discharged)
    )
    vmax, dmax, fan, drive, purchase = inventory.DRYERS[size]
    if not scenario.get("dryer_discharge_only"):
        b.capacities.add(vapor <= trains * vmax)
    b.dryer_discharge_limit_kg_h = Param(initialize=trains * dmax, mutable=True)
    b.capacities.add(discharged <= b.dryer_discharge_limit_kg_h)
    installed += u.convert(trains * purchase * 1.5 * 2.25 * u.USD_1994, u.USD_2023)
    power += trains * (fan + drive)
    heat = sensible + vapor * (317.5 / 136.1) * costing.WATER_LATENT_HEAT_MJ_KG
    if three_effect is not None:
        heat += three_effect["heat_mj_h"][0]

    for name in fs.costing.used_flows:
        if name == "mother_conditioning_HCl31" and not condition_return:
            continue
        mass = q * getattr(fs.costing, "aggregate_flow_" + name)
        buys[name] = (mass, b.purchase_prices[name] * costing.usd_per(u.kg))
        (waste if name == "sludge" else chemicals).append(name)
    for name, loss in fs.costing.active_loss.items():
        if name in buys:
            raise ValueError(f"Duplicate active purchase {name}")
        buys[name] = (q * loss, b.solvent_prices[name] * costing.usd_per(u.kg))
        chemicals.append(name)
    if scenario.get("reactive_scrub"):
        wash = scenario["reactive_scrub"]
        buys["scrub_LiCl"] = (
            1000 * q * wash["licl_mol_per_raw_l"] * wash["licl_kg_mol"] * u.kg / u.hr,
            wash["licl_usd_kg"] * costing.usd_per(u.kg),
        )
        chemicals.append("scrub_LiCl")
    energy = scenario.get("energy_factor", 1.0)
    buys["purchased_power"] = (
        power * u.kW,
        energy * costing.INDUSTRIAL_ELECTRICITY_USD_KWH * costing.usd_per(u.kWh),
    )
    heat_price = scenario.get("heat_price_usd_mj", costing.USEFUL_HEAT_USD_MJ)
    buys["purchased_heat"] = (
        heat * u.MJ / u.hr,
        energy * heat_price * costing.usd_per(u.MJ),
    )
    buys["purchased_water"] = (water * u.m**3 / u.hr, 0.00386 * costing.usd_per(u.gal))
    return dict(
        equipment=eq,
        product_thickener_count=thickeners["product"],
        thickener_ratings=thickener_ratings,
        purchases=buys,
        chemicals=chemicals,
        waste=waste,
        dry_kg_h=dry,
        operating_hours=annual_hours,
        crf=scenario["crf"],
        staff_per_shift=scenario["staff_per_shift"],
        concentration_equipment=concentrator,
        capital_factor=scenario.get("capital_factor", 1.0),
        first_fill_usd=first_fill,
        installed_packages=installed,
        fill_mass_kg=fill_mass,
        fill_volume_m3=fill,
        three_effect=three_effect,
        mvr_configuration=mvr,
        dryer_configuration=(trains, size),
        mvr_feed_m3_h=mvr_feed,
        mvr_vapor_kg_h=vapor_kg_h,
        # max(0, net water) is 1-Lipschitz, including at the trim/vapor changeover.
        mvr_vapor_bound_basis_kg_h=(
            1000
            * q
            * (
                fs.cleanup.water["combined_filtrate_water_kg"]
                - fs.cleanup.water["concentrate_water_kg"]
            )
            if d2
            else None
        ),
    )
