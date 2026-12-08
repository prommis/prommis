#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Nameplate equipment and purchases for the Mars Hill lithium circuit.

Model flows are per raw litre. Liquid volumes in the sizing calculations are m3/h,
masses kg/h, heat MJ/h and power kW. All equipment sees the hourly nameplate duty.
"""

import math
from functools import cache

from pyomo.environ import Block, Constraint, ConstraintList, Param, Var
from pyomo.environ import units as u
from pyomo.environ import value

from prommis.produced_water.extraction import d2ehdtpa_buphen_accounts as d2
from prommis.produced_water.process import cleanup_and_evaporation, costing
from prommis.produced_water.process import design as flowsheet
from prommis.produced_water.process import waters as brines
from prommis.produced_water.process.costing import load_screening_cost_assumptions

SETTLER_LOADING_M3_H_M2 = 1.83
THICKENER_WORKING_FT3 = 1000.0
THICKENER_RESIDENCE_H = 3.0
THICKENER_SLURRY_KG_M3 = 60.0


def thickener_volume_ft3(slurry_m3_h):
    """Working volume at the common thickener residence time."""
    return (
        slurry_m3_h
        * THICKENER_RESIDENCE_H
        * u.convert_value(1, from_units=u.m**3, to_units=u.ft**3)
    )


def thickener_count(dry_solids_kg_h):
    """Count the installed vessels when dry solids set the slurry duty."""
    volume = thickener_volume_ft3(dry_solids_kg_h / THICKENER_SLURRY_KG_M3)
    return max(1, math.ceil(volume / THICKENER_WORKING_FT3))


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


def build(model, scenario):
    fs, q = model.fs, scenario["capacity_m3_h"]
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
    basis = load_screening_cost_assumptions()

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
        ft3 = thickener_volume_ft3(slurry)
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
    liquor = strip + q * fs.cleanup.naoh_mol * flowsheet.MASS_KG_PER_MOL["NaOH"]
    mix("cleanup_hydroxide", liquor, 0.5, ("8.1", "8.2", "8.3"))
    liquor += q * fs.cleanup.na2co3_mol * flowsheet.MASS_KG_PER_MOL["Na2CO3"]
    mix("cleanup_carbonate", liquor, 0.5, ("8.1", "8.2", "8.3"))
    if any(e in fs.strip.metals for e in cleanup_and_evaporation.HARDNESS):
        sludge = duty("cleanup_wet_kg_h", q * 1000 * fs.cleanup.wet_sludge_kg)
        dry = sludge * (1 - model.case.process_assumptions["moisture"])
        separate("cleanup", liquor, dry, sludge, ("8.6", "8.4", "8.5"))
    # The conveyor cost raises this duty to a fractional power. Bound
    # its own variable so a trial can violate the material balance
    # without evaluating the equipment cost derivative at zero or below.
    regeneration = duty(
        "regeneration_caustic_kg_h",
        1000
        * q
        * fs.organic_recycle.regeneration_naoh
        * flowsheet.MASS_KG_PER_MOL["NaOH"],
        lower=1e-6,
    )
    account("regeneration_caustic", "8.5", regeneration, u.kg / u.hr)
    mvr_feed = q * (
        fs.cleanup.water["combined_filtrate_water_kg"] + liquor_kg(fs.cleanup.liquor)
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
            "regeneration": "7",
        }[name]
        account(name + "_stage", code + ".4", h["active_volume_m3"], u.m**3, count)
        account(name + "_pump", code + ".3", h["throughput_m3_h"], u.m**3 / u.hr, count)
        power += count * (h["pump_power_kw"] + h["mixer_power_kw"])
    fill = organic_volume(contacts, org, scenario["geometry"])
    account("surge", "5.1", fill["surge"], u.m**3)
    fill_mass = {k: n * sum(fill.values()) for k, n in formulation(model).items()}
    first_fill = sum(b.solvent_prices[k] * n for k, n in fill_mass.items())

    dry = duty("product_kg_h", 1000 * q * carbon.product_mol * costing.CARBONATE_KG_MOL)
    wet, discharged = dry / 0.895, dry / 0.995
    vapor = wet - discharged
    slurry = duty(
        "carbonation_m3_h",
        q * liquor_kg(carbon.mixer.mixed_state[0].flow_mol_comp),
    )
    mix("carbonation", slurry, 4.5, ("9.1", "9.3", "9.4"))
    separate("product", slurry, dry, wet, ("9.7", "9.5", "9.6"))
    account("product_bin", "3.1", discharged * 3, u.kg)
    sensible = slurry * 1000 * sensible_heat_mj_kg()
    account("carbonation_heater", "4.8", sensible, u.MJ / u.hr)
    water += (wet - dry) / 1000
    # An equal volume of fresh wash displaces the interstitial liquor back to the mother stream.
    returned = fs.mother_liquor_return
    conditioned = q * liquor_kg(returned.conditioning_load)
    optimize_return = model.case.process_assumptions.get(
        "optimize_mother_liquor_return", False
    )
    condition_return = (
        optimize_return or not returned.fraction.fixed or value(returned.fraction) > 0
    )
    if condition_return:
        mix("mother_conditioning", conditioned, 0.1, ("6.1", "6.2", "6.3"))

    mvr_feed = duty("mvr_liquid_m3_h", mvr_feed)
    vapor_kg_h = 1000 * q * fs.cleanup.water["concentrator_vapor_kg"]
    concentrator = scenario["concentration_equipment"]
    feed_mgd = (
        mvr_feed
        * u.convert_value(1, from_units=u.m**3 / u.hr, to_units=u.gallon / u.day)
        / 1e6
    )
    mvr = n, segment = scenario.get("mvr_configuration") or mvr_configuration(
        value(feed_mgd)
    )
    lo, hi = ((0, 0.2), (0.2, 1), (1, 5))[segment]
    b.mvr_minimum_mgd = Param(initialize=lo * n, mutable=True)
    b.mvr_maximum_mgd = Param(initialize=hi * n, mutable=True)
    b.capacities.add((b.mvr_minimum_mgd, feed_mgd, b.mvr_maximum_mgd))
    if "mvr_vapor_rating_kg_h" in scenario:
        b.mvr_vapor_limit_kg_h = Param(
            initialize=n * scenario["mvr_vapor_rating_kg_h"], mutable=True
        )
        b.capacities.add(vapor_kg_h <= b.mvr_vapor_limit_kg_h)
    quote, reference_flow, exponent = mvr_quote(n, segment)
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
    power += costing.mvr_power_kw(vapor_kg_h)
    trains, size = scenario.get("dryer_configuration") or dryer_configuration(
        value(vapor), value(discharged)
    )
    vmax, dmax, fan, drive, purchase = DRYERS[size]
    if not scenario.get("dryer_discharge_only"):
        b.capacities.add(vapor <= trains * vmax)
    b.dryer_discharge_limit_kg_h = Param(initialize=trains * dmax, mutable=True)
    b.capacities.add(discharged <= b.dryer_discharge_limit_kg_h)
    installed += u.convert(trains * purchase * 1.5 * 2.25 * u.USD_1994, u.USD_2023)
    power += trains * (fan + drive)
    heat = sensible + vapor * (317.5 / 136.1) * costing.WATER_LATENT_HEAT_MJ_KG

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
        three_effect=None,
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
        ),
    )


# --- Plant inventory and packaged equipment ---


# Taylor & Jansen organic bed range and Laitala conventional storage-tank residence (p. 242).
GEOMETRY = {"low": (0.15, 0.50), "central": (0.225, 0.75), "high": (0.30, 1.0)}
# Swenson, Perry table 12-18: evaporation and discharge kg/h, fan and drive kW, 1994 FOB USD.
DRYERS = (
    (136.1, 408, 3.7, 2.2, 158000),
    (181.4, 522, 3.7, 5.6, 168466),
    (226.8, 685, 5.6, 5.6, 173066),
    (317.5, 953, 7.5, 7.5, 204400),
    (408.2, 1270, 11.2, 14.9, 241066),
    (544.3, 1633, 18.6, 18.6, 298933),
    (861.8, 2586, 22.4, 37.3, 393333),
)
# USBR table 2.9, US Mgal/day of liquid feed and installed million USD.
MVR_PACKAGES = ((0.2, 5.280), (1.0, 17.698), (5.0, 51.196))


def dryer_configuration(evaporation_kg_h, discharge_kg_h):
    """Least purchase cost for identical parallel machines satisfying both duties."""
    if min(evaporation_kg_h, discharge_kg_h) < 0:
        raise ValueError("Negative dryer throughput")
    choices = []
    for i, (vapor, solids, _, _, cost) in enumerate(DRYERS):
        count = math.ceil(max(evaporation_kg_h / vapor, discharge_kg_h / solids))
        choices.append((count * cost, count, i))
    _, trains, size = min(choices)
    return trains, size


def mvr_configuration(feed_mgd):
    if feed_mgd <= 0:
        raise ValueError("MVR sizing requires a positive liquid feed")
    trains = math.ceil(feed_mgd / MVR_PACKAGES[-1][0])
    flow = feed_mgd / trains
    return trains, 0 if flow < 0.2 else 1 if flow <= 1 else 2


def mvr_quote(trains, segment):
    """USBR 2009 million USD, reference flow in MGD, and exponent."""
    if segment == 0:
        return trains * MVR_PACKAGES[0][1], 1.0, 0.0
    (lo, a), (hi, b) = MVR_PACKAGES[segment - 1 : segment + 1]
    return trains * a, trains * lo, math.log(b / a) / math.log(hi / lo)


def organic_volume(contacts, organic_m3_h, geometry):
    """Working cubic metres by contact and surge; contacts map name to (count, aq, org) m³/h."""
    depth, residence = GEOMETRY[geometry]
    volumes = {}
    for name, (count, aq, org) in contacts.items():
        sizes = costing.hydraulics(aq, org)
        volumes[name] = count * (
            org * costing.mixing_time_h() + depth * sizes["settler_area_m2"]
        )
    volumes["surge"] = organic_m3_h * residence
    return volumes


def formulation(model):
    """kg purchased per nominal cubic metre of charged organic, including startup base."""
    fs, d = model.fs, model.case.decisions
    volume = fs.design.organic_volume
    sites = fs.parameters["sites_total_mol"] / volume
    modifiers = model.case.process_assumptions.get(
        "modifier_volume_fractions", d2.HISTORICAL_OCTANOL_FRACTIONS
    )
    masses = {
        "BuPhen": d["B"] * d2.MOLAR_MASS_KG_MOL["BuPhen"],
        "D2EHDTPA": sites * d2.MOLAR_MASS_KG_MOL["D2EHDTPA"],
        "NaOH": sites * flowsheet.MASS_KG_PER_MOL["NaOH"],
        "n_dodecane": (1 - sum(modifiers.values()))
        * fs.boundary["diluent"]
        / volume
        * d2.MOLAR_MASS_KG_MOL["dodecane"],
    }
    for species, fraction in modifiers.items():
        masses[{"octanol_1": "1_octanol", "octanol_2": "2_octanol"}[species]] = (
            fraction * d2.BASIS[species]["density_kg_L"]
        )
    return {name: 1000 * m for name, m in masses.items()}
