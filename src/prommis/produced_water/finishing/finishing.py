#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Optimize two wet reactive flashes and the five finishing operations."""

import math
import re
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

import pyomo.environ as pe
from pyomo.network import Arc
from pyomo.util.calc_var_value import calculate_variable_from_constraint

from idaes.core.util.initialization import propagate_state
from idaes.models.unit_models.flash import FlashData

from prommis.produced_water.finishing.accounts import HOURS, LATENT, costing
from prommis.produced_water.finishing.connections import (
    connect,
    finishing_flowsheet,
    outlet,
    port,
    view,
)
from prommis.produced_water.unit_models import (
    IonExchangePolisher,
    ReactiveElectrolyteFlash,
    SensibleEconomizer,
    SolidDryer,
    SolidWasher,
)

K_FIT = 0.2872902673678629
V = pe.value
u = pe.units
KG_H = u.kg / u.hr
M3_H = u.m**3 / u.hr
MOL_L = u.mol / u.L
# Ca and Mg carried with the crude cake, kg per kg LCE.
HARDNESS = {"Ca": 0.00012, "Mg": 0.00008}
# Absolute tolerances corresponding to the retained full-scale closure limits.
LOOP_ELEMENT_TOL_MOL_H = 0.01
LOOP_MASS_TOL_G_H = 0.01


def water_saturation_bar(temperature_c):
    return 10 ** (8.07131 - 1730.63 / (233.426 + temperature_c)) * 0.00133322368


def _alias(block, name, target):
    """Name ``target`` on ``block`` without declaring a second component."""
    object.__setattr__(block, name, target)


def _add_reactive_flash(fs, name, model, problem, derivatives):
    try:
        from epcsaft.examples.li_bicarbonate.model import GAS, LI, W
    except ModuleNotFoundError as exc:
        if exc.name != "epcsaft":
            raise
        raise ModuleNotFoundError(
            "Install the lithium tutorial environment (lithium_setup.md)."
        ) from exc

    unit = ReactiveElectrolyteFlash(
        problem=problem,
        model=model,
        counter_ion=LI,
        identity_component=W,
        vapor_species=(W, GAS),
        solid_species=("Li2CO3",),
        derivatives=derivatives,
    )
    fs.add_component(name, unit)
    short = "cold" if name == "bicarbonation" else "hot"
    _alias(unit, short, unit.equilibrium)
    _alias(unit, short + "_density", unit.liquid_density)
    unit.seed_properties = unit.initialize
    return unit


def default_flash_builder():
    """Return the IDAES Flash builder when Flash routes phase outlets.

    Released IDAES versions without ``phase_outlet_map`` use the reactive flash
    and the algebraic economizer instead.
    """
    if "phase_outlet_map" in FlashData.CONFIG:
        # pylint: disable-next=import-outside-toplevel
        from prommis.produced_water.native_flowsheet import add_native_flash

        return add_native_flash
    return _add_reactive_flash


def _chloride_free(model, problem):
    """Remove chloride from the EOS support, balancing its charge with carbonate."""
    # pylint: disable-next=import-error
    from epcsaft import Mixture, Parameters, equilibrium

    # pylint: disable-next=import-error
    from epcsaft.examples.li_bicarbonate.model import CL, C, W

    # pylint: disable-next=import-error
    from epcsaft.parameters import document_mapping

    ids = [j for j in model.component_ids if j != CL]
    model = Mixture(
        Parameters.from_mapping(document_mapping(model.parameters), components=ids)
    )
    feed = dict(problem.feed.values)
    feed[C] += feed.pop(CL) / 2
    ratios = dict(problem.neutral_reference.solute_molality_ratios)
    ratios[C] += ratios.pop(CL) / 2
    liquid, vapor = problem.phases
    problem = replace(
        problem,
        phases=[replace(liquid, support=ids), vapor],
        feed=equilibrium.Molalities(feed, solvent=(W,), solvent_mass_kg=1.0),
        neutral_reference=equilibrium.NeutralReference(
            solvent=W,
            solute_molality_ratios=ratios,
            standard_molality_mol_per_kg=1.0,
        ),
    )
    return model, problem


def flashes(
    fs,
    hot_pco2=None,
    derivatives="first_order",
    interaction=K_FIT,
    flash_builder=None,
    *,
    potassium=True,
    chloride=True,
):
    """Build the cold flash, IX polishing, economizer and hot flash liquor train.

    The hardness load and the hot side of the economizer stay fixed until
    ``build_model`` connects them. ``flash_builder`` defaults to
    :func:`default_flash_builder`. IDAES ``Flash`` units are joined by an IDAES
    ``HeatExchanger``, reactive flashes by a ``SensibleEconomizer``.
    """
    flash_builder = flash_builder or default_flash_builder()
    try:
        from epcsaft.examples.li_bicarbonate.model import CL, GAS, LI, NA, C, K, W
        from epcsaft.examples.li_bicarbonate.model import case as bicarbonate_case
    except ModuleNotFoundError as exc:
        if exc.name != "epcsaft":
            raise
        raise ModuleNotFoundError(
            "Install the lithium tutorial environment (lithium_setup.md)."
        ) from exc

    # Wet CO2 headspace above a condenser under pressure or mild vacuum.
    # Parameterize away from pure steam. Actual partial pressures come from VLE.
    # For a prescribed headspace, start from its requested CO2 partial
    # pressure above water saturation. VLE determines the actual partial pressure.
    excess = 0.32 if hot_pco2 is None else hot_pco2
    model, cp = bicarbonate_case(
        293.15,
        5e5,
        interaction=interaction,
        nacl=0.025,
        kcl=0.0002 if potassium else 0,
        extended_temperature=True,
    )
    _, hp = bicarbonate_case(
        363.15,
        (water_saturation_bar(90) + excess) * 1e5,
        interaction=interaction,
        nacl=0.025,
        kcl=0.0002 if potassium else 0,
        extended_temperature=True,
    )
    if not chloride:
        _, hp = _chloride_free(model, hp)
        model, cp = _chloride_free(model, cp)
    ids = model.component_ids
    cold = flash_builder(fs, "bicarbonation", model, cp, derivatives)
    fs.ix_polishing = ix = IonExchangePolisher(liquor_species=ids)
    native = isinstance(cold, FlashData)
    if not native:
        fs.economizer = hx = SensibleEconomizer(liquor_species=ids)
    hot = flash_builder(fs, "decarbonation", model, hp, derivatives)

    cold.tc = pe.Var(bounds=(15, 30), initialize=20)
    cold.pc = pe.Var(bounds=(1, 8.1), initialize=5)
    hot.th = pe.Var(bounds=(80, 95), initialize=90)
    hot.excess = pe.Var(bounds=(0.008, 0.85), initialize=excess)
    ph = water_saturation_bar(hot.th) + hot.excess
    for flash_unit, t, p in ((cold, cold.tc, cold.pc), (hot, hot.th, ph)):
        flash_unit.temperature_eq = pe.Constraint(
            expr=flash_unit.temperature == (t + 273.15) * u.K
        )
        flash_unit.pressure_eq = pe.Constraint(expr=flash_unit.pressure == p * u.bar)

    # The EOS feed basis is one cold flash batch: 1 kg water, 4 mol Li with
    # charge-balancing carbonate, 3 mol CO2 and the recycled brine salts.
    feed = cold.feed_mol_comp
    feed.fix(0)
    feed[W].fix(1 / model.parameters.molar_masses[0])
    feed[LI].fix(4.0)
    feed[GAS].fix(3.0)
    for name, i, upper, lower, start in (
        ("na", NA, 0.15, 1e-9, 0.025),
        ("cl", CL, 0.15, 1e-9, 0.015),
        ("k", K, 0.1, 1e-12, 0.0002),
    ):
        if i not in feed:
            cold.add_component(name, pe.Expression(expr=0 * u.mol))
            continue
        feed[i].unfix()
        feed[i].setlb(lower)
        feed[i].setub(upper)
        feed[i].set_value(start)
        _alias(cold, name, feed[i])
    feed[C].unfix()
    cold.carbonate_feed = pe.Constraint(
        expr=feed[C] == 2 * u.mol + (cold.na + cold.k - cold.cl) / 2
    )

    # IX trace metal removal and sodium release enter the separate steady
    # inventory of build_model, which also connects the economizer hot side.
    ix.hardness_load_kg_h.fix(0)
    port(
        cold,
        "liquor_outlet",
        volume_m3=cold.liquid_volume_m3,
        species_mol={i: cold.liquid_mol_comp[i] for i in ids},
    )
    fs.cold_filtrate = Arc(source=cold.liquor_outlet, destination=ix.inlet)
    if native:
        # pylint: disable-next=import-outside-toplevel
        from prommis.produced_water.native_flowsheet import add_native_economizer

        add_native_economizer(fs, ids)
    else:
        hx.liquid_in.fix()
        hx.conc_in.fix()
        hot.feed_volume_m3 = pe.Var(
            initialize=1e-3, domain=pe.NonNegativeReals, units=u.m**3
        )
        port(
            hot,
            "liquor_inlet",
            volume_m3=hot.feed_volume_m3,
            species_mol={i: hot.feed_mol_comp[i] for i in ids},
        )
        fs.polished_liquor = Arc(source=ix.outlet, destination=hx.cold_inlet)
        fs.preheated_liquor = Arc(source=hx.cold_outlet, destination=hot.liquor_inlet)
        fs.economizer_temperatures = pe.Constraint(
            fs.time,
            ["hot", "cold"],
            rule=lambda b, t, side: (
                hx.temperature_hot_in[t] == hot.temperature
                if side == "hot"
                else hx.temperature_cold_in[t] == cold.temperature
            ),
        )
    view(
        ix,
        "feed",
        volume_m3=ix.volume_in[0] / u.m**3,
        **{i: ix.species_mol_in[0, i] / u.mol for i in ids},
    )
    view(
        cold,
        "filtrate",
        volume_m3=cold.liquid_volume_m3 / u.m**3,
        **{i: cold.liquid_mol_comp[i] / u.mol for i in ids},
    )
    initialize_liquor(fs)

    vc = cold.liquid_volume_m3 / u.m**3
    vh = hot.liquid_volume_m3 / u.m**3
    gc, wc = (cold.vapor_mol_comp[i] / u.mol for i in (GAS, W))
    gh, wh = (hot.vapor_mol_comp[i] / u.mol for i in (GAS, W))
    cold.compression = pe.Constraint(expr=cold.pc >= ph + 0.001)
    cold.ppcold = pe.Expression(expr=cold.pc * gc / (gc + wc))
    cold.cold_pressure = pe.Constraint(expr=pe.inequality(1, cold.ppcold, 8))
    return (
        cold.liquid_mol_comp[LI] * 0.036945 / u.mol / vc,
        hot.liquid_mol_comp[LI] * 0.036945 / u.mol / vh,
        vc,
        vh,
        gh,
        wh,
        ph,
        ph * gh / (gh + wh),
    )


def initialize_liquor(fs):
    """Initialize the liquor train in flow order at the current controls and salts."""
    try:
        from epcsaft.examples.li_bicarbonate.model import C
    except ModuleNotFoundError as exc:
        if exc.name != "epcsaft":
            raise
        raise ModuleNotFoundError(
            "Install the lithium tutorial environment (lithium_setup.md)."
        ) from exc

    cold, ix, hx, hot = (
        fs.bicarbonation,
        fs.ix_polishing,
        fs.economizer,
        fs.decarbonation,
    )
    for flash in (cold, hot):
        calculate_variable_from_constraint(flash.temperature, flash.temperature_eq)
        calculate_variable_from_constraint(flash.pressure, flash.pressure_eq)
    calculate_variable_from_constraint(cold.feed_mol_comp[C], cold.carbonate_feed)
    native = isinstance(cold, FlashData)
    if not native:
        for t in fs.time:
            hx.temperature_hot_in[t].set_value(V(hot.temperature))
            hx.temperature_cold_in[t].set_value(V(cold.temperature))
    cold.seed_properties()
    propagate_state(fs.cold_filtrate)
    ix.initialize()
    if native:
        # pylint: disable-next=import-outside-toplevel
        from prommis.produced_water.native_flowsheet import initialize_native_liquor

        initialize_native_liquor(fs)
        return
    propagate_state(fs.polished_liquor)
    hx.initialize()
    propagate_state(fs.preheated_liquor)
    hot.seed_properties()


def _add_mother_return(fs, mother_liquor, hot_conc):
    """Return the hot mother liquor through the algebraic economizer."""
    cold, hx, hot = fs.bicarbonation, fs.economizer, fs.decarbonation
    outlet(
        hot,
        "mother_outlet",
        liquid_m3_h=mother_liquor.liquid_m3_h * M3_H,
        conc_mol_l={k: x * MOL_L for k, x in hot_conc.items()},
    )
    fs.mother_liquor = Arc(source=hot.mother_outlet, destination=hx.hot_inlet)
    hx.liquid_in.unfix()
    hx.conc_in.unfix()
    propagate_state(fs.mother_liquor)
    hx.initialize()
    view(
        hx,
        "hot_feed",
        liquid_m3_h=hx.liquid_in[0] / M3_H,
        **{f"{k.lower()}_mol_l": hx.conc_in[0, k] / MOL_L for k in hx.hot_components},
    )
    cooled = connect(fs, "cooled_mother", hx.hot_outlet, cold, "recycle_feed")
    return view(
        cold,
        "recycle_in",
        liquid_m3_h=cooled.liquid_m3_h[0] / M3_H,
        **{f"{k.lower()}_mol_l": cooled.conc_mol_l[0, k] / MOL_L for k in hot_conc},
    )


def build_model(
    feed_y,
    gate,
    mother,
    hot_pco2=None,
    *,
    model=None,
    derivatives="first_order",
    interaction=K_FIT,
    wash_ratio=0.25,
    displacement=0.90,
    cake_load=1.0,
    ix_slip=0.01,
    flash_builder=None,
    hardness_kg_kg=None,
    unit_prices=None,
):
    try:
        from epcsaft.examples.li_bicarbonate.model import (
            CL,
            GAS,
            LI,
            NA,
            OH,
            B,
            C,
            H,
            K,
            W,
        )
    except ModuleNotFoundError as exc:
        if exc.name != "epcsaft":
            raise
        raise ModuleNotFoundError(
            "Install the lithium tutorial environment (lithium_setup.md)."
        ) from exc

    hardness = HARDNESS | (hardness_kg_kg or {})
    if hardness.keys() != HARDNESS.keys() or any(
        not math.isfinite(n) or n < 0 for n in hardness.values()
    ):
        raise ValueError("Crude-cake hardness accepts finite nonnegative Ca and Mg")
    m = finishing_flowsheet(model)
    fs = m.fs
    c, r, vc, vh, gas, water, ph, pp = flashes(
        fs,
        hot_pco2,
        derivatives,
        interaction,
        flash_builder,
        potassium=V(mother["K"]) > 0,
        chloride=V(mother["Cl"]) > 0,
    )
    cold, ix, hx, hot = (
        fs.bicarbonation,
        fs.ix_polishing,
        fs.economizer,
        fs.decarbonation,
    )
    if hot_pco2 is not None:
        hot.fixed_headspace = pe.Constraint(expr=pp == hot_pco2)
    _alias(hx, "hx", hx.effectiveness[0])
    hot.bleed = pe.Var(bounds=(1e-6, 0.8), initialize=0.05)
    ix.divalent_slip.set_value(ix_slip)
    # Each hot-flash batch supplies aqueous mother liquor and dry crystals.
    # Equal cake wetness at wash inlet and product centrifuge.
    feed = feed_y * 1000 / HOURS
    held = 0.105 / 0.895
    fs.hot_wash = wash = SolidWasher(
        wash_ratio=wash_ratio, displacement=displacement, cake_load=cake_load
    )
    fs.product_handling = dryer = SolidDryer()
    outlet(
        fs,
        "crude_cake",
        lce_kg_h=feed * KG_H,
        mother_mol_kg={k: mother[k] * u.mol / u.kg for k in wash.ions},
    )
    fs.crude_feed = Arc(source=fs.crude_cake, destination=wash.inlet)
    propagate_state(fs.crude_feed)
    wash.initialize()
    washed = connect(fs, "washed_cake", wash.outlet, cold, "cake_feed")
    fresh = washed.lce_kg_h[0] / KG_H
    crystal = hot.solid_mol_comp["Li2CO3"] * 0.07389 / u.mol
    cake = crystal * held / 1000
    purge = (vh - cake) * hot.bleed
    dry_per_batch = crystal + cake * r
    # Express the circulation in thousands of flash batches/h for the NLP.
    cold.circulation = pe.Var(
        domain=pe.PositiveReals,
        initialize=V(fresh / (dry_per_batch + purge * r)) / 1000,
    )
    batches = 1000 * cold.circulation
    gross = batches * gas * 0.04401
    hot.co2_capture = pe.Param(initialize=0.95, mutable=True, within=pe.UnitInterval)
    outlet(hot, "gas_out", co2_kg_h=hot.co2_capture * gross * KG_H)
    gas_recycle = connect(fs, "co2_recycle", hot.gas_out, cold, "gas_feed")
    co2_return = gas_recycle.co2_kg_h[0] / KG_H

    # Cooling changes the temperature, without separation or reaction. Carry
    # the hot-liquor composition on both legs of the recycle. Concentrations
    # are mol/L on the hot volume basis, including hydrogen as water equivalents.
    def concentration(i):
        if i in hot.liquid_mol_comp:
            return hot.liquid_mol_comp[i] / u.mol / (1000 * vh)
        return 0.0

    concentrations = {
        name: concentration(key)
        for name, key in [("Li", LI), ("Na", NA), ("K", K), ("Cl", CL)]
    }
    concentrations["water_equiv"] = (
        concentration(W)
        + (concentration(B) + 3 * concentration(H) + concentration(OH)) / 2
    )
    concentrations["excess_co2"] = (
        concentration(GAS)
        + concentration(B)
        + concentration(C)
        - (concentration(LI) + concentration(NA) + concentration(K) - concentration(CL))
        / 2
    )
    mother_liquor = view(
        hot,
        "mother",
        liquid_m3_h=batches * (vh - purge - cake),
        **{f"{k.lower()}_mol_l": x for k, x in concentrations.items()},
    )
    hot_conc = {k: mother_liquor.vars[f"{k.lower()}_mol_l"] for k in concentrations}
    if isinstance(cold, FlashData):
        # pylint: disable-next=import-outside-toplevel
        from prommis.produced_water.native_flowsheet import add_native_mother_return

        recycle, returned = add_native_mother_return(fs, (vh - purge - cake) / vh)
    else:
        recycle = _add_mother_return(fs, mother_liquor, hot_conc)
        # Returned species, mol/h.
        returned = {
            k: recycle.liquid_m3_h * 1000 * recycle.vars[f"{k.lower()}_mol_l"]
            for k in concentrations
        }
    cold.li_balance = pe.Constraint(
        expr=(fresh + returned["Li"] * 0.036945) / feed == batches * vc * c / feed
    )
    cold.co2_makeup_kg_h = pe.Expression(
        expr=gross
        - co2_return
        + 0.04401
        * (batches * vh * 1000 * hot_conc["excess_co2"] - returned["excess_co2"])
    )
    cold.water_makeup_mol_h = pe.Expression(
        expr=batches * vh * 1000 * hot_conc["water_equiv"] - returned["water_equiv"]
    )
    # All overhead water is refluxed. The TEA prices replacement liquor at
    # its water-like volume and the dryer moisture at the retained cake basis.
    purge_m3_h = batches * (vh - cake) - recycle.liquid_m3_h
    makeup = cold.co2_makeup_kg_h
    # Crude-cake Ca and Mg load the IX bed, which releases two Na per divalent.
    ix.hardness_load_kg_h.unfix()
    fs.hardness_feed = pe.Constraint(
        fs.time,
        ix.divalents,
        rule=lambda b, t, j: ix.hardness_load_kg_h[t, j] == feed * hardness[j] * KG_H,
    )
    for t, j in ix.hardness_load_kg_h:
        ix.hardness_load_kg_h[t, j].set_value(V(feed) * hardness[j])
    ix.initialize()
    # Washed-cake salt from the mother liquor (mol/kg water) plus the Na
    # released during sodium-form chelation enters the recycle inventory.
    impurity = {k: washed.impurity_kg_h[0, k] / KG_H for k in wash.ions}
    impurity["Na"] += ix.sodium_release_kg_h[0] / KG_H
    for elem, ion, count, aw in [
        ("Na", NA, cold.na, 22.99),
        ("Cl", CL, cold.cl, 35.453),
        ("K", K, cold.k, 39.098),
    ]:
        if ion not in cold.feed_mol_comp:
            continue
        returned_ion = returned[elem]
        cold.add_component(
            "inventory_" + elem,
            pe.Constraint(
                expr=count / u.mol * cold.circulation
                == (impurity[elem] * 1000 / aw + returned_ion) / 1000
            ),
        )
    # Salt carried into the dryer is the hot mother-liquor concentration
    # times entrained volume, including when the liquor return is throttled.
    outlet(
        hot,
        "cake_outlet",
        crystal_kg_h=batches * crystal * KG_H,
        conc_mol_l={k: hot_conc[k] * MOL_L for k in dryer.liquor_ions},
    )
    fs.crystal_cake = Arc(source=hot.cake_outlet, destination=dryer.feed)
    fs.hardness_slip = Arc(source=ix.slip_outlet, destination=dryer.hardness_inlet)
    propagate_state(fs.crystal_cake)
    propagate_state(fs.hardness_slip)
    dryer.initialize()
    dry = dryer.product_lce_kg_h[0] / KG_H
    view(hot, "cake", lce_kg_h=dry)
    _alias(dryer, "purity", dryer.purity_constraint[0])
    for k in ("Na", "K", "Cl"):
        _alias(dryer, "limit_" + k, dryer.grade_constraint[0, k])
    pe.TransformationFactory("network.expand_arcs").apply_to(m)
    costs, installed, steam = costing(
        fs,
        feed_y,
        dry,
        batches * hot.feed_volume_m3 / u.m**3,
        purge_m3_h,
        hx.hx,
        gross,
        makeup,
        co2_return,
        recycle.liquid_m3_h,
        batches * water * 0.018015,
        cold.tc,
        hot.th,
        cold.pc,
        ph,
        wash_ratio=wash_ratio,
        unit_prices=unit_prices,
    )
    train = fs.finishing_costing.train_usd_t
    total = gate * feed / dry + train
    m.obj = pe.Objective(expr=total / 1000)

    def report(log):
        diag = {
            k: float(re.search("^" + k + r"\.*:\s+\S+\s+(\S+)", log, re.M)[1])
            for k in ["Dual infeasibility", "Constraint violation", "Complementarity"]
        }
        formulas = {
            W: (0, 0, 2, 1, 0, 0, 0, 0),
            LI: (1, 0, 0, 0, 0, 0, 0, 1),
            C: (0, 1, 0, 3, 0, 0, 0, -2),
            GAS: (0, 1, 0, 2, 0, 0, 0, 0),
            B: (0, 1, 1, 3, 0, 0, 0, -1),
            H: (0, 0, 3, 1, 0, 0, 0, 1),
            OH: (0, 0, 1, 1, 0, 0, 0, -1),
            NA: (0, 0, 0, 0, 1, 0, 0, 1),
            K: (0, 0, 0, 0, 0, 1, 0, 1),
            CL: (0, 0, 0, 0, 0, 0, 1, -1),
        }
        for side, stage in (("cold", cold), ("hot", hot)):
            net = {
                i: (
                    V(stage.liquid_mol_comp[i] - stage.feed_mol_comp[i])
                    if i in stage.liquid_mol_comp
                    else 0.0
                )
                for i in formulas
            }
            for i in (W, GAS):
                net[i] += V(stage.vapor_mol_comp[i])
            n = V(stage.solid_mol_comp["Li2CO3"])
            net[LI] += 2 * n
            net[C] += n
            diag[side + "_mol_residuals"] = {
                name: sum(net[i] * f[j] for i, f in formulas.items())
                for j, name in enumerate(
                    ("Li", "C", "H", "O", "Na", "K", "Cl", "charge")
                )
            }
        # Net species crossing the recycle-loop boundary in mol/h. Vented CO2
        # and entrained hot liquor leave before filtrate drying. Decompose the
        # measured salt load into neutral formal carbonate and chloride salts.
        drain = V((purge_m3_h + batches * cake) / vh)
        net = {
            i: drain * V(hot.liquid_mol_comp[i])
            for i in formulas
            if i in hot.liquid_mol_comp
        }
        n_solid = V(batches * crystal / 0.07389)
        net[LI] += 2 * (n_solid - V(fresh) / 0.07389)
        net[C] += n_solid - V(fresh) / 0.07389
        alk = 0.0
        for ion, name, aw in [(NA, "Na", 22.99), (K, "K", 39.098), (CL, "Cl", 35.453)]:
            n = V(impurity[name]) * 1000 / aw
            net[ion] = net.get(ion, 0.0) - n
            alk += formulas[ion][-1] * n
        net[C] -= alk / 2
        net[GAS] += V((gross - co2_return - makeup) / 0.04401)
        # DI makeup replaces the total H equivalents lost in the liquid drain.
        net[W] -= V(cold.water_makeup_mol_h)
        residuals = {
            name: sum(net[i] * f[j] for i, f in formulas.items())
            for j, name in enumerate(("Li", "C", "H", "O", "Na", "K", "Cl", "charge"))
        }
        diag["finishing_loop_mol_h"] = residuals
        diag["finishing_loop_mass_g_h"] = sum(
            residuals[k] * aw
            for k, aw in [
                ("Li", 6.94),
                ("C", 12.011),
                ("H", 1.008),
                ("O", 15.999),
                ("Na", 22.99),
                ("K", 39.098),
                ("Cl", 35.453),
            ]
        )
        diag["ipopt_iterations"] = int(
            re.search(r"Number of Iterations....:\s+(\d+)", log)[1]
        )
        diag["minimum_phase_amount_mol"] = min(
            V(sum(phase.values()))
            for stage in (cold, hot)
            for phase in (stage.liquid_mol_comp, stage.vapor_mol_comp)
        )
        diag["minimum_solid_mol"] = min(
            V(stage.solid_mol_comp["Li2CO3"]) for stage in (hot, cold)
        )
        row = dict(
            feed_t_y=feed_y,
            gate_usd_t=gate,
            cold_C=cold.tc,
            hot_C=hot.th,
            cold_total_bar=cold.pc,
            hot_total_bar=ph,
            cold_pco2_bar=cold.ppcold,
            hot_pco2_bar=pp,
            cold_g_L=c,
            hot_g_L=r,
            single_pass_pct=100 * crystal / (vc * c),
            recovery_pct=100 * dry / feed,
            circulation_m3_h=batches * vc,
            steam_t_h=steam,
            steam_GJ_t=steam * LATENT * 1000 / dry,
            co2_return_kg_h=co2_return,
            water_makeup_mol_h=cold.water_makeup_mol_h,
            co2_makeup_kg_h=makeup,
            capex_M=installed / 1e6,
            train_usd_t=train,
            purge_loss_usd_t=gate * purge_m3_h * r / dry,
            wash_loss_usd_t=gate * (feed - fresh) / dry,
            total_usd_t=total,
            purity_pct=100 * dryer.product_purity[0],
            sensible_recovery=hx.hx,
            bleed_fraction=hot.bleed,
            dry_product_kg_h=dry,
            wash_loss_kg_h=feed - fresh,
            purge_loss_kg_h=purge_m3_h * r,
            hot_recycle_m3_h=recycle.liquid_m3_h,
            hx_approach_K=(1 - hx.hx) * (hot.th - cold.tc),
            li_closure_kg_h=fresh - dry - purge_m3_h * r,
            **{k + "_ppm": dryer.impurity_ppm[0, k] for k in dryer.impurities},
        )
        return (
            {k: V(v) for k, v in row.items()},
            {k: V(v) for k, v in costs.items()},
            diag,
        )

    m.report_solution = report
    return m


def optimize(feed_y, gate, mother, hot_pco2=None):
    m = build_model(feed_y, gate, mother, hot_pco2)
    return solve_model(m)


def solve_model(m):
    # Presolve fixed payroll, zero revenue and other constant accounts. Leaving
    # equalities on their active zero bounds makes their multipliers nonunique.
    pe.TransformationFactory("contrib.constraints_to_var_bounds").apply_to(
        m.fs.finishing_costing
    )
    with TemporaryDirectory() as scratch:
        logfile = Path(scratch) / "ipopt.log"
        solver = pe.SolverFactory("ipopt")
        result = solver.solve(
            m,
            logfile=str(logfile),
            options=dict(
                tol=1e-10,
                OF_acceptable_iter=0,
                dual_inf_tol=1e-9,
                constr_viol_tol=1e-10,
                compl_inf_tol=1e-10,
                linear_solver="mumps",
                hessian_approximation="limited-memory",
                bound_relax_factor=0,
                max_iter=300,
            ),
        )
        log = logfile.read_text()
        if not pe.check_optimal_termination(result):
            raise RuntimeError(log[-5000:])
    return m.report_solution(log)


def failed_checks(row, d):
    costs = sum(
        row[k]
        for k in ("gate_usd_t", "wash_loss_usd_t", "purge_loss_usd_t", "train_usd_t")
    )
    checks = {
        "finishing loop element balance": max(
            map(abs, d["finishing_loop_mol_h"].values())
        )
        <= LOOP_ELEMENT_TOL_MOL_H,
        "finishing loop mass balance": abs(d["finishing_loop_mass_g_h"])
        <= LOOP_MASS_TOL_G_H,
        "positive phases": min(d["minimum_phase_amount_mol"], d["minimum_solid_mol"])
        > 0,
        "flash balance": max(
            abs(v)
            for side in ("hot", "cold")
            for v in d[side + "_mol_residuals"].values()
        )
        <= 1e-8,
        "lithium closure": abs(row["li_closure_kg_h"]) <= 1e-6,
        "product purity": row["purity_pct"] >= 99.5,
        "cost reconstruction": abs(row["total_usd_t"] - costs) < 1e-6,
    }
    return [name for name, ok in checks.items() if not ok]
