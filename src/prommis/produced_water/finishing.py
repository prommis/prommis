#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Build and solve the lithium carbonate finishing train and its recycle loops."""

import math
import re
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

import pyomo.environ as pe
from pyomo.network import Arc
from pyomo.util.calc_var_value import calculate_variable_from_constraint

from idaes.core.util.initialization import propagate_state
from idaes.core.util.misc import add_object_reference
from idaes.models.unit_models.flash import FlashData

import numpy as np

from prommis.produced_water import feeds, finishing_flash
from prommis.produced_water.costing import CARBONATE_KG_MOL
from prommis.produced_water.extraction_reactions import COMPLEX, ION
from prommis.produced_water.finishing_connections import (
    connect,
    finishing_flowsheet,
    outlet,
    port,
    view,
)
from prommis.produced_water.finishing_costing import (
    HOURS,
    LATENT,
    add_return_cooling,
    costing,
    external_heat_terms,
)
from prommis.produced_water.finishing_properties import bicarbonate_model
from prommis.produced_water.finishing_units import (
    MOLAR_MASS,
    IonExchangePolisher,
    SensibleEconomizer,
    SolidDryer,
    SolidWasher,
)

LCE_KG_PER_MOL_LI = CARBONATE_KG_MOL / 2
CO2_KG_MOL = 0.04401
SQUARE_FINISH = {
    "cold_C": 25.0,
    "hot_C": 90.0,
    "cold_total_bar": 2.0,
    "hot_excess_bar": 0.20,
    "bleed_fraction": 0.16,
    "sensible_recovery": 0.85,
}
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
    """Return water saturation pressure in bar at a temperature in °C."""
    return 10 ** (8.07131 - 1730.63 / (233.426 + temperature_c)) * 0.00133322368


def _chloride_free(model, problem):
    """Remove chloride from the EOS support, balancing its charge with carbonate."""
    # pylint: disable-next=import-error
    from epcsaft import Mixture, Parameters, equilibrium

    # pylint: disable-next=import-error
    from epcsaft.parameters import document_mapping

    chem = bicarbonate_model()
    ids = [j for j in model.component_ids if j != chem.CL]
    model = Mixture(
        Parameters.from_mapping(document_mapping(model.parameters), components=ids)
    )
    feed = dict(problem.feed.values)
    feed[chem.C] += feed.pop(chem.CL) / 2
    ratios = dict(problem.neutral_reference.solute_molality_ratios)
    ratios[chem.C] += ratios.pop(chem.CL) / 2
    liquid, vapor = problem.phases
    problem = replace(
        problem,
        phases=[replace(liquid, support=ids), vapor],
        feed=equilibrium.Molalities(feed, solvent=(chem.W,), solvent_mass_kg=1.0),
        neutral_reference=equilibrium.NeutralReference(
            solvent=chem.W,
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
    :func:`~prommis.produced_water.finishing_flash.default_flash_builder`.
    IDAES ``Flash`` units are joined by an IDAES
    ``HeatExchanger``, reactive flashes by a ``SensibleEconomizer``.
    """
    flash_builder = flash_builder or finishing_flash.default_flash_builder()
    chem = bicarbonate_model()

    # For a prescribed headspace, start from its requested CO2 partial
    # pressure above water saturation. VLE determines the actual partial pressure.
    excess = 0.32 if hot_pco2 is None else hot_pco2
    model, cp = chem.case(
        293.15,
        5e5,
        interaction=interaction,
        nacl=0.025,
        kcl=0.0002 if potassium else 0,
        extended_temperature=True,
    )
    _, hp = chem.case(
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
    feed[chem.W].fix(1 / model.parameters.molar_masses[0])
    feed[chem.LI].fix(4.0)
    feed[chem.GAS].fix(3.0)
    for name, i, upper, lower, start in (
        ("na", chem.NA, 0.15, 1e-9, 0.025),
        ("cl", chem.CL, 0.15, 1e-9, 0.015),
        ("k", chem.K, 0.1, 1e-12, 0.0002),
    ):
        if i not in feed:
            cold.add_component(name, pe.Expression(expr=0 * u.mol))
            continue
        feed[i].unfix()
        feed[i].setlb(lower)
        feed[i].setub(upper)
        feed[i].set_value(start)
        add_object_reference(cold, name, feed[i])
    feed[chem.C].unfix()
    cold.carbonate_feed = pe.Constraint(
        expr=feed[chem.C] == 2 * u.mol + (cold.na + cold.k - cold.cl) / 2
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
        finishing_flash.add_native_economizer(fs, ids)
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
    gc, wc = (cold.vapor_mol_comp[i] / u.mol for i in (chem.GAS, chem.W))
    gh, wh = (hot.vapor_mol_comp[i] / u.mol for i in (chem.GAS, chem.W))
    cold.compression = pe.Constraint(expr=cold.pc >= ph + 0.001)
    cold.ppcold = pe.Expression(expr=cold.pc * gc / (gc + wc))
    cold.cold_pressure = pe.Constraint(expr=pe.inequality(1, cold.ppcold, 8))
    return (
        cold.liquid_mol_comp[chem.LI] * LCE_KG_PER_MOL_LI / u.mol / vc,
        hot.liquid_mol_comp[chem.LI] * LCE_KG_PER_MOL_LI / u.mol / vh,
        vc,
        vh,
        gh,
        wh,
        ph,
        ph * gh / (gh + wh),
    )


def initialize_liquor(fs):
    """Initialize the liquor train in flow order at the current controls and salts."""
    chem = bicarbonate_model()

    cold, ix, hx, hot = (
        fs.bicarbonation,
        fs.ix_polishing,
        fs.economizer,
        fs.decarbonation,
    )
    for flash in (cold, hot):
        calculate_variable_from_constraint(flash.temperature, flash.temperature_eq)
        calculate_variable_from_constraint(flash.pressure, flash.pressure_eq)
    calculate_variable_from_constraint(cold.feed_mol_comp[chem.C], cold.carbonate_feed)
    native = isinstance(cold, FlashData)
    if not native:
        for t in fs.time:
            hx.temperature_hot_in[t].set_value(V(hot.temperature))
            hx.temperature_cold_in[t].set_value(V(cold.temperature))
    cold.seed_properties()
    propagate_state(fs.cold_filtrate)
    ix.initialize()
    if native:
        finishing_flash.initialize_native_liquor(fs)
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
    """Build a standalone or attached train with a crude feed in tonnes/year.

    The gate cost is in USD/t. Mother liquor Na, K and Cl are in mol/kg water.
    The returned model exposes a solution reporting callback.
    """
    chem = bicarbonate_model()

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
    add_object_reference(hx, "hx", hx.effectiveness[0])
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
    crystal = hot.solid_mol_comp["Li2CO3"] * CARBONATE_KG_MOL / u.mol
    cake = crystal * held / 1000
    purge = (vh - cake) * hot.bleed
    dry_per_batch = crystal + cake * r
    # Express the circulation in thousands of flash batches/h for the NLP.
    cold.circulation = pe.Var(
        domain=pe.PositiveReals,
        initialize=V(fresh / (dry_per_batch + purge * r)) / 1000,
    )
    batches = 1000 * cold.circulation
    gross = batches * gas * CO2_KG_MOL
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
        for name, key in [
            ("Li", chem.LI),
            ("Na", chem.NA),
            ("K", chem.K),
            ("Cl", chem.CL),
        ]
    }
    concentrations["water_equiv"] = (
        concentration(chem.W)
        + (concentration(chem.B) + 3 * concentration(chem.H) + concentration(chem.OH))
        / 2
    )
    concentrations["excess_co2"] = (
        concentration(chem.GAS)
        + concentration(chem.B)
        + concentration(chem.C)
        - (
            concentration(chem.LI)
            + concentration(chem.NA)
            + concentration(chem.K)
            - concentration(chem.CL)
        )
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
        recycle, returned = finishing_flash.add_native_mother_return(
            fs, (vh - purge - cake) / vh
        )
    else:
        recycle = _add_mother_return(fs, mother_liquor, hot_conc)
        # Returned species, mol/h.
        returned = {
            k: recycle.liquid_m3_h * 1000 * recycle.vars[f"{k.lower()}_mol_l"]
            for k in concentrations
        }
    cold.li_balance = pe.Constraint(
        expr=(fresh + returned["Li"] * LCE_KG_PER_MOL_LI) / feed
        == batches * vc * c / feed
    )
    cold.co2_makeup_kg_h = pe.Expression(
        expr=gross
        - co2_return
        + CO2_KG_MOL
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
    for elem, ion, count in [
        ("Na", chem.NA, cold.na),
        ("Cl", chem.CL, cold.cl),
        ("K", chem.K, cold.k),
    ]:
        if ion not in cold.feed_mol_comp:
            continue
        returned_ion = returned[elem]
        cold.add_component(
            "inventory_" + elem,
            pe.Constraint(
                expr=count / u.mol * cold.circulation
                == (impurity[elem] * 1000 / MOLAR_MASS[elem] + returned_ion) / 1000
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
    add_object_reference(dryer, "purity", dryer.purity_constraint[0])
    for k in ("Na", "K", "Cl"):
        add_object_reference(dryer, "limit_" + k, dryer.grade_constraint[0, k])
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
            chem.W: (0, 0, 2, 1, 0, 0, 0, 0),
            chem.LI: (1, 0, 0, 0, 0, 0, 0, 1),
            chem.C: (0, 1, 0, 3, 0, 0, 0, -2),
            chem.GAS: (0, 1, 0, 2, 0, 0, 0, 0),
            chem.B: (0, 1, 1, 3, 0, 0, 0, -1),
            chem.H: (0, 0, 3, 1, 0, 0, 0, 1),
            chem.OH: (0, 0, 1, 1, 0, 0, 0, -1),
            chem.NA: (0, 0, 0, 0, 1, 0, 0, 1),
            chem.K: (0, 0, 0, 0, 0, 1, 0, 1),
            chem.CL: (0, 0, 0, 0, 0, 0, 1, -1),
        }

        def element_totals(amounts):
            return {
                name: sum(amounts[i] * f[j] for i, f in formulas.items())
                for j, name in enumerate(
                    ("Li", "C", "H", "O", "Na", "K", "Cl", "charge")
                )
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
            for i in (chem.W, chem.GAS):
                net[i] += V(stage.vapor_mol_comp[i])
            n = V(stage.solid_mol_comp["Li2CO3"])
            net[chem.LI] += 2 * n
            net[chem.C] += n
            diag[side + "_mol_residuals"] = element_totals(net)
        # Net species crossing the recycle-loop boundary in mol/h. Vented CO2
        # and entrained hot liquor leave before filtrate drying. Decompose the
        # measured salt load into neutral formal carbonate and chloride salts.
        drain = V((purge_m3_h + batches * cake) / vh)
        net = {
            i: drain * V(hot.liquid_mol_comp[i])
            for i in formulas
            if i in hot.liquid_mol_comp
        }
        net_solid = (
            V(batches * crystal / CARBONATE_KG_MOL) - V(fresh) / CARBONATE_KG_MOL
        )
        net[chem.LI] += 2 * net_solid
        net[chem.C] += net_solid
        alk = 0.0
        for ion, name in [(chem.NA, "Na"), (chem.K, "K"), (chem.CL, "Cl")]:
            n = V(impurity[name]) * 1000 / MOLAR_MASS[name]
            net[ion] = net.get(ion, 0.0) - n
            alk += formulas[ion][-1] * n
        net[chem.C] -= alk / 2
        net[chem.GAS] += V((gross - co2_return - makeup) / CO2_KG_MOL)
        # DI makeup replaces the total H equivalents lost in the liquid drain.
        net[chem.W] -= V(cold.water_makeup_mol_h)
        residuals = element_totals(net)
        diag["finishing_loop_mol_h"] = residuals
        # Loop closure uses 6.94 g/mol Li. The unit assays use 6.941.
        diag["finishing_loop_mass_g_h"] = sum(
            residuals[k] * (6.94 if k == "Li" else MOLAR_MASS[k])
            for k in ("Li", "C", "H", "O", "Na", "K", "Cl")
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
        row = {k: V(v) for k, v in row.items()}
        accounts = {k: V(v) for k, v in costs.items()}
        if hasattr(m, "_upstream_context"):
            raw_l_h = _raw_l_h(m)
            diag["finishing_loop_mol_per_raw_l"] = {
                e: n / raw_l_h for e, n in residuals.items()
            }
            diag["finishing_loop_mass_g_per_raw_l"] = (
                diag["finishing_loop_mass_g_h"] / raw_l_h
            )
        if fs.component("finishing_return") is not None:
            bleed = fs.finishing_return
            cooling = V(bleed.cool_cost)
            accounts["Finishing bleed return cooling"] = cooling
            row["train_usd_t"] += cooling
            row["total_usd_t"] += cooling
            diag["finishing_return"] = _finishing_return_diagnostics(
                m, bleed.route, row, diag
            )
        return row, accounts, diag

    m.report_solution = report
    return m


def solve_model(m):
    """Solve the standalone finishing model and return its row, costs and diagnostics."""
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
    """List failed phase, balance, grade and cost checks for a solution."""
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


def attach_finishing(
    model,
    *,
    bleed_return="none",
    bleed_return_fraction=0.0,
    square=None,
    flash_builder=None,
    crude_cake_mother_mol_kg=None,
    crude_cake_hardness_kg_kg=None,
):
    """Link the crude production and assay, fix the recipe and install the seed solve."""
    if bleed_return not in ("none", "extraction", "carbonation"):
        raise ValueError(f"Unknown finishing bleed destination: {bleed_return!r}")
    if not 0 <= bleed_return_fraction <= 1:
        raise ValueError("Finishing bleed return fraction must lie in [0, 1]")
    if bleed_return == "none" and bleed_return_fraction:
        raise ValueError(
            "A positive finishing bleed return fraction requires a destination"
        )
    ctx = getattr(model, "_upstream_context", None)
    if ctx is None:
        raise ValueError("Build the upstream flowsheet before attaching finishing")
    use_square = ctx["square"] if square is None else square
    custom = ctx["custom"]
    fs = model.fs
    production = (
        fs.plant_production
        * fs.plant_costing.capacity_factor
        / (1000 * pe.units.kg / pe.units.a)
    )
    fs.finishing_feed_t_y = pe.Var(
        initialize=pe.value(production), domain=pe.PositiveReals
    )
    fs.crude_to_finishing = pe.Constraint(expr=fs.finishing_feed_t_y == production)
    raw = ctx["raw"]["mol"]
    mother_assay = crude_cake_mother_mol_kg or {}
    if mother_assay.keys() - {"K", "Cl"} or any(
        not math.isfinite(v) or v < 0 for v in mother_assay.values()
    ):
        raise ValueError("Crude-cake mother liquor accepts finite nonnegative K and Cl")
    potassium = mother_assay.get("K", 0.01 if raw.get("K", 0) > 0 else 0.0)
    mother = {
        "Na": fs.carbonation.mother["Na"] / fs.carbonation.water_kg,
        "K": potassium,
        "Cl": mother_assay.get("Cl", fs.carbonation.nacl_mol_kg + potassium),
    }
    hardness = {e: 0.0 for e in ("Ca", "Mg") if raw.get(e, 0) == 0} | (
        crude_cake_hardness_kg_kg or {}
    )
    finish_inputs = dict(
        hardness_kg_kg=hardness,
        unit_prices=ctx["job"]["objective"].get("unit_prices"),
        flash_builder=flash_builder,
    )
    if use_square or custom:
        settings = SQUARE_FINISH
    else:
        settings = feeds.finishing_start(ctx["record"])
        settings["hot_excess_bar"] = settings["hot_total_bar"] - water_saturation_bar(
            settings["hot_C"]
        )
    build_model(
        fs.finishing_feed_t_y,
        fs.plant_costing.cost_of_production * (1000 * pe.units.kg / pe.units.USD_2023),
        mother,
        model=model,
        derivatives="exact",
        **finish_inputs,
    )
    pe.TransformationFactory("contrib.constraints_to_var_bounds").apply_to(
        fs.finishing_costing
    )
    controls = model.operating_controls.copy()
    for key, var in finishing_controls(fs).items():
        var.fix(settings[key])
        controls[key] = var
    fs.crude_kg_h = pe.Expression(expr=fs.finishing_feed_t_y * 1000 / HOURS)
    if bleed_return != "none":
        _connect_finishing_return(model, bleed_return, bleed_return_fraction)

    def initialize_finishing():
        """Seed the connected train from its fixed-control stand-alone solution."""
        finish_seed = build_model(
            pe.value(production),
            pe.value(fs.plant_costing.cost_of_production) * 1000,
            {k: pe.value(v) for k, v in mother.items()},
            **finish_inputs,
        )
        for key, var in finishing_controls(finish_seed.fs).items():
            var.fix(pe.value(controls[key]))
        solve_model(finish_seed)
        for v in finish_seed.component_data_objects(pe.Var):
            target = model.find_component(v.name)
            if target is not None and not target.fixed and v.value is not None:
                target.set_value(v.value, skip_validation=True)
        # Prepare the equation-of-state records at the copied flash states.
        for flash in (fs.bicarbonation, fs.decarbonation):
            flash.seed_properties()

    model.initialize_finishing = initialize_finishing
    return model, controls


def finishing_controls(fs):
    """Return the six finishing controls in operating order."""
    return dict(
        cold_C=fs.bicarbonation.tc,
        hot_C=fs.decarbonation.th,
        cold_total_bar=fs.bicarbonation.pc,
        hot_excess_bar=fs.decarbonation.excess,
        bleed_fraction=fs.decarbonation.bleed,
        sensible_recovery=fs.economizer.hx,
    )


def _raw_l_h(m):
    return m._upstream_context["job"]["objective"]["capacity_m3_h"] * 1000


def _connect_finishing_return(m, route, fraction):
    """Send a fraction of the hot bleed upstream on a per-raw-litre basis."""
    from prommis.produced_water import carbonation

    fs = m.fs
    fs.finishing_return = b = pe.Block()
    b.route = route
    b.fraction = pe.Param(mutable=True, within=pe.UnitInterval, initialize=fraction)
    hot = fs.economizer.hot_feed
    split = fs.decarbonation.bleed
    q = _raw_l_h(m)
    b.volume = pe.Expression(expr=b.fraction * hot.liquid_m3_h * split / (1 - split))
    liters = b.volume * 1000 / q
    counts = {
        e: liters * hot.vars[e.lower() + "_mol_l"] for e in ("Li", "Na", "Cl", "K")
    }
    # KCl is a passive salt on the upstream Li/Na/Cl basis.
    counts["Cl"] -= counts["K"]
    counts["C"] = (counts["Li"] + counts["Na"] - counts["Cl"]) / 2
    counts["H2O"] = liters * hot.water_equiv_mol_l
    b.stream = pe.Expression(counts, initialize=counts)
    b.degassed_co2 = pe.Expression(expr=liters * hot.excess_co2_mol_l)
    carbonation.return_bleed(fs, b, b.stream, route)
    add_return_cooling(m, b)


def _raffinate_tracer_fraction(fs, element, complex_id):
    """First pass of tagged aqueous feed, with isotopic mixing at each equilibrium contact."""
    aq = ION[element][0]
    aqueous = np.array([pe.value(fs.stage[k].outlet[aq]) for k in fs.stages])
    organic = np.array([pe.value(fs.stage[k].outlet[complex_id]) for k in fs.stages])
    into_previous = organic[1:].copy()
    into_previous[-1] -= pe.value(fs.raffinate_entrained_organic[complex_id])
    balance = (
        np.diag(aqueous + organic)
        - np.diag(aqueous[:-1], -1)
        - np.diag(into_previous, 1)
    )
    feed = np.zeros(len(aqueous))
    feed[0] = 1
    tag = np.linalg.solve(balance, feed)
    exits = [
        aqueous[-1] * tag[-1],
        organic[0] * tag[0],
        (organic[-1] - into_previous[-1]) * tag[-1],
    ]
    if not np.isclose(sum(exits), 1) or min(exits) < 0:
        raise RuntimeError(
            f"Invalid {element} tracer balance at extraction exits: {exits}"
        )
    return exits[0]


def _finishing_return_diagnostics(m, route, row, diag):
    """Close material, water and heat balances across the connected trains."""
    fs, b = m.fs, m.fs.finishing_return
    c, loop = fs.carbonation, fs.mother_liquor_return
    q = _raw_l_h(m)
    finishing = diag["finishing_loop_mol_per_raw_l"]
    ret = {e: pe.value(n) for e, n in b.stream.items()}
    purge = c.splitter.purge_state[0].flow_mol_comp
    # Fresh boundary is captured before the D2 reporter synchronizes inlet states.
    aq = m.case.physical_feed["model_feed"]
    raff = fs.stage[len(fs.stages)].outlet
    recycle = fs.organic_recycle
    r = {}
    carry = fs.cleanup.solute_loss_fraction
    for e, complex_id in (("Li", COMPLEX["Li"]), ("Na", "naa")):
        cleanup = fs.strip.metals[e] + (
            fs.cleanup.naoh_mol + 2 * fs.cleanup.na2co3_mol if e == "Na" else 0
        )
        supply = aq[e] + (
            recycle.regeneration_naoh
            + fs.cleanup.naoh_mol
            + 2 * (fs.cleanup.na2co3_mol + c.carbonate_mol)
            if e == "Na"
            else 0
        )
        losses = (
            raff[ION[e][0]]
            + fs.raffinate_entrained_organic[complex_id]
            + recycle.strip_loss[complex_id]
            + carry * cleanup
            + (1 - loop.fraction) * purge[e]
        )
        product = 2 * c.product_mol if e == "Li" else 0
        # Upstream uses inputs minus outputs. Finishing reports outputs minus inputs.
        r[e] = pe.value(supply + ret[e] - losses - product) - finishing[e]
    acid = 2 * (loop.returned["C"] + (ret["C"] if route == "extraction" else 0))
    r["Cl"] = pe.value(
        aq["Cl"]
        + fs.strip.acid_mol
        + acid
        + ret["Cl"]
        - raff["chloride-anion"]
        - fs.strip.acid_mol * carry
        - (1 - loop.fraction) * purge["Cl"]
    )
    r["Cl"] -= finishing["Cl"]
    water = fs.cleanup.water
    fresh_carbon = water["concentrate_water_kg"]
    mw = feeds.WATER_MOLAR_MASS_KG
    w_carbon = pe.value(
        fresh_carbon
        + (ret["H2O"] * mw if route == "carbonation" else 0)
        - purge["H2O"] * mw
    )
    w_mix = pe.value(
        (fs.boundary["water"] - aq["water"] - loop.conditioning_load["H2O"]) * mw
    )
    w_clean = pe.value(
        water["combined_filtrate_water_kg"]
        + water["concentrator_trim_water_kg"]
        - water["concentrator_vapor_kg"]
        - fresh_carbon
    )
    supplied, uses = external_heat_terms(m, row)
    return_cooling = pe.value(b.cool_MJ_h)
    supplied -= return_cooling
    uses -= return_cooling
    prep = fs.strip.preparation
    conditioning_carrier = loop.conditioning_load["HCl31_kg"] * (
        1 - feeds.hcl_stock_fraction()
    )
    # Physical raw-to-raffinate water uses the retained inlet projection, which
    # cancels between raw and raffinate. Include hydrogen equivalents of purge.
    w_external = pe.value(
        (
            aq["water"]
            - raff["water"]
            - (1 - loop.fraction) * purge["H2O"]
            + ret["H2O"]
            + acid / 2
        )
        * mw
        + prep["stock_water_kg"]
        + prep["fresh_dilution_water_kg"]
        + conditioning_carrier
        + water["neutralization_reaction_water_kg"]
        + water["fresh_wash_water_kg"]
        + water["concentrator_trim_water_kg"]
        - water["concentrator_vapor_kg"]
        - water["final_cake_water_kg"]
    )
    return dict(
        first_pass_raffinate_pct={
            e: 100 * _raffinate_tracer_fraction(fs, e, s)
            for e, s in (("Na", "naa"), ("Li", COMPLEX["Li"]))
        },
        balance_mol_raw_l=r,
        water_residual_kg_raw_l={
            "external": w_external - finishing["H"] * mw / 2,
            "carbonation": w_carbon,
            "extraction_mixer": w_mix,
            "concentrator": w_clean,
            "finishing": finishing["H"] * mw / 2,
        },
        heat_residual_MJ_h=supplied - uses,
        heat_net_MJ_h=supplied,
        return_mol_raw_l=ret,
        sx_li_transfer_pct=100
        * (1 - pe.value(raff[ION["Li"][0]] / fs.boundary[ION["Li"][0]])),
        raffinate_na_mol_raw_l=pe.value(raff[ION["Na"][0]]),
        sx_na_aqueous_out_to_in=pe.value(
            raff[ION["Na"][0]] / fs.boundary[ION["Na"][0]]
        ),
        raw_l_h=q,
        upstream_mother_na_mol_kg=pe.value(c.mother["Na"] / c.water_kg),
        upstream_mother_cl_mol_kg=pe.value(c.nacl_mol_kg),
        upstream_purge_to_extraction=pe.value(loop.fraction),
        inert_kcl_to_raffinate_mol_raw_l=ret["K"]
        * (1 if route == "extraction" else pe.value(loop.fraction)),
        inert_kcl_to_crude_bleed_mol_raw_l=ret["K"]
        * (0 if route == "extraction" else 1 - pe.value(loop.fraction)),
        return_cool_MJ_h=return_cooling,
        return_m3_h=pe.value(b.volume),
        excess_co2_vent_mol_h=pe.value(b.degassed_co2) * q,
    )
