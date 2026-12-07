#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Optimize two wet reactive flashes and the five finishing operations."""

import re
from pathlib import Path
from tempfile import TemporaryDirectory

import pyomo.environ as pe

from prommis.produced_water.lithium_extraction.finishing.accounts import (
    HOURS,
    LATENT,
    costing,
)
from prommis.produced_water.lithium_extraction.finishing.connections import (
    connect,
    finishing_flowsheet,
)

K_FIT = 0.2872902673678629
V = pe.value


def water_saturation_bar(temperature_c):
    return 10 ** (8.07131 - 1730.63 / (233.426 + temperature_c)) * 0.00133322368


def flashes(fs, hot_pco2=None, derivatives="first_order", interaction=K_FIT):
    try:
        from epcsaft_pse import EpcsaftBlock
        from epcsaft.examples.li_bicarbonate.model import CL, GAS, LI, NA, C, K, W
        from epcsaft.examples.li_bicarbonate.model import case as bicarbonate_case
    except ModuleNotFoundError as exc:
        if exc.name not in {"epcsaft", "epcsaft_pse"}:
            raise
        raise ModuleNotFoundError(
            "Install the lithium tutorial environment (lithium_setup.md)."
        ) from exc

    fs.bicarbonation.tc = pe.Var(bounds=(15, 30), initialize=20)
    fs.decarbonation.th = pe.Var(bounds=(80, 95), initialize=90)
    fs.bicarbonation.pc = pe.Var(bounds=(1, 8.1), initialize=5)
    # Wet CO2 headspace above a condenser under pressure or mild vacuum.
    # Parameterize away from pure steam. Actual partial pressures come from VLE.
    # For a prescribed headspace, start from its requested CO2 partial
    # pressure above water saturation. VLE determines the actual partial pressure.
    fs.decarbonation.excess = pe.Var(
        bounds=(0.008, 0.85), initialize=0.32 if hot_pco2 is None else hot_pco2
    )
    ph = water_saturation_bar(fs.decarbonation.th) + fs.decarbonation.excess
    model, cp = bicarbonate_case(
        293.15,
        5e5,
        interaction=interaction,
        nacl=0.025,
        kcl=0.0002,
        extended_temperature=True,
    )
    _, hp = bicarbonate_case(
        363.15,
        V(ph) * 1e5,
        interaction=interaction,
        nacl=0.025,
        kcl=0.0002,
        extended_temperature=True,
    )
    ids = model.component_ids
    feed = dict.fromkeys(ids, 0.0)
    feed.update({W: 1 / model.parameters.molar_masses[0], LI: 4.0, C: 2.0, GAS: 3.0})
    fs.bicarbonation.na = pe.Var(bounds=(1e-9, 0.15), initialize=0.025)
    fs.bicarbonation.cl = pe.Var(bounds=(1e-9, 0.15), initialize=0.015)
    fs.bicarbonation.k = pe.Var(bounds=(1e-12, 0.1), initialize=0.0002)
    feed.update(
        {
            NA: fs.bicarbonation.na,
            CL: fs.bicarbonation.cl,
            K: fs.bicarbonation.k,
            C: 2 + (fs.bicarbonation.na + fs.bicarbonation.k - fs.bicarbonation.cl) / 2,
        }
    )

    def block(owner, name, t, p, problem, feed):
        state = dict(temperature=t + 273.15, pressure=p * 1e5)
        outputs = {("phase_comp_amount", ("L", i)): None for i in ids}
        outputs.update({("phase_comp_amount", ("V", i)): None for i in (W, GAS)})
        outputs["solid_amount", "Li2CO3"] = None
        b = EpcsaftBlock(
            model=model,
            mode="equilibrium",
            problem=problem,
            state=state,
            composition=feed,
            outputs=outputs,
            counter_ion=LI,
            identity_component=W,
            basis="mol",
            derivatives=derivatives,
        )
        setattr(owner, name, b)
        b.initialize()
        liquid = {i: b.outputs["phase_comp_amount", ("L", i)] for i in ids}
        gas, steam = (b.outputs["phase_comp_amount", ("V", i)] for i in (GAS, W))
        density = EpcsaftBlock(
            model=model,
            state=state,
            composition=liquid,
            basis="mol",
            outputs={("density", None): None},
            counter_ion=LI,
            derivatives=derivatives,
        )
        setattr(owner, name + "_density", density)
        density.initialize()
        volume = sum(liquid.values()) / density.outputs["density", None]
        return liquid, volume / pe.units.m**3, gas / pe.units.mol, steam / pe.units.mol

    cold, vc, gc, wc = block(
        fs.bicarbonation, "cold", fs.bicarbonation.tc, fs.bicarbonation.pc, cp, feed
    )
    # The EOS feed basis is one cold flash batch. IX trace metal removal
    # and sodium release are included in the separate steady inventory below.
    stream = {
        "volume_m3": vc,
        **{key: amount / pe.units.mol for key, amount in cold.items()},
    }
    for name, source, outlet, destination, inlet in (
        ("cold_filtrate", fs.bicarbonation, "filtrate", fs.ix_polishing, "feed"),
        ("polished_liquor", fs.ix_polishing, "outlet", fs.economizer, "cold_feed"),
        ("preheated_liquor", fs.economizer, "cold_out", fs.decarbonation, "feed"),
    ):
        stream = connect(fs, name, source, outlet, destination, inlet, **stream).vars
    hot_feed = {i: stream[i] for i in ids}
    hot, vh, gh, wh = block(
        fs.decarbonation, "hot", fs.decarbonation.th, ph, hp, hot_feed
    )
    fs.bicarbonation.compression = pe.Constraint(expr=fs.bicarbonation.pc >= ph + 0.001)
    fs.bicarbonation.ppcold = pe.Expression(expr=fs.bicarbonation.pc * gc / (gc + wc))
    fs.bicarbonation.cold_pressure = pe.Constraint(
        expr=pe.inequality(1, fs.bicarbonation.ppcold, 8)
    )
    return (
        cold[LI] * 0.036945 / pe.units.mol / vc,
        hot[LI] * 0.036945 / pe.units.mol / vh,
        vc,
        vh,
        gh,
        wh,
        ph,
        ph * gh / (gh + wh),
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
    ix_slip=0.01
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

    m = finishing_flowsheet(model)
    fs = m.fs
    c, r, vc, vh, gas, water, ph, pp = flashes(fs, hot_pco2, derivatives, interaction)
    if hot_pco2 is not None:
        fs.decarbonation.fixed_headspace = pe.Constraint(expr=pp == hot_pco2)
    fs.economizer.hx = pe.Var(bounds=(0.01, 0.97), initialize=0.7)
    fs.decarbonation.bleed = pe.Var(bounds=(1e-6, 0.8), initialize=0.05)
    # Each hot-flash batch supplies aqueous mother liquor and dry crystals.
    # Equal cake wetness at wash inlet and product centrifuge.
    feed = feed_y * 1000 / HOURS
    held = 0.105 / 0.895
    residual = held * (1 - displacement) * cake_load
    fresh = feed * (1 - wash_ratio * 7.83 / 1000)
    washed = connect(
        fs,
        "washed_cake",
        fs.hot_wash,
        "outlet",
        fs.bicarbonation,
        "feed",
        lce_kg_h=fresh,
    )
    crystal = (
        fs.decarbonation.hot.outputs["solid_amount", "Li2CO3"] * 0.07389 / pe.units.mol
    )
    cake = crystal * held / 1000
    purge = (vh - cake) * fs.decarbonation.bleed
    dry_per_batch = crystal + cake * r
    cold, hot = fs.bicarbonation, fs.decarbonation
    # Express the circulation in thousands of flash batches/h for the NLP.
    cold.circulation = pe.Var(
        domain=pe.PositiveReals,
        initialize=V(washed.lce_kg_h / (dry_per_batch + purge * r)) / 1000,
    )
    batches = 1000 * cold.circulation
    dry = batches * dry_per_batch
    gross = batches * gas * 0.04401
    hot.co2_capture = pe.Param(initialize=0.95, mutable=True, within=pe.UnitInterval)
    gas_recycle = connect(
        fs,
        "co2_recycle",
        hot,
        "gas_out",
        cold,
        "gas_feed",
        co2_kg_h=hot.co2_capture * gross,
    )

    # Cooling changes the temperature, without separation or reaction. Carry
    # the hot-liquor composition on both legs of the recycle. Concentrations
    # are mol/L on the hot volume basis, including hydrogen as water equivalents.
    def concentration(i):
        return (
            hot.hot.outputs["phase_comp_amount", ("L", i)] / pe.units.mol / (1000 * vh)
        )

    concentrations = {
        name: concentration(key)
        for name, key in [
            ("li_mol_l", LI),
            ("na_mol_l", NA),
            ("k_mol_l", K),
            ("cl_mol_l", CL),
        ]
    }
    concentrations["water_equiv_mol_l"] = (
        concentration(W)
        + (concentration(B) + 3 * concentration(H) + concentration(OH)) / 2
    )
    concentrations["excess_co2_mol_l"] = (
        concentration(GAS)
        + concentration(B)
        + concentration(C)
        - (concentration(LI) + concentration(NA) + concentration(K) - concentration(CL))
        / 2
    )
    hot_return = connect(
        fs,
        "mother_liquor",
        hot,
        "mother",
        fs.economizer,
        "hot_feed",
        liquid_m3_h=batches * (vh - purge - cake),
        **concentrations,
    )
    recycle = connect(
        fs,
        "cooled_mother",
        fs.economizer,
        "hot_out",
        cold,
        "recycle_in",
        **hot_return.vars,
    )
    returned_l_h = recycle.liquid_m3_h * 1000
    cold.li_balance = pe.Constraint(
        expr=(washed.lce_kg_h + returned_l_h * recycle.li_mol_l * 0.036945) / feed
        == batches * vc * c / feed
    )
    cold.co2_makeup_kg_h = pe.Expression(
        expr=gross
        - gas_recycle.co2_kg_h
        + 0.04401
        * (
            batches * vh * 1000 * concentrations["excess_co2_mol_l"]
            - returned_l_h * recycle.excess_co2_mol_l
        )
    )
    cold.water_makeup_mol_h = pe.Expression(
        expr=batches * vh * 1000 * concentrations["water_equiv_mol_l"]
        - returned_l_h * recycle.water_equiv_mol_l
    )
    # All overhead water is refluxed. The TEA prices replacement liquor at
    # its water-like volume and the dryer moisture at the retained cake basis.
    purge_m3_h = batches * (vh - cake) - recycle.liquid_m3_h
    makeup = cold.co2_makeup_kg_h
    # Mother analyses in mol/kg water. Wet-cake Li is excluded from the crude
    # dry-crystal basis. Na released during sodium-form chelation is included.
    impurity = {
        k: feed * residual * mother[k] * aw / 1000
        for k, aw in [("Na", 22.99), ("K", 39.098), ("Cl", 35.453)]
    }
    ca, mg = feed * 0.00012, feed * 0.00008
    impurity["Na"] += 2 * (1 - ix_slip) * (ca / 40.078 + mg / 24.305) * 22.99
    for elem, count, aw in [
        ("Na", fs.bicarbonation.na, 22.99),
        ("Cl", fs.bicarbonation.cl, 35.453),
        ("K", fs.bicarbonation.k, 39.098),
    ]:
        returned_ion = returned_l_h * recycle.vars[elem.lower() + "_mol_l"]
        cold.add_component(
            "inventory_" + elem,
            pe.Constraint(
                expr=count * cold.circulation
                == (impurity[elem] * 1000 / aw + returned_ion) / 1000
            ),
        )
    # Salt carried into the dryer is the hot mother-liquor concentration
    # times entrained volume, including when the liquor return is throttled.
    solids = {
        name: batches * cake * concentrations[name.lower() + "_mol_l"] * aw
        for name, aw in [("Na", 22.99), ("K", 39.098), ("Cl", 35.453)]
    }
    solids.update(Ca=ix_slip * ca, Mg=ix_slip * mg)
    equivalents = (
        solids["Na"] / 22.99
        + solids["K"] / 39.098
        + 2 * solids["Ca"] / 40.078
        + 2 * solids["Mg"] / 24.305
        - solids["Cl"] / 35.453
    )
    solids["carbonate"] = equivalents * 30.005
    purity = dry / (dry + sum(solids.values()))
    fs.product_handling.purity = pe.Constraint(expr=purity >= 0.995)
    for k, limit in [("Na", 100), ("K", 50), ("Cl", 200)]:
        setattr(
            fs.product_handling,
            "limit_" + k,
            pe.Constraint(expr=solids[k] * 1e6 / dry <= limit),
        )
    product = connect(
        fs,
        "crystal_cake",
        fs.decarbonation,
        "cake",
        fs.product_handling,
        "feed",
        lce_kg_h=dry,
    )
    pe.TransformationFactory("network.expand_arcs").apply_to(m)
    costs, installed, steam = costing(
        fs,
        feed_y,
        product.lce_kg_h,
        batches * fs.decarbonation.feed.volume_m3,
        purge_m3_h,
        fs.economizer.hx,
        gross,
        makeup,
        gas_recycle.co2_kg_h,
        recycle.liquid_m3_h,
        batches * water * 0.018015,
        fs.bicarbonation.tc,
        fs.decarbonation.th,
        fs.bicarbonation.pc,
        ph,
        wash_ratio=wash_ratio,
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
        for stage in (fs.bicarbonation.cold, fs.decarbonation.hot):
            eq = stage._equilibrium
            incoming = eq.problem_at_inputs(eq.problem).feed
            # Use the actual state-dependent feed map in the adapter.
            net = {
                i: V(stage.outputs["phase_comp_amount", ("L", i)]) - incoming.values[i]
                for i in formulas
            }
            for i in (W, GAS):
                net[i] += V(stage.outputs["phase_comp_amount", ("V", i)])
            n = V(stage.outputs["solid_amount", "Li2CO3"])
            net[LI] += 2 * n
            net[C] += n
            diag[stage.local_name + "_mol_residuals"] = {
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
            i: drain * V(fs.decarbonation.hot.outputs["phase_comp_amount", ("L", i)])
            for i in formulas
        }
        n_solid = V(batches * crystal / 0.07389)
        net[LI] += 2 * (n_solid - V(fresh) / 0.07389)
        net[C] += n_solid - V(fresh) / 0.07389
        alk = 0.0
        for ion, name, aw in [(NA, "Na", 22.99), (K, "K", 39.098), (CL, "Cl", 35.453)]:
            n = V(impurity[name]) * 1000 / aw
            net[ion] -= n
            alk += formulas[ion][-1] * n
        net[C] -= alk / 2
        net[GAS] += V((gross - hot.gas_out.co2_kg_h - makeup) / 0.04401)
        # DI makeup replaces the total H equivalents lost in the liquid drain.
        net[W] -= V(cold.water_makeup_mol_h)
        residuals = {
            name: sum(net[i] * f[j] for i, f in formulas.items()) / 1e6
            for j, name in enumerate(("Li", "C", "H", "O", "Na", "K", "Cl", "charge"))
        }
        diag["finishing_loop_mol_per_raw_l"] = residuals
        diag["finishing_loop_mass_g_per_raw_l"] = sum(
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
            V(
                sum(
                    v
                    for (kind, key), v in stage.outputs.items()
                    if kind == "phase_comp_amount" and key[0] == phase
                )
            )
            for stage in (fs.bicarbonation.cold, fs.decarbonation.hot)
            for phase in ("L", "V")
        )
        diag["minimum_solid_mol"] = min(
            V(stage.outputs["solid_amount", "Li2CO3"])
            for stage in (fs.decarbonation.hot, fs.bicarbonation.cold)
        )
        row = dict(
            feed_t_y=feed_y,
            gate_usd_t=gate,
            cold_C=fs.bicarbonation.tc,
            hot_C=fs.decarbonation.th,
            cold_total_bar=fs.bicarbonation.pc,
            hot_total_bar=ph,
            cold_pco2_bar=fs.bicarbonation.ppcold,
            hot_pco2_bar=pp,
            cold_g_L=c,
            hot_g_L=r,
            single_pass_pct=100 * crystal / (vc * c),
            recovery_pct=100 * dry / feed,
            circulation_m3_h=batches * vc,
            steam_t_h=steam,
            steam_GJ_t=steam * LATENT * 1000 / dry,
            co2_return_kg_h=gas_recycle.co2_kg_h,
            water_makeup_mol_h=cold.water_makeup_mol_h,
            co2_makeup_kg_h=makeup,
            capex_M=installed / 1e6,
            train_usd_t=train,
            purge_loss_usd_t=gate * purge_m3_h * r / dry,
            wash_loss_usd_t=gate * (feed - fresh) / dry,
            total_usd_t=total,
            purity_pct=100 * purity,
            sensible_recovery=fs.economizer.hx,
            bleed_fraction=fs.decarbonation.bleed,
            dry_product_kg_h=dry,
            wash_loss_kg_h=feed - fresh,
            purge_loss_kg_h=purge_m3_h * r,
            hot_recycle_m3_h=recycle.liquid_m3_h,
            hx_approach_K=(1 - fs.economizer.hx)
            * (fs.decarbonation.th - fs.bicarbonation.tc),
            li_closure_kg_h=fresh - dry - purge_m3_h * r,
            **{k + "_ppm": v * 1e6 / (dry / purity) for k, v in solids.items()},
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
            map(abs, d["finishing_loop_mol_per_raw_l"].values())
        )
        <= 1e-8,
        "finishing loop mass balance": abs(d["finishing_loop_mass_g_per_raw_l"])
        <= 1e-8,
        "positive phases": min(d["minimum_phase_amount_mol"], d["minimum_solid_mol"])
        > 0,
        "flash balance": max(
            abs(v)
            for side in ("hot", "cold")
            for v in d[side + "_mol_residuals"].values()
        )
        <= 1e-8,
        "lithium closure": abs(row["li_closure_kg_h"]) <= 1e-8,
        "product purity": row["purity_pct"] >= 99.5,
        "cost reconstruction": abs(row["total_usd_t"] - costs) < 1e-6,
    }
    return [name for name, ok in checks.items() if not ok]
