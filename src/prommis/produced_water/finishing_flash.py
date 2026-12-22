#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Select the finishing flash and connect native IDAES units on a batch basis.

``add_native_flash`` builds the bicarbonation and decarbonation flashes as IDAES
``Flash`` units with liquid, vapor and solid outlets. ``add_native_economizer``
builds the feed-effluent economizer as an IDAES ``HeatExchanger`` between the
polished liquor and the hot mother liquor. All three share the property
package's one-batch-per-second basis, so the exchanger's heat duty and area
are per unit batch rate. The finishing accounts scale them by batches per hour.
Released IDAES without phase routing uses a reactive flash and a sensible economizer.
"""

import pyomo.environ as pe
from pyomo.network import Arc
from pyomo.util.calc_var_value import calculate_variable_from_constraint

from idaes.core import EnergyBalanceType
from idaes.core.solvers import get_solver
from idaes.core.util.exceptions import InitializationError
from idaes.core.util.initialization import (
    fix_state_vars,
    propagate_state,
    revert_state_vars,
)
from idaes.core.util.misc import add_object_reference
from idaes.models.unit_models import Flash, HeatExchanger
from idaes.models.unit_models.flash import FlashData

from prommis.produced_water.finishing_connections import connect, outlet, view
from prommis.produced_water.finishing_properties import (
    EpcsaftElectrolyteParameterBlock,
    bicarbonate_model,
    inventories,
    neutral_species,
)
from prommis.produced_water.reactive_electrolyte_flash import ReactiveElectrolyteFlash

u = pe.units
RATE = u.mol / u.s
PHASE_OUTLETS = {"Liq": "liq_outlet", "Vap": "vap_outlet", "Sol": "sol_outlet"}
# True when the installed IDAES Flash can route each phase to its own outlet.
SUPPORTED = "phase_outlet_map" in FlashData.CONFIG
# Liquor-to-liquor plate exchanger, kW/(m2 K).
HEAT_TRANSFER_COEFFICIENT = 1


def default_flash_builder():
    """Choose native phase routing when supported by the installed IDAES."""
    return add_native_flash if SUPPORTED else add_reactive_flash


def add_reactive_flash(fs, name, model, problem, derivatives):
    """Attach the fallback equilibrium and density blocks for one flash."""
    chem = bicarbonate_model()

    unit = ReactiveElectrolyteFlash(
        problem=problem,
        model=model,
        counter_ion=chem.LI,
        identity_component=chem.W,
        vapor_species=(chem.W, chem.GAS),
        solid_species=("Li2CO3",),
        derivatives=derivatives,
    )
    fs.add_component(name, unit)
    short = "cold" if name == "bicarbonation" else "hot"
    add_object_reference(unit, short, unit.equilibrium)
    add_object_reference(unit, short + "_density", unit.liquid_density)
    unit.seed_properties = unit.initialize
    return unit


def add_native_flash(fs, name, engine, problem, derivatives):
    """Attach a standard Flash and convert the one-second batch interfaces to rates.

    The bicarbonation feed is set on a true-species basis. The decarbonation feed
    is the preheated liquor, which ``add_native_economizer`` delivers to the
    Flash inlet.
    """
    chem = bicarbonate_model()

    params = EpcsaftElectrolyteParameterBlock(engine=engine, problem=problem)
    fs.add_component(name + "_properties", params)
    flash = Flash(
        property_package=params,
        phase_outlet_map=PHASE_OUTLETS,
        energy_balance_type=EnergyBalanceType.none,
        has_heat_transfer=False,
        has_pressure_change=False,
    )
    fs.add_component(name, flash)
    inlet = flash.control_volume.properties_in[0]
    outlet_state = flash.control_volume.properties_out[0]
    add_object_reference(flash, "temperature", inlet.temperature)
    add_object_reference(flash, "pressure", inlet.pressure)
    flash.isothermal = pe.Constraint(expr=outlet_state.temperature == inlet.temperature)
    if name == "decarbonation":
        # Report the inlet inventories as electroneutral species.
        rates = {k: inlet.flow_mol_comp[k] * u.s for k in params.component_list}
        species = neutral_species(rates)
        flash.feed_mol_comp = pe.Expression(
            engine.component_ids,
            rule=lambda b, j: species.get(j, 0 * u.mol),
        )
    else:
        flash.feed_mol_comp = pe.Var(
            engine.component_ids,
            initialize=params.feed_start,
            bounds=(0, None),
            units=u.mol,
        )
        rates = inventories(flash.feed_mol_comp)
        flash.feed_basis = pe.Constraint(
            params.component_list,
            rule=lambda b, j: inlet.flow_mol_comp[j] == rates[j] / u.s,
        )

    # The liquid port supplies the elemental ion totals. Resolve the carbonate
    # and water species for IX on the equilibrium state's true-species basis.
    ions = {
        chem.LI: "lithium",
        chem.NA: "sodium",
        chem.K: "potassium",
        chem.CL: "chloride",
    }

    def liquid_amount(b, j):
        if j in ions:
            return b.liq_outlet.flow_mol_comp[0, ions[j]] * u.s
        return outlet_state.flow_mol_phase_comp_true["Liq", j] * u.s

    flash.liquid_mol_comp = pe.Expression(engine.component_ids, rule=liquid_amount)
    gas = {chem.W: "water_equivalent", chem.GAS: "carbon"}
    flash.vapor_mol_comp = pe.Expression(
        gas, rule=lambda b, j: b.vap_outlet.flow_mol_comp[0, gas[j]] * u.s
    )
    # The solid port carries two Li equivalents per mole of Li2CO3.
    flash.solid_mol_comp = pe.Expression(
        ["Li2CO3"], rule=lambda b, j: b.sol_outlet.flow_mol_comp[0, "lithium"] * u.s / 2
    )
    flash.liquid_volume_m3 = pe.Expression(
        expr=sum(flash.liquid_mol_comp.values()) / outlet_state.dens_mol_liq
    )

    def seed():
        for state in (inlet, outlet_state):
            state.temperature.set_value(inlet.temperature.value)
            state.pressure.set_value(inlet.pressure.value)
            for j, amount in rates.items():
                state.flow_mol_comp[j].set_value(pe.value(amount / u.s))
            state.seed_equilibrium()

    flash.seed_properties = seed
    return flash


def delta_temperature_chen_callback(b):
    r"""Chen (1987) approximation of the log-mean temperature difference.

    .. math::

        \Delta T = \left(\Delta T_1 \Delta T_2 \frac{\Delta T_1 + \Delta T_2}{2}\right)^{1/3}
    """
    dt1, dt2 = b.delta_temperature_in, b.delta_temperature_out

    @b.Expression(b.flowsheet().time)
    def delta_temperature(b, t):
        return (dt1[t] * dt2[t] * (dt1[t] + dt2[t]) / 2) ** (1 / 3)


def add_native_economizer(fs, liquor_species):
    """Join the polished liquor to the decarbonation inlet through a HeatExchanger.

    Each side's liquor keeps the liquid volume it had leaving its flash, so the
    heat capacity rate of a side is 4.18 MJ/(m3 K) times that volumetric flow.
    The hot side stays fixed until ``add_native_mother_return`` connects it.
    """
    cold, ix, hot = fs.bicarbonation, fs.ix_polishing, fs.decarbonation
    cold_props, hot_props = fs.bicarbonation_properties, fs.decarbonation_properties
    fs.economizer = hx = HeatExchanger(
        hot_side={"property_package": hot_props},
        cold_side={"property_package": cold_props},
        delta_temperature_callback=delta_temperature_chen_callback,
    )
    hx.overall_heat_transfer_coefficient.fix(HEAT_TRANSFER_COEFFICIENT)
    # Countercurrent approaches stay positive; effectiveness <= 0.97 keeps them
    # above about 1.5 K, so the bound only guards the Chen cube root.
    for var in (hx.delta_temperature_in, hx.delta_temperature_out):
        var.setlb(1e-3)
    hot_in, hot_out = hx.hot_side.properties_in, hx.hot_side.properties_out
    cold_in = hx.cold_side.properties_in
    hx.effectiveness = pe.Var(fs.time, initialize=0.7, bounds=(0.01, 0.97))
    hx.effectiveness_eq = pe.Constraint(
        fs.time,
        rule=lambda b, t: hot_out[t].temperature
        == hot_in[t].temperature
        - b.effectiveness[t] * (hot_in[t].temperature - cold_in[t].temperature),
    )
    for flash, props in ((cold, cold_props), (hot, hot_props)):
        props.vol_mol_liq.unfix()
        flash.volume_basis = pe.Constraint(
            expr=props.vol_mol_liq
            * sum(flash.liq_outlet.flow_mol_comp[0, k] for k in props.component_list)
            * u.s
            == u.convert(flash.liquid_volume_m3, to_units=u.cm**3)
        )
    polished = inventories({i: ix.species_mol_out[0, i] for i in liquor_species})
    outlet(
        ix,
        "liquor_state",
        flow_mol_comp={k: x / u.s for k, x in polished.items()},
        temperature=cold.temperature,
        pressure=cold.pressure,
    )
    fs.polished_liquor = Arc(source=ix.liquor_state, destination=hx.cold_side_inlet)
    preheated = connect(
        fs, "preheated_liquor", hx.cold_side_outlet, hot, "preheated_feed"
    )
    inlet = hot.control_volume.properties_in[0]
    hot.feed_rate = pe.Constraint(
        hot_props.component_list,
        rule=lambda b, k: preheated.flow_mol_comp[0, k] == inlet.flow_mol_comp[k],
    )
    hot.feed_volume_m3 = pe.Expression(
        expr=u.convert(
            cold_props.vol_mol_liq
            * sum(inlet.flow_mol_comp[k] for k in hot_props.component_list)
            * u.s,
            to_units=u.m**3,
        )
    )
    fix_state_vars(hot_in)
    return hx


def initialize_economizer(hx):
    """Solve the exchanger at its inlet states and effectiveness."""
    flags = [fix_state_vars(side.properties_in) for side in (hx.hot_side, hx.cold_side)]
    # The volume bases belong to the flashes; hold them with the effectiveness.
    held = [*hx.effectiveness.values()] + [
        side.config.property_package.vol_mol_liq for side in (hx.hot_side, hx.cold_side)
    ]
    released = [v for v in held if not v.fixed]
    for v in released:
        v.fix()
    for side in (hx.hot_side, hx.cold_side):
        for t in side.properties_in:
            source, target = side.properties_in[t], side.properties_out[t]
            for name, var in source.define_state_vars().items():
                for k, data in var.items():
                    getattr(target, name)[k].set_value(data.value)
    try:
        result = get_solver().solve(hx)
    finally:
        for v in released:
            v.unfix()
        for side, flag in zip((hx.hot_side, hx.cold_side), flags, strict=True):
            revert_state_vars(side.properties_in, flag)
    if not pe.check_optimal_termination(result):
        raise InitializationError(f"{hx.name} failed to initialize.")


def _set_volume_basis(flash, props):
    """Set ``vol_mol_liq`` from the liquid leaving ``flash`` at its current state."""
    total = sum(pe.value(x) for x in flash.liq_outlet.flow_mol_comp.values())
    props.vol_mol_liq.set_value(1e6 * pe.value(flash.liquid_volume_m3) / total)


def initialize_native_liquor(fs):
    """Initialize the polished liquor, economizer and decarbonation feed in flow order."""
    cold, hx, hot = fs.bicarbonation, fs.economizer, fs.decarbonation
    _set_volume_basis(cold, fs.bicarbonation_properties)
    propagate_state(fs.polished_liquor)
    if fs.component("mother_liquor") is None:
        # Start the unconnected hot side from the cold liquor at the hot conditions.
        for t, state in hx.hot_side.properties_in.items():
            source = hx.cold_side.properties_in[t]
            for k, var in state.flow_mol_comp.items():
                var.set_value(source.flow_mol_comp[k].value)
            state.temperature.set_value(hot.temperature.value)
            state.pressure.set_value(hot.pressure.value)
    else:
        _set_volume_basis(hot, fs.decarbonation_properties)
        propagate_state(fs.mother_liquor)
    initialize_economizer(hx)
    propagate_state(fs.preheated_liquor)
    inlet = hot.control_volume.properties_in[0]
    for k, c in hot.feed_rate.items():
        calculate_variable_from_constraint(inlet.flow_mol_comp[k], c)
    hot.seed_properties()


def _liquor_view(fs, port, props):
    """Hourly volume and mol/L concentrations of a liquor port at its source volume."""
    f = {k: port.flow_mol_comp[0, k] / RATE for k in props.component_list}
    litres = props.vol_mol_liq / (1000 * u.cm**3 / u.mol) * sum(f.values())
    k, cl = f.get("potassium", 0), f.get("chloride", 0)
    charge = f["lithium"] + f["sodium"] + k - cl
    return {
        "liquid_m3_h": fs.bicarbonation.circulation * litres,
        "li_mol_l": f["lithium"] / litres,
        "na_mol_l": f["sodium"] / litres,
        "k_mol_l": k / litres,
        "cl_mol_l": cl / litres,
        "water_equiv_mol_l": f["water_equivalent"] / litres,
        "excess_co2_mol_l": (f["carbon"] - charge / 2) / litres,
    }


def add_native_mother_return(fs, retained):
    """Return the ``retained`` fraction of the decarbonation liquor through the economizer.

    Returns the cooled recycle as a view with the volume and concentration
    members of the bicarbonation ``recycle_in`` stream, and the returned
    species in mol/h keyed like the concentrations.
    """
    cold, hx, hot = fs.bicarbonation, fs.economizer, fs.decarbonation
    liquid = hot.liq_outlet.flow_mol_comp
    outlet(
        hot,
        "mother_outlet",
        flow_mol_comp={
            k: liquid[0, k] * retained
            for k in fs.decarbonation_properties.component_list
        },
        temperature=hot.temperature,
        pressure=hot.pressure,
    )
    fs.mother_liquor = Arc(source=hot.mother_outlet, destination=hx.hot_side_inlet)
    for state in hx.hot_side.properties_in.values():
        for var in state.define_state_vars().values():
            var.unfix()
    initialize_native_liquor(fs)
    hot_props = fs.decarbonation_properties
    view(hx, "hot_feed", **_liquor_view(fs, hx.hot_side_inlet, hot_props))
    cooled = connect(fs, "cooled_mother", hx.hot_side_outlet, cold, "recycle_feed")
    batches = 1000 * cold.circulation
    f = {
        k: batches * cooled.flow_mol_comp[0, k] / RATE for k in hot_props.component_list
    }
    k, cl = f.get("potassium", 0), f.get("chloride", 0)
    charge = f["lithium"] + f["sodium"] + k - cl
    returned = {
        "Li": f["lithium"],
        "Na": f["sodium"],
        "K": k,
        "Cl": cl,
        "water_equiv": f["water_equivalent"],
        "excess_co2": f["carbon"] - charge / 2,
    }
    return view(cold, "recycle_in", **_liquor_view(fs, cooled, hot_props)), returned
