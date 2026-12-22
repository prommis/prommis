#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""
Tests for the lithium carbonate finishing unit models.

The reference values are solutions of the Mars Hill carbonate finishing model
(``prommis.produced_water.finishing``) at its optimum and at its fixed baseline
operating point.
"""

import math
from io import StringIO
from types import SimpleNamespace

import pyomo.environ as pyo
from pyomo.network import Arc, Port
from pyomo.opt import SolverResults
from pyomo.util.check_units import assert_units_consistent

from idaes.core import FlowsheetBlock
from idaes.core.initialization import InitializationStatus
from idaes.core.scaling import get_scaling_factor, set_scaling_factor
from idaes.core.solvers import get_solver
from idaes.core.util.exceptions import ConfigurationError, InitializationError
from idaes.core.util.model_statistics import degrees_of_freedom

import pytest

from prommis.produced_water.finishing_units import (
    IonExchangePolisher,
    SensibleEconomizer,
    SolidDryer,
    SolidWasher,
)

FEED_T_Y = 17373.584846900623
GATE_USD_T = 15563.472102627718
OPERATING_HOURS = 8500.0
CRUDE_KG_H = FEED_T_Y * 1000 / OPERATING_HOURS
_NACL = 1.6212468660117156
MOTHER = {
    "Na": 1.7712734983582559 * _NACL / 1.0955364965041392,
    "K": 0.01,
    "Cl": _NACL + 0.01,
}
HARDNESS = {"Ca": CRUDE_KG_H * 0.00012, "Mg": CRUDE_KG_H * 0.00008}
SPECIES = ["water", "lithium-cation", "sodium-cation"]
LIQUOR = {"water": 0.0551, "lithium-cation": 0.0016, "sodium-cation": 2.5e-05}

# Temperatures in degrees C, concentrations in mol/L
CASES = {
    "optimum": {
        "tc": 15.000000052531137,
        "th": 80.00000005697844,
        "effectiveness": 0.9699999998037567,
        "crystal": 2005.1330673771395,
        "liquid": 34.63070122482799,
        "conc": {
            "Li": 0.3964111061580064,
            "Na": 0.03713986486224959,
            "K": 0.00010086632720898928,
            "Cl": 0.016453788014577485,
            "water_equiv": 53.53075978482359,
            "excess_co2": 0.17128491410079164,
        },
        "product": 2008.5782396818047,
        "purity": 0.999752359655252,
        "ppm": {
            "Na": 99.97523596206698,
            "K": 0.46175743508027917,
            "Cl": 68.30178217865833,
            "Ca": 1.2208307070058193,
            "Mg": 0.8138871380038796,
            "carbonate": 76.86685132720885,
        },
        "hot_out": 16.95000006542037,
        "approach": 1.9500000128892316,
        "duty": 9126.886675880167,
        "trim": 282.27484754937086,
    },
    "baseline": {
        "tc": 25.0,
        "th": 90.0,
        "effectiveness": 0.85,
        "crystal": 1886.501468917123,
        "liquid": 40.893588015375855,
        "conc": {
            "Li": 0.5184939059820093,
            "Na": 0.011022170634869648,
            "K": 2.993456960421031e-05,
            "Cl": 0.0048830672852281,
            "water_equiv": 53.06955652829831,
            "excess_co2": 0.24743019355257,
        },
        "product": 1890.7410479797857,
        "purity": 0.9999220358006662,
        "ppm": {
            "Na": 29.659484552665766,
            "K": 0.1369887990865874,
            "Cl": 20.262974465157125,
            "Ca": 1.297136996498021,
            "Mg": 0.8647579976653476,
            "carbonate": 25.742856522790678,
        },
        "hot_out": 34.75,
        "approach": 9.750000000000002,
        "duty": 9444.169684210976,
        "trim": 1666.6181795666428,
    },
}


def _flowsheet():
    m = pyo.ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    return m


def _feed(fs, name, destination, **values):
    """Connect a stream of fixed values to a unit inlet port with an Arc."""
    block = pyo.Block()
    fs.add_component(f"{name}_source", block)
    port = Port()
    block.add_component("outlet", port)
    for member, value in values.items():
        target = destination.vars[member]
        index = list(target.keys())
        var = pyo.Var(
            target.index_set(),
            units=pyo.units.get_units(target[index[0]]),
        )
        block.add_component(member, var)
        for key in index:
            sub_key = key[1] if isinstance(key, tuple) else None
            var[key].fix(value if sub_key is None else value[sub_key])
        port.add(var, member)
    fs.add_component(name, Arc(source=port, destination=destination))


def _solve(m):
    pyo.TransformationFactory("network.expand_arcs").apply_to(m)
    assert_units_consistent(m)
    assert degrees_of_freedom(m) == 0
    solver = get_solver("ipopt_v2", {"tol": 1e-10, "bound_relax_factor": 0})
    results = solver.solve(m)
    pyo.assert_optimal_termination(results)


def _exact(value):
    return pytest.approx(value, rel=1e-10)


@pytest.mark.component
def test_cake_washer():
    m = _flowsheet()
    m.fs.washer = SolidWasher()
    _feed(m.fs, "s1", m.fs.washer.inlet, lce_kg_h=CRUDE_KG_H, mother_mol_kg=MOTHER)
    _solve(m)

    washer = m.fs.washer
    residual = 0.105 / 0.895 * (1 - 0.90) * 1.0
    assert pyo.value(washer.residual_liquor_fraction) == _exact(residual)
    assert pyo.value(washer.wash_water_kg_h[0]) == _exact(0.25 * CRUDE_KG_H)
    assert pyo.value(washer.washed_lce_kg_h[0]) == _exact(
        CRUDE_KG_H * (1 - 0.25 * 7.83 / 1000)
    )
    assert pyo.value(washer.wash_loss_kg_h[0]) == _exact(4.001034392683096)
    for ion, molar_mass in (("Na", 22.99), ("K", 39.098), ("Cl", 35.453)):
        assert pyo.value(washer.outlet.impurity_kg_h[0, ion]) == _exact(
            CRUDE_KG_H * residual * MOTHER[ion] * molar_mass / 1000
        )


@pytest.mark.component
def test_ion_exchange_polisher():
    m = _flowsheet()
    m.fs.ix = IonExchangePolisher(liquor_species=SPECIES)
    _feed(m.fs, "s1", m.fs.ix.inlet, volume_m3=1.0e-3, species_mol=LIQUOR)
    for ion, load in HARDNESS.items():
        m.fs.ix.hardness_load_kg_h[0, ion].fix(load)
    _solve(m)

    ix = m.fs.ix
    ca, mg = HARDNESS["Ca"], HARDNESS["Mg"]
    assert pyo.value(ix.sodium_release_kg_h[0]) == _exact(
        2 * (1 - 0.01) * (ca / 40.078 + mg / 24.305) * 22.99
    )
    assert pyo.value(ix.slip_outlet.hardness_kg_h[0, "Ca"]) == _exact(0.01 * ca)
    assert pyo.value(ix.slip_outlet.hardness_kg_h[0, "Mg"]) == _exact(0.01 * mg)
    assert pyo.value(ix.outlet.volume_m3[0]) == _exact(1.0e-3)
    for species, amount in LIQUOR.items():
        assert pyo.value(ix.outlet.species_mol[0, species]) == _exact(amount)


@pytest.mark.component
@pytest.mark.parametrize("name", CASES)
def test_sensible_economizer(name):
    case = CASES[name]
    m = _flowsheet()
    m.fs.hx = SensibleEconomizer(liquor_species=SPECIES)
    hx = m.fs.hx
    _feed(
        m.fs, "hot", hx.hot_inlet, liquid_m3_h=case["liquid"], conc_mol_l=case["conc"]
    )
    _feed(m.fs, "cold", hx.cold_inlet, volume_m3=1.0e-3, species_mol=LIQUOR)
    hx.temperature_hot_in.fix(case["th"] + 273.15)
    hx.temperature_cold_in.fix(case["tc"] + 273.15)
    hx.effectiveness.fix(case["effectiveness"])
    _solve(m)

    assert hx.effectiveness[0].bounds == (0.01, 0.97)
    assert pyo.value(hx.temperature_hot_out[0]) - 273.15 == _exact(case["hot_out"])
    assert pyo.value(hx.approach_temperature[0]) == _exact(case["approach"])
    assert pyo.value(hx.heat_duty[0]) == _exact(case["duty"])
    assert pyo.value(hx.trim_duty[0]) == _exact(case["trim"])
    assert pyo.value(hx.hot_outlet.liquid_m3_h[0]) == _exact(case["liquid"])
    for component, conc in case["conc"].items():
        assert pyo.value(hx.hot_outlet.conc_mol_l[0, component]) == _exact(conc)
    for species, amount in LIQUOR.items():
        assert pyo.value(hx.cold_outlet.species_mol[0, species]) == _exact(amount)


def _feed_dryer(fs, case):
    _feed(
        fs,
        "cake",
        fs.dryer.feed,
        crystal_kg_h=case["crystal"],
        conc_mol_l=case["conc"],
    )


def _check_dryer(dryer, case):
    assert pyo.value(dryer.product_lce_kg_h[0]) == _exact(case["product"])
    assert pyo.value(dryer.product_purity[0]) == _exact(case["purity"])
    assert pyo.value(dryer.product_purity[0]) >= 0.995
    for ion, ppm in case["ppm"].items():
        assert pyo.value(dryer.impurity_ppm[0, ion]) == _exact(ppm)
    for ion, limit in (("Na", 100), ("K", 50), ("Cl", 200)):
        constraint = dryer.grade_constraint[0, ion]
        assert constraint.active
        assert pyo.value(constraint.upper) == limit
        assert pyo.value(constraint.body) <= limit


@pytest.mark.component
@pytest.mark.parametrize("name", CASES)
def test_carbonate_product_dryer(name):
    case = CASES[name]
    m = _flowsheet()
    m.fs.dryer = SolidDryer()
    _feed_dryer(m.fs, case)
    slip = {ion: 0.01 * load for ion, load in HARDNESS.items()}
    _feed(m.fs, "slip", m.fs.dryer.hardness_inlet, hardness_kg_h=slip)
    _solve(m)

    _check_dryer(m.fs.dryer, case)
    assert pyo.value(m.fs.dryer.water_evaporated_kg_h[0]) == _exact(
        case["product"] * 0.105 / 0.895
    )


@pytest.mark.component
@pytest.mark.parametrize("modular", [True, False])
def test_initialize(modular):
    def initialize(unit):
        if modular:
            assert (
                unit.default_initializer().initialize(unit) == InitializationStatus.Ok
            )
        else:
            unit.initialize(solver="ipopt", optarg={"tol": 1e-10})

    case = CASES["optimum"]
    m = _flowsheet()
    m.fs.washer = SolidWasher()
    m.fs.ix = IonExchangePolisher(liquor_species=SPECIES)
    m.fs.hx = SensibleEconomizer(liquor_species=SPECIES)
    m.fs.dryer = SolidDryer(max_Na_mg_kg=1)

    m.fs.washer.crude_lce_kg_h[0].set_value(CRUDE_KG_H)
    initialize(m.fs.washer)
    assert pyo.value(m.fs.washer.washed_lce_kg_h[0]) == _exact(
        CRUDE_KG_H * (1 - 0.25 * 7.83 / 1000)
    )
    assert not m.fs.washer.crude_lce_kg_h[0].fixed

    m.fs.ix.volume_in[0].set_value(2.0)
    initialize(m.fs.ix)
    assert pyo.value(m.fs.ix.volume_out[0]) == _exact(2.0)
    assert not m.fs.ix.volume_in[0].fixed

    m.fs.hx.effectiveness.fix(0.85)
    m.fs.hx.liquid_in[0].set_value(3.0)
    initialize(m.fs.hx)
    assert pyo.value(m.fs.hx.liquid_out[0]) == _exact(3.0)
    assert m.fs.hx.effectiveness[0].fixed
    assert not m.fs.hx.liquid_in[0].fixed

    # An off-specification cake must still initialize
    dryer = m.fs.dryer
    dryer.crystal_kg_h[0].set_value(case["crystal"])
    for ion in ("Li", "Na", "K", "Cl"):
        dryer.conc_mol_l[0, ion].set_value(case["conc"][ion])
    dryer.grade_constraint[0, "K"].deactivate()
    initialize(dryer)
    assert not dryer.grade_constraint[0, "K"].active
    assert pyo.value(dryer.product_lce_kg_h[0]) == _exact(case["product"])
    assert dryer.grade_constraint[0, "Na"].active
    assert pyo.value(dryer.grade_constraint[0, "Na"].body) > 1
    assert not dryer.crystal_kg_h[0].fixed


@pytest.mark.unit
@pytest.mark.parametrize("unit", [IonExchangePolisher, SensibleEconomizer])
def test_liquor_species_required(unit):
    m = _flowsheet()
    with pytest.raises(ConfigurationError, match="liquor_species"):
        m.fs.unit = unit()


@pytest.mark.unit
@pytest.mark.parametrize(
    "unit, config",
    [
        (SolidWasher, {"dynamic": True}),
        (SensibleEconomizer, {"has_holdup": True}),
        (SolidDryer, {"cake_moisture": 1}),
        (SolidWasher, {"wash_ratio": -1}),
        (IonExchangePolisher, {"divalent_slip": 1.01}),
    ],
)
def test_config_domains(unit, config):
    m = _flowsheet()
    with pytest.raises(ValueError, match=next(iter(config))):
        m.fs.unit = unit(**config)


@pytest.mark.unit
@pytest.mark.parametrize("modular", [True, False])
@pytest.mark.parametrize("failure", ["precheck", "solver"])
def test_initialization_rollback(monkeypatch, modular, failure):
    m = _flowsheet()
    m.fs.dryer = dryer = SolidDryer()
    dryer.grade_constraint[0, "K"].deactivate()
    dryer.conc_mol_l[0, "Li"].fix(0.4)
    if failure == "precheck":
        dryer.product_lce_kg_h[0].fix(5)
        message = "Degrees of freedom"
    else:

        def fail_solve(model, **kwargs):
            assert degrees_of_freedom(model) == 0
            assert not model.grade_constraint[0, "Na"].active
            assert not model.purity_constraint[0].active
            model.product_lce_kg_h[0].set_value(42)
            return SolverResults()

        solver = SimpleNamespace(solve=fail_solve)
        monkeypatch.setattr(
            dryer.default_initializer, "_get_solver", lambda self: solver
        )
        message = "fs.dryer failed to initialize"

    with pytest.raises(InitializationError, match=message):
        if modular:
            dryer.default_initializer().initialize(dryer)
        else:
            dryer.initialize_build()
    assert not dryer.crystal_kg_h[0].fixed
    assert dryer.conc_mol_l[0, "Li"].fixed
    assert dryer.purity_constraint[0].active
    assert dryer.grade_constraint[0, "Na"].active
    assert not dryer.grade_constraint[0, "K"].active
    if failure == "solver":
        assert pyo.value(dryer.product_lce_kg_h[0]) == 42


@pytest.mark.unit
def test_scaling():
    m = _flowsheet()
    m.fs.washer = SolidWasher(displacement=1)
    m.fs.ix = ix = IonExchangePolisher(liquor_species=SPECIES)
    m.fs.hx = SensibleEconomizer(liquor_species=SPECIES)
    m.fs.dryer = SolidDryer()
    ix.hardness_load_kg_h[0, "Mg"].set_value(0)
    ix.species_mol_in[0, "water"].set_value(55)
    trace = ix.species_mol_in[0, "sodium-cation"]
    trace.set_value(2.5e-5)
    set_scaling_factor(trace, 200)
    set_scaling_factor(ix.volume_eq[0], 100)
    for unit in (m.fs.washer, ix, m.fs.hx, m.fs.dryer):
        unit.default_scaler().scale_model(unit)
        for component in unit.component_data_objects((pyo.Var, pyo.Constraint)):
            factor = get_scaling_factor(component)
            assert math.isfinite(factor) and factor > 0
    assert get_scaling_factor(ix.volume_eq[0]) == 100
    assert get_scaling_factor(trace) == 200
    assert get_scaling_factor(ix.species_mol_out[0, "sodium-cation"]) == 200
    ix.default_scaler(overwrite=True).scale_model(ix)
    assert get_scaling_factor(ix.volume_eq[0]) == 1
    assert get_scaling_factor(ix.species_mol_out[0, "water"]) == 1 / 55
    assert get_scaling_factor(trace) == 1 / 2.5e-5
    assert get_scaling_factor(m.fs.washer.impurity_kg_h[0, "Na"]) == 1


@pytest.mark.unit
def test_reports():
    m = pyo.ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False, time_set=[0, 1])
    m.fs.washer = SolidWasher()
    m.fs.ix = IonExchangePolisher(liquor_species=SPECIES)
    m.fs.hx = SensibleEconomizer(liquor_species=SPECIES)
    m.fs.dryer = SolidDryer()

    def check(unit, var, row, column, units, key):
        var.set_value(7.5)
        table = unit._get_stream_table_contents(time_point=1)
        assert table.loc[row, column] == 7.5
        assert table.loc[row, "Units"] == units
        report = StringIO()
        unit.report(ostream=report, time_point=1)
        assert key in report.getvalue()
        assert row in report.getvalue()

    check(
        m.fs.washer,
        m.fs.washer.impurity_kg_h[1, "K"],
        "impurity_kg_h K",
        "Outlet",
        "kg/h",
        "Wash loss",
    )
    check(
        m.fs.ix,
        m.fs.ix.species_mol_out[1, "water"],
        "species_mol water",
        "Outlet",
        "mol",
        "Sodium release",
    )
    check(
        m.fs.hx,
        m.fs.hx.liquid_in[1],
        "liquid_m3_h",
        "Hot inlet",
        "m**3/h",
        "Heat recovered",
    )
    check(
        m.fs.dryer,
        m.fs.dryer.hardness_kg_h[1, "Mg"],
        "hardness_kg_h Mg",
        "Hardness",
        "kg/h",
        "Product purity",
    )
    assert list(m.fs.dryer._get_stream_table_contents().columns) == [
        "Units",
        "Feed",
        "Hardness",
    ]
    performance = m.fs.hx._get_performance_contents(time_point=1)
    assert performance["vars"]["Effectiveness"] is m.fs.hx.effectiveness[1]
    assert performance["exprs"]["Heat recovered"] is m.fs.hx.heat_duty[1]
    assert (
        performance["params"]["Volumetric heat capacity"]
        is m.fs.hx.volumetric_heat_capacity
    )


@pytest.mark.component
@pytest.mark.parametrize("name", CASES)
def test_matches_finishing_flowsheet(name):
    """Drive the units with a solved finishing flowsheet and compare results."""
    pytest.importorskip("epcsaft")
    pytest.importorskip("epcsaft_pse")
    # pylint: disable-next=import-outside-toplevel
    from prommis.produced_water import finishing, finishing_flash

    # The algebraic economizer belongs to the reactive-flash finishing train.
    reference = finishing.build_model(
        FEED_T_Y,
        GATE_USD_T,
        MOTHER,
        flash_builder=finishing_flash.add_reactive_flash,
    )
    ref = reference.fs
    if name == "baseline":
        for var, value in (
            (ref.bicarbonation.tc, 25),
            (ref.decarbonation.th, 90),
            (ref.bicarbonation.pc, 2.0),
            (ref.decarbonation.excess, 0.2),
            (ref.decarbonation.bleed, 0.16),
            (ref.economizer.hx, 0.85),
        ):
            var.fix(value)
    row = finishing.solve_model(reference)[0]

    cold_feed = ref.ix_polishing.feed.vars
    species = [key for key in cold_feed if key != "volume_m3"]
    volume = pyo.value(cold_feed["volume_m3"])
    amounts = {key: pyo.value(cold_feed[key]) for key in species}
    hot_feed = ref.economizer.hot_feed.vars
    crystal = pyo.value(
        1000
        * ref.bicarbonation.circulation
        * ref.decarbonation.hot.outputs["solid_amount", "Li2CO3"]
        * 0.07389
        / pyo.units.mol
    )
    live = {
        "crystal": crystal,
        "conc": {
            key: pyo.value(hot_feed[f"{key.lower()}_mol_l"])
            for key in CASES[name]["conc"]
        },
        "product": row["dry_product_kg_h"],
        "purity": row["purity_pct"] / 100,
        "ppm": {key: row[f"{key}_ppm"] for key in CASES[name]["ppm"]},
    }

    m = _flowsheet()
    m.fs.washer = SolidWasher()
    m.fs.ix = IonExchangePolisher(liquor_species=species)
    m.fs.hx = SensibleEconomizer(liquor_species=species)
    m.fs.dryer = SolidDryer()
    _feed(m.fs, "crude", m.fs.washer.inlet, lce_kg_h=CRUDE_KG_H, mother_mol_kg=MOTHER)
    _feed(m.fs, "filtrate", m.fs.ix.inlet, volume_m3=volume, species_mol=amounts)
    for ion, load in HARDNESS.items():
        m.fs.ix.hardness_load_kg_h[0, ion].fix(load)
    m.fs.polished = Arc(source=m.fs.ix.outlet, destination=m.fs.hx.cold_inlet)
    _feed(
        m.fs,
        "mother",
        m.fs.hx.hot_inlet,
        liquid_m3_h=pyo.value(hot_feed["liquid_m3_h"]),
        conc_mol_l=live["conc"],
    )
    m.fs.hx.temperature_hot_in.fix(row["hot_C"] + 273.15)
    m.fs.hx.temperature_cold_in.fix(row["cold_C"] + 273.15)
    m.fs.hx.effectiveness.fix(row["sensible_recovery"])
    _feed_dryer(m.fs, live)
    m.fs.slip = Arc(source=m.fs.ix.slip_outlet, destination=m.fs.dryer.hardness_inlet)
    _solve(m)

    assert pyo.value(m.fs.washer.wash_loss_kg_h[0]) == _exact(row["wash_loss_kg_h"])
    assert pyo.value(m.fs.hx.approach_temperature[0]) == _exact(row["hx_approach_K"])
    assert pyo.value(m.fs.hx.heat_duty[0]) == _exact(
        pyo.value(ref.economizer.recovered_MJ_h)
    )
    assert pyo.value(m.fs.hx.trim_duty[0]) == _exact(
        pyo.value(ref.economizer.trim_MJ_h)
    )
    for key, amount in amounts.items():
        assert pyo.value(m.fs.hx.cold_outlet.species_mol[0, key]) == _exact(amount)
    _check_dryer(m.fs.dryer, live)

    # Washer carryover plus resin sodium closes the finishing recycle inventory
    recycle = ref.bicarbonation.recycle_in.vars
    for ion, molar_mass, count in (
        ("Na", 22.99, ref.bicarbonation.na),
        ("K", 39.098, ref.bicarbonation.k),
        ("Cl", 35.453, ref.bicarbonation.cl),
    ):
        returned = 1000 * recycle["liquid_m3_h"] * recycle[f"{ion.lower()}_mol_l"]
        inventory = pyo.value(1000 * count * ref.bicarbonation.circulation - returned)
        carried = pyo.value(m.fs.washer.impurity_kg_h[0, ion])
        if ion == "Na":
            carried += pyo.value(m.fs.ix.sodium_release_kg_h[0])
        assert carried == pytest.approx(inventory * molar_mass / 1000, rel=1e-8)
