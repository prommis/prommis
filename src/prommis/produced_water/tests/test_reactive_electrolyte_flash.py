#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Tests for the ePC-SAFT reactive electrolyte flash against the finishing flashes."""

import math
import subprocess
import sys
import textwrap
from io import StringIO

import pyomo.environ as pe
from pyomo.network import Arc

from idaes.core import FlowsheetBlock
from idaes.core.scaling import get_scaling_factor, set_scaling_factor
from idaes.core.util.exceptions import ConfigurationError
from idaes.core.util.initialization import propagate_state
from idaes.core.util.model_statistics import degrees_of_freedom

import pytest

from prommis.produced_water.reactive_electrolyte_flash import ReactiveElectrolyteFlash

# Finishing operating point: cold bicarbonation and hot decarbonation.
COLD_C, COLD_BAR, HOT_C, HOT_EXCESS_BAR = 25.0, 2.0, 90.0, 0.2
NA, CL, K = 0.025, 0.015, 0.0002
SOLID = "Li2CO3"
# Element (Li, C) content of each species carrying either element.
ELEMENTS = {
    "lithium-cation": (1, 0),
    "carbonate-anion": (0, 1),
    "carbon-dioxide": (0, 1),
    "bicarbonate-anion": (0, 1),
}
SOLID_ELEMENTS = (2, 1)


@pytest.fixture(scope="module")
def chemistry():
    li = pytest.importorskip("epcsaft.examples.li_bicarbonate.model")
    pytest.importorskip("epcsaft_pse")

    model, problem = li.case(
        COLD_C + 273.15,
        COLD_BAR * 1e5,
        interaction=0.2872902673678629,  # Finishing fit at the reference point
        nacl=NA,
        kcl=K,
        extended_temperature=True,
    )
    feed = dict.fromkeys(model.component_ids, 0.0)
    feed.update(
        {
            li.W: 1 / model.parameters.molar_masses[0],
            li.LI: 4.0,
            li.GAS: 3.0,
            li.NA: NA,
            li.CL: CL,
            li.K: K,
            li.C: 2 + (NA + K - CL) / 2,
        }
    )
    return model, problem, feed, li


@pytest.fixture(scope="module")
def finishing(chemistry):
    """The cold and hot flashes of the finishing flowsheet at the same point."""
    from prommis.produced_water import finishing_connections, finishing_flash
    from prommis.produced_water.finishing import (
        flashes,
        initialize_liquor,
    )

    m = finishing_connections.finishing_flowsheet()
    fs = m.fs
    flashes(fs, flash_builder=finishing_flash.add_reactive_flash)
    for var, x in [
        (fs.bicarbonation.tc, COLD_C),
        (fs.bicarbonation.pc, COLD_BAR),
        (fs.decarbonation.th, HOT_C),
        (fs.decarbonation.excess, HOT_EXCESS_BAR),
        (fs.bicarbonation.na, NA),
        (fs.bicarbonation.cl, CL),
        (fs.bicarbonation.k, K),
    ]:
        var.fix(x)
    initialize_liquor(fs)
    pe.TransformationFactory("network.expand_arcs").apply_to(m)
    assert degrees_of_freedom(m) == 0
    # Trace ions sit near zero; keep IPOPT from pushing them off the solution.
    result = pe.SolverFactory("ipopt").solve(
        m, options={"tol": 1e-10, "bound_push": 1e-12, "mu_init": 1e-10}
    )
    pe.assert_optimal_termination(result)
    return fs


def build_flash(chemistry, **kwargs):
    model, problem, _, li = chemistry
    return ReactiveElectrolyteFlash(
        model=model,
        problem=problem,
        counter_ion=li.LI,
        identity_component=li.W,
        **kwargs
    )


def solve(m):
    assert degrees_of_freedom(m) == 0
    result = pe.SolverFactory("ipopt").solve(m, options={"tol": 1e-10})
    pe.assert_optimal_termination(result)


def assert_matches(unit, stage, density, li):
    """Compare a flash with a finishing EpcsaftBlock pair at the same state."""
    out = stage.outputs
    for j, v in unit.liquid_mol_comp.items():
        assert pe.value(v) == pytest.approx(
            pe.value(out["phase_comp_amount", ("L", j)]), rel=1e-9, abs=1e-15
        )
    for j in (li.W, li.GAS):
        assert pe.value(unit.vapor_mol_comp[j]) == pytest.approx(
            pe.value(out["phase_comp_amount", ("V", j)]), rel=1e-9
        )
    assert pe.value(unit.solid_mol_comp[SOLID]) == pytest.approx(
        pe.value(out["solid_amount", SOLID]), rel=1e-9
    )
    reference_density = pe.value(density.outputs["density", None])
    assert pe.value(unit.liquid_density.outputs["density", None]) == pytest.approx(
        reference_density, rel=1e-9
    )
    reference_volume = sum(pe.value(v) for v in unit.liquid_mol_comp.values())
    assert pe.value(unit.liquid_volume_m3) == pytest.approx(
        reference_volume / reference_density, rel=1e-9
    )


def assert_li_c_closure(unit):
    def content(amounts, e):
        return sum(ELEMENTS.get(j, (0, 0))[e] * pe.value(v) for j, v in amounts)

    for e in (0, 1):
        feed = content(unit.feed_mol_comp.items(), e)
        out = (
            content(unit.liquid_mol_comp.items(), e)
            + content(unit.vapor_mol_comp.items(), e)
            + SOLID_ELEMENTS[e] * pe.value(unit.solid_mol_comp[SOLID])
        )
        assert out == pytest.approx(feed, rel=1e-10)


@pytest.mark.component
def test_cold_flash_matches_finishing(chemistry, finishing):
    _, _, feed, li = chemistry
    m = pe.ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.cold = build_flash(chemistry)
    cold = m.fs.cold
    for j, x in feed.items():
        cold.feed_mol_comp[j].fix(x)
    cold.temperature.fix(COLD_C + 273.15)
    cold.pressure.fix(COLD_BAR)
    cold.initialize()
    solve(m)

    assert_matches(
        cold, finishing.bicarbonation.cold, finishing.bicarbonation.cold_density, li
    )
    assert_li_c_closure(cold)
    # 2 bar CO2 dissolves about 40 % of the lithium; the rest stays solid.
    dissolved = pe.value(cold.liquid_mol_comp[li.LI]) / feed[li.LI]
    assert dissolved == pytest.approx(0.392, abs=0.005)
    assert pe.value(cold.vapor_mol_comp[li.GAS]) > pe.value(cold.vapor_mol_comp[li.W])
    assert pe.value(cold.liquid_volume_m3) == pytest.approx(1.03e-3, rel=0.01)


@pytest.mark.component
def test_cold_to_hot_arc_matches_finishing(chemistry, finishing):
    _, _, feed, li = chemistry
    from prommis.produced_water.finishing import water_saturation_bar

    m = pe.ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.cold = build_flash(chemistry, feed_composition=feed)
    m.fs.hot = build_flash(chemistry)
    m.fs.liquor = Arc(source=m.fs.cold.liquid_outlet, destination=m.fs.hot.inlet)
    pe.TransformationFactory("network.expand_arcs").apply_to(m)
    cold, hot = m.fs.cold, m.fs.hot
    cold.temperature.fix(COLD_C + 273.15)
    cold.pressure.fix(COLD_BAR)
    hot.temperature.fix(HOT_C + 273.15)
    hot.pressure.fix(water_saturation_bar(HOT_C) + HOT_EXCESS_BAR)
    cold.initialize()
    propagate_state(m.fs.liquor)
    hot.initialize()
    solve(m)

    assert_matches(
        hot, finishing.decarbonation.hot, finishing.decarbonation.hot_density, li
    )
    assert_li_c_closure(hot)
    for j, v in hot.feed_mol_comp.items():
        assert pe.value(v) == pytest.approx(pe.value(cold.liquid_mol_comp[j]))
    # Hot stripping of CO2 precipitates about a third of the lithium.
    precipitated = 2 * pe.value(hot.solid_mol_comp[SOLID])
    assert precipitated / pe.value(hot.feed_mol_comp[li.LI]) == pytest.approx(
        0.668, abs=0.01
    )
    hot.report()


@pytest.mark.component
@pytest.mark.parametrize("has_density", [True, False])
def test_flash_scaling_and_report(chemistry, has_density):
    _, _, feed, li = chemistry
    m = pe.ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.flash = flash = build_flash(chemistry, has_density=has_density)
    for j, amount in feed.items():
        flash.feed_mol_comp[j].fix(amount)
    flash.temperature.fix(COLD_C + 273.15)
    flash.pressure.fix(COLD_BAR)
    flash.initialize()
    assert_li_c_closure(flash)
    set_scaling_factor(flash.pressure, 7)
    flash.default_scaler().scale_model(flash)
    assert get_scaling_factor(flash.pressure) == 7
    flash.default_scaler(overwrite=True).scale_model(flash)
    assert get_scaling_factor(flash.pressure) == 1 / COLD_BAR
    for var in flash.component_data_objects(pe.Var, descend_into=False):
        factor = get_scaling_factor(var)
        assert math.isfinite(factor) and factor > 0
    assert get_scaling_factor(flash.feed_mol_comp[li.K]) > get_scaling_factor(
        flash.feed_mol_comp[li.W]
    )
    table = flash._get_stream_table_contents()
    assert table.loc[li.W, "Units"] == "mol"
    assert table.loc[li.W, "Inlet"] == feed[li.W]
    assert table.loc[SOLID, "Solid Outlet"] == pytest.approx(
        1.215294360472581, rel=1e-9
    )
    report = StringIO()
    flash.report(ostream=report)
    assert "Solid Li2CO3" in report.getvalue()
    assert ("Liquid volume" in report.getvalue()) == has_density
    if has_density:
        assert pe.value(flash.liquid_volume_m3) == pytest.approx(
            0.0010333101333070234, rel=1e-9
        )
        assert str(pe.units.get_units(flash.liquid_volume_m3)) == "m**3"


@pytest.mark.component
def test_import_and_build_without_epcsaft():
    script = textwrap.dedent("""
        import sys
        for package in ("epcsaft", "epcsaft_pse", "reaktoro", "watertap"):
            sys.modules[package] = None
        import pyomo.environ as pe
        from idaes.core import FlowsheetBlock
        from prommis.produced_water.reactive_electrolyte_flash import ReactiveElectrolyteFlash
        from prommis.produced_water.finishing_units import (
            SolidWasher, IonExchangePolisher, SensibleEconomizer, SolidDryer,
        )
        m = pe.ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.wash = SolidWasher()
        m.fs.ix = IonExchangePolisher(liquor_species=["water"])
        m.fs.hx = SensibleEconomizer(liquor_species=["water"])
        m.fs.dry = SolidDryer()
        for unit in (m.fs.wash, m.fs.ix, m.fs.hx, m.fs.dry):
            unit.initialize()
        try:
            m.fs.flash = ReactiveElectrolyteFlash()
        except ModuleNotFoundError as exc:
            print(exc)
        """)
    run = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, check=True
    )
    assert "requires the optional epcsaft and epcsaft-pse" in run.stdout


@pytest.mark.unit
@pytest.mark.parametrize(
    "option", [{"derivatives": "second_order"}, {"has_density": "sometimes"}]
)
def test_config_domains_reject_bad_values(option):
    m = pe.ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    with pytest.raises(ValueError):
        m.fs.flash = ReactiveElectrolyteFlash(**option)


@pytest.mark.unit
@pytest.mark.parametrize(
    "option, message",
    [
        ({"liquid_phase": "aqueous"}, "phase 'aqueous'"),
        ({"vapor_species": ("lithium-cation",)}, "vapor species"),
        ({"solid_species": ("LiHCO3",)}, "solids"),
        ({"feed_composition": {"water": 55.5}}, "feed_composition lacks"),
    ],
)
def test_config_rejects_inconsistent_problem(chemistry, option, message):
    m = pe.ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    with pytest.raises(ConfigurationError, match=message):
        m.fs.flash = build_flash(chemistry, **option)
