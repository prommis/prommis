#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Tests for the produced-water lithium solvent-extraction flowsheet."""

import csv
import math
import os
from types import SimpleNamespace

import pyomo.environ as pe

from idaes.core import FlowsheetBlock
from idaes.core.util.diagnostics_tools.diagnostics_toolbox import DiagnosticsToolbox
from idaes.core.util.model_statistics import degrees_of_freedom

import pytest

from prommis.produced_water import produced_water_flowsheet as plant
from prommis.produced_water.paths import REPO_ROOT
from prommis.produced_water.process import strip_and_carbonation

HERE = REPO_ROOT / "mars_hill"


@pytest.mark.unit
def test_retained_full_chain_basis():
    with (HERE / "results/unified_mars_hill/summary.csv").open() as stream:
        cases = {row["case"]: row for row in csv.DictReader(stream)}
    assert int(cases["Square"]["dof"]) == 0
    assert int(cases["All controls"]["dof"]) == 10
    assert round(float(cases["All controls"]["total_usd_t"]), 2) == 16052.79
    assert round(float(cases["Square"]["total_usd_t"])) == 26639


@pytest.mark.unit
def test_operating_window_reports_assays_and_recipe():
    mars = plant.operating_window(plant.BrineFeed.from_site("MarsHill"))
    west = plant.operating_window(plant.BrineFeed.from_site("Westmoreland"))
    with pytest.warns(UserWarning, match="Internal mixer-settler organic recycle"):
        wolf = plant.operating_window(plant.BrineFeed.from_site("115557"))

    assert mars["fresh_li_mg_l"] == pytest.approx(423)
    assert mars["square_recipe"] == {
        "O_A": 1.50,
        "B": 1.0,
        "S": 1.20,
        "strip_aqueous_to_organic": 0.22,
    }
    assert west["fresh_li_mg_l"] == pytest.approx(117)
    assert west["tds_mg_l"] == pytest.approx(48200)
    assert west["square_recipe"]["O_A"] == pytest.approx(0.60683, abs=1e-5)
    assert west["estimated_sites_mol_l"] == pytest.approx(0.040)
    assert west["inside_experimental_sites"]
    assert not west["internal_organic_recycle_assumed"]
    assert west["unrepresented_ions_mol_per_mol_li"]["Ba"] == pytest.approx(
        0.5054, abs=1e-4
    )
    assert wolf["estimated_inlet_li_mg_l"] == pytest.approx(36)
    assert wolf["adjustable"]["inlet_mg_l"][0] == pytest.approx(13.882)
    assert wolf["adjustable"]["fresh_mg_l"][0] == pytest.approx(11.56833, abs=1e-5)
    fresh_floor = wolf["adjustable"]["fresh_mg_l"][0]
    with pytest.warns(UserWarning, match="Internal mixer-settler organic recycle"):
        floor_case = plant.operating_window(
            {"Li": fresh_floor, "Na": 16200, "Ca": 2980, "Mg": 212}
        )
    assert floor_case["square_recipe"]["O_A"] == 0.15
    assert floor_case["square_recipe"]["S"] == 1.50
    assert wolf["square_recipe"]["O_A"] == pytest.approx(0.1556, abs=1e-4)
    assert wolf["estimated_sites_mol_l"] == pytest.approx(0.040)
    assert wolf["internal_organic_recycle_assumed"] is True
    wolf_ions = wolf["unrepresented_ions_mol_per_mol_li"]
    assert {"HCO3", "SO4"} <= wolf_ions.keys()
    with pytest.warns(UserWarning, match="Internal mixer-settler organic recycle"):
        assert (
            plant.operating_window("115557")["unrepresented_ions_mol_per_mol_li"]
            == wolf_ions
        )


@pytest.mark.unit
@pytest.mark.parametrize("ratio", [-1, 2])
def test_operating_window_rejects_invalid_strip_ratio(ratio):
    from prommis.produced_water.extraction.d2ehdtpa_buphen_accounts import OutsideDomain

    settings = {"strip_aqueous_to_organic": ratio}
    window = plant.operating_window("MarsHill", design_point=settings)
    assert window["square_recipe"] is None
    assert "Strip A/O" in window["diagnostic"]
    with pytest.raises(OutsideDomain, match="Strip A/O"):
        plant.build_upstream(design_point=settings)


@pytest.mark.component
def test_wolfcamp_standalone_cascade_reports_internal_recycle():
    pytest.importorskip("epcsaft")
    with pytest.warns(UserWarning, match="Internal mixer-settler organic recycle"):
        model = plant.build_extraction_cascade(
            site="115557", solvent=plant.D2EHDTPA_BUPHEN
        )
    assert pe.value(model.case.decisions["O_A"]) == pytest.approx(0.15)
    assert model.internal_organic_recycle_assumed is True
    with pytest.warns(UserWarning, match="Internal mixer-settler organic recycle"):
        result = plant.solve_extraction_cascade(model)
    assert result["termination"] == "optimal"
    assert result["internal_organic_recycle_assumed"] is True


@pytest.mark.unit
def test_dilute_feed_rejected_before_ipopt(monkeypatch):
    from prommis.produced_water.extraction.d2ehdtpa_buphen_accounts import OutsideDomain

    def unexpected_solver(*_args, **_kw):
        pytest.fail("The outside-domain feed reached the solver")

    monkeypatch.setattr(pe, "SolverFactory", unexpected_solver)
    with pytest.raises(
        OutsideDomain, match=r"12\.0 mg/L.*13\.9.*11\.6 mg/L.*pre-concentrate"
    ):
        plant.build(brine={"Li": 10, "Na": 16200, "Ca": 2980, "Mg": 212})


@pytest.mark.unit
def test_operating_conditions_restore_retained_controls():
    model = pe.ConcreteModel()
    model.buphen = pe.Var(initialize=0.30)
    model.operating_controls = {"B": model.buphen}
    model.operating_basis = {"B": 0.40}
    plant.set_operating_conditions(model)
    assert model.buphen.fixed and pe.value(model.buphen) == 0.40


@pytest.mark.unit
def test_display_results_and_costing(capsys):
    row = {
        "purity_pct": 99.62,
        "Na_ppm": 42.5,
        "overall_pct": 78.4,
        "dof": 10,
        "total_usd_t": 16052.79,
    }
    plant.display_results(row)
    plant.display_costing(row)
    output = capsys.readouterr().out
    assert "99.620 wt% Li2CO3" in output
    assert "16,052.79 USD/t Li2CO3" in output


@pytest.mark.unit
def test_initialize_system_hides_only_record_messages(capfd, monkeypatch):
    def engine_messages():
        os.write(2, b"epcsaft_equilibrium prepared record 3\nengine error\n")

    def nested_engine_messages():
        with plant.equilibrium_output():
            engine_messages()

    monkeypatch.setattr(
        strip_and_carbonation, "seed_equilibrium", lambda fs: engine_messages()
    )
    model = SimpleNamespace(
        fs=SimpleNamespace(),
        initialize_finishing=nested_engine_messages,
    )
    plant.initialize_system(model)
    assert capfd.readouterr().err.splitlines() == ["engine error", "engine error"]


@pytest.mark.unit
def test_brine_feed_and_solvent_system_api():
    mars_hill = plant.BrineFeed.from_site("MarsHill")
    assert mars_hill.ions_mg_l["Li"] == pytest.approx(423.0, rel=1e-2)
    custom = plant.BrineFeed(
        name="SyntheticSmackover",
        ions_mg_l={"Li": 380.0, "Na": 68000.0, "Ca": 34000.0, "Mg": 3500.0},
    )
    raw = custom.to_raw_feed()
    assert raw["site"] == "SyntheticSmackover"
    assert raw["mol"]["Li"] > 0 and raw["mol"]["Cl"] > 0
    assert plant.D2EHDTPA_BUPHEN.stages == 4
    with pytest.raises(ValueError, match="missing required ions"):
        plant.BrineFeed(name="Bad", ions_mg_l={"Li": 300.0}).to_raw_feed()


def _require_finishing_engine():
    pytest.importorskip("epcsaft.examples.li_bicarbonate.model")
    from idaes.models.unit_models.flash import FlashData

    if "phase_outlet_map" not in FlashData.CONFIG:
        pytest.importorskip("epcsaft_pse")


@pytest.mark.component
def test_custom_brine_and_solvent_live_solve(monkeypatch):
    _require_finishing_engine()
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    from dataclasses import replace

    base = plant.BrineFeed.from_site("MarsHill")
    custom_brine = plant.BrineFeed(
        name="CustomSite",
        ions_mg_l=base.ions_mg_l | {"Li": 380.0},
    )
    custom_solvent = replace(
        plant.D2EHDTPA_BUPHEN,
        unit_prices={"BuPhen": 35.0},
    )
    model = plant.build(brine=custom_brine, solvent=custom_solvent)
    plant.set_operating_conditions(model)
    plant.set_scaling(model)
    plant.initialize_system(model)
    plant.solve_system(model)
    plant.add_costing(model)
    row = plant.optimize_model(model)
    assert row["dof"] == 10
    assert row["purity_pct"] >= 99.5
    assert row["Na_ppm"] < 100
    assert row["total_usd_t"] > 0
    streams = plant.stream_table(model, row)
    assert streams[0]["Notes"] == "CustomSite"
    assert isinstance(streams[-1]["Na (kg/h)"], float)


@pytest.mark.component
def test_build_and_solve_extraction_cascade(monkeypatch):
    pytest.importorskip("epcsaft")
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    cascade = plant.build_extraction_cascade(stages=3, O_A=1.8153, B=1.0, S=1.5)
    assert isinstance(cascade.fs, FlowsheetBlock)
    assert len(cascade.fs.stages) == 3
    plant.solve_extraction_cascade(cascade)
    outlet = cascade.fs.stage[3].outlet
    assert pe.value(outlet["lithium-cation"]) > 0


@pytest.mark.component
@pytest.mark.parametrize("physical_water", [False, True])
def test_standalone_westmoreland_uses_assay_and_solvent_stage_count(physical_water):
    pytest.importorskip("epcsaft")
    brine = plant.BrineFeed.from_site("Westmoreland")
    model = plant.build_extraction_cascade(
        brine=brine,
        solvent=plant.SolventSystem(stages=4),
        physical_water=physical_water,
    )
    assert len(model.fs.stages) == 4
    assert "K" not in model.case.physical_feed["physical_feed"]
    assert "potassium-cation" not in model.case.feeds[0]
    assert model.case.feeds[0]["magnesium-cation"] > 0
    water = brine.water_kg_per_l / 0.018016 if physical_water else 55.508
    assert model.case.feeds[0]["water"] == pytest.approx(water)
    window = plant.operating_window(brine, physical_water=physical_water)
    assert window["water_mol_l"] == pytest.approx(water)
    assert model.case.physical_feed["water_mass_basis"] == window["water_mass_basis"]
    assert plant.solve_extraction_cascade(model)["termination"] == "optimal"


@pytest.mark.component
def test_held_requires_its_own_fit():
    pytest.importorskip("epcsaft")
    solvent = plant.SolventSystem(name="D2EHDTPA-Held")
    for builder in (plant.build_extraction_cascade, plant.build_upstream):
        with pytest.raises(ValueError, match="No packaged fit for D2EHDTPA-Held"):
            builder(solvent=solvent)
    with pytest.raises(
        ValueError, match="Unsupported explicit packet .* for D2EHDTPA-Held"
    ):
        plant.build_upstream(
            solvent=plant.SolventSystem(
                name="D2EHDTPA-Held", packet_id="figiel-2025-chloride-activity-refit/2"
            )
        )


@pytest.mark.component
def test_structural_issues(monkeypatch):
    _require_finishing_engine()
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    model = pe.ConcreteModel()
    plant.build_upstream(model)
    plant.add_finishing_package(model)
    plant.set_operating_conditions(model)
    assert isinstance(model.fs, FlowsheetBlock)
    dt = DiagnosticsToolbox(model)
    dt.assert_no_structural_warnings(ignore_evaluation_errors=True)


# Ports that expose a flash's equilibrium batch basis or restate a stream for
# reporting, so they carry no stream of their own.
_REPORTING_PORTS = {
    "fs.bicarbonation.inlet",
    "fs.bicarbonation.liq_outlet",
    "fs.bicarbonation.vap_outlet",
    "fs.bicarbonation.sol_outlet",
    "fs.bicarbonation.filtrate",
    "fs.bicarbonation.recycle_in",
    "fs.ix_polishing.feed",
    "fs.ix_polishing.outlet",
    "fs.economizer.hot_feed",
    "fs.decarbonation.inlet",
    "fs.decarbonation.liq_outlet",
    "fs.decarbonation.vap_outlet",
    "fs.decarbonation.sol_outlet",
    "fs.decarbonation.mother",
    "fs.decarbonation.cake",
}

# Boundary streams that the model carries without a unit port: (source, destination).
_PORTLESS_STREAMS = {
    "conditioner_acid": (None, "fs.mother_liquor_return.conditioner"),
    "conditioner_co2": ("fs.mother_liquor_return.conditioner", None),
    "cake_wash_water": (None, "fs.hot_wash"),
    "wash_filtrate": ("fs.hot_wash", None),
    "finishing_makeup": (None, "fs.bicarbonation"),
    "co2_vent": ("fs.decarbonation", None),
    "finishing_purge": ("fs.decarbonation", None),
    "dryer_vapor": ("fs.product_handling", None),
    "product": ("fs.product_handling", None),
}


# Finishing bleed-return inlets, closed at zero unless the plant is built with that bleed
# destination. The bleed diagram draws the carbonation route.
_BLEED_RETURN_PORTS = {
    "fs.feed_mixer.bleed_return": None,
    "fs.carbonation.mixer.bleed_return": "bleed_return",
}


def _port_data(port):
    return {
        id(data)
        for var in port.vars.values()
        for data in (var.values() if var.is_indexed() else [var])
    }


def _check_drawn_geometry(ax, streams):
    """Check that every drawn stream starts and ends on the units it connects."""
    tol = 0.04
    artists = [*ax.patches, *ax.lines]
    drawn = {}
    for key in streams:
        arrow = next(a for a in ax.patches if a.get_gid() == key)
        # pylint: disable-next=protected-access
        points = [tuple(p) for p in arrow._posA_posB]
        for line in (a for a in ax.lines if a.get_gid() == key):
            points = [tuple(p) for p in line.get_xydata()] + points[1:]
        drawn[key] = points

    def on_unit(point, path):
        patch = next(a for a in artists if a.get_gid() == path)
        box = patch.get_path().transformed(patch.get_patch_transform()).get_extents()
        x, y = point
        inside = box.x0 - tol <= x <= box.x1 + tol and box.y0 - tol <= y <= box.y1 + tol
        deep = box.x0 + tol < x < box.x1 - tol and box.y0 + tol < y < box.y1 - tol
        return inside and not deep

    def on_tee(point, key, end):
        # A branch may join, or leave, another stream of the same destination or source.
        x, y = point
        return any(
            min(a[0], b[0]) - tol <= x <= max(a[0], b[0]) + tol
            and min(a[1], b[1]) - tol <= y <= max(a[1], b[1]) + tol
            for other, points in drawn.items()
            if other != key
            and getattr(streams[other], end) == getattr(streams[key], end)
            for a, b in zip(points, points[1:])
        )

    for key, stream in streams.items():
        for end, point in (("src", drawn[key][0]), ("dst", drawn[key][-1])):
            path = getattr(stream, end)
            if path is not None:
                assert on_unit(point, path) or on_tee(point, key, end), (key, end)


@pytest.mark.component
def test_pfd_unit_and_arc_parity(monkeypatch):
    pytest.importorskip("epcsaft.examples.li_bicarbonate.model")
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    from pyomo.network import Arc, Port

    import matplotlib.pyplot as plt

    from prommis.produced_water import native_flowsheet, plotting

    fallback_units = {}
    reporting_ports = _REPORTING_PORTS
    solid_port = "fs.carbonation.reactor.sol_outlet"
    if not native_flowsheet.SUPPORTED:
        pytest.importorskip("epcsaft_pse")
        fallback_units = {
            "fs.carbonation.reactor": "Precipitator",
            "fs.bicarbonation": "ReactiveElectrolyteFlash",
            "fs.decarbonation": "ReactiveElectrolyteFlash",
            "fs.economizer": "SensibleEconomizer",
        }
        reporting_ports = reporting_ports | {
            "fs.bicarbonation.solid_outlet",
            "fs.bicarbonation.vapor_outlet",
            "fs.decarbonation.liquid_outlet",
            "fs.decarbonation.solid_outlet",
            "fs.decarbonation.vapor_outlet",
        }
        solid_port = "fs.carbonation.reactor.precipitate_outlet"

    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    model = plant.build()
    registry = plotting.PFD_UNIT_REGISTRY

    def owning_unit(block):
        while block is not None and block.name not in registry:
            block = block.parent_block()
        return None if block is None else block.name

    # Each unit's class and library are read from the built model.
    units = {r["Unit model"]: r for r in plant.unit_inventory(model)}
    assert set(units) == set(registry)
    for name, unit in units.items():
        expected = (
            (fallback_units[name], "PrOMMiS")
            if name in fallback_units
            else (registry[name].cls, registry[name].library)
        )
        assert (unit["Class"], unit["Library"]) == expected, name
    # Starred cards identify PrOMMiS unit models in the native diagram.
    assert {p for p, u in registry.items() if u.new_unit} == {
        name
        for name in units.keys() - fallback_units.keys()
        if any(
            c.__module__.startswith("prommis.produced_water.unit_models.")
            for c in type(model.find_component(name)).__mro__
        )
    }

    arcs = {
        a.name: a
        for a in model.fs.component_data_objects(Arc, descend_into=True, active=None)
    }
    streams = {k: s for k, s in plotting.PFD_STREAMS.items() if s.arc}
    assert set(arcs) == set(streams)
    for name, arc in arcs.items():
        for port, drawn in (
            (arc.source, streams[name].src),
            (arc.destination, streams[name].dst),
        ):
            # Flowsheet-level boundary ports (fs.crude_cake) have no owning unit.
            assert owning_unit(port.parent_block()) in (drawn, None), name
            assert drawn in registry, name
    # fs.crude_cake restates the Carbonator precipitate.
    assert streams["fs.crude_feed"].src == "fs.carbonation.reactor"
    assert (
        registry["fs.carbonation.reactor"].cls,
        registry["fs.carbonation.reactor"].library,
    ) == ("Flash", "IDAES")
    assert arcs["fs.crude_feed"].source is model.fs.crude_cake

    # Every unit port that no Arc reaches is drawn as a boundary or linked stream.
    ports = {
        p.name: p
        for name in units
        for p in model.find_component(name).component_data_objects(
            Port, descend_into=False
        )
    }
    joined = [_port_data(p) for a in arcs.values() for p in (a.source, a.destination)]
    open_ports = {
        name
        for name, port in ports.items()
        if not any(_port_data(port) <= data for data in joined)
    }
    carried = {p: s for s in plotting.PFD_STREAMS.values() for p in s.ports}
    carried[solid_port] = carried.pop("fs.carbonation.reactor.sol_outlet")
    assert open_ports - reporting_ports == set(carried) | set(_BLEED_RETURN_PORTS)
    # pylint: disable-next=protected-access
    with_bleed = {p: s.key for s in plotting._streams(True) for p in s.ports}
    for name, key in _BLEED_RETURN_PORTS.items():
        port = ports[name]
        assert all(
            v.fixed and v.value == 0 for v in port.vars["flow_mol_comp"].values()
        )
        assert name not in carried and with_bleed.get(name) == key, name
    for name, stream in carried.items():
        assert owning_unit(ports[name].parent_block()) in (stream.src, stream.dst), name
    assert {
        k: (s.src, s.dst)
        for k, s in plotting.PFD_STREAMS.items()
        if not s.arc and not s.ports
    } == _PORTLESS_STREAMS

    for bleed in (False, True):
        fig, ax = plotting.plot_flowsheet(show_bleed_return=bleed, show=False)
        # pylint: disable-next=protected-access
        expected = {s.key: s for s in plotting._streams(bleed)}
        drawn = {a.get_gid() for a in [*ax.patches, *ax.lines]} - {None}
        assert drawn == set(registry) | set(expected)
        _check_drawn_geometry(ax, expected)
        plt.close(fig)


@pytest.mark.component
@pytest.mark.parametrize(
    ("destination", "fraction", "expected"),
    [("none", 0, 16052.79), ("carbonation", 1, 15873.10)],
)
def test_live_full_chain(destination, fraction, expected, monkeypatch):
    _require_finishing_engine()
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    model, row = plant.main(bleed_return=destination, bleed_return_fraction=fraction)
    assert row["dof"] == 10
    assert row["Na_ppm"] < 100
    assert row["purity_pct"] >= 99.5
    assert round(row["total_usd_t"], 2) == expected
    assert pe.value(
        model.fs.delivered_cost_usd_y / model.fs.finished_t_y
    ) == pytest.approx(expected, abs=0.005)
    summary = plant.costing_summary(model, row)
    assert summary["total_tpc_musd"] > 0
    assert (
        summary["capex_usd_t"] + summary["fom_usd_t"] + summary["vom_usd_t"]
    ) == pytest.approx(row["total_usd_t"], rel=1e-6)
    assert (summary["buphen_vom_usd_t"] + summary["other_vom_usd_t"]) == pytest.approx(
        summary["vom_usd_t"], rel=1e-6
    )
    assert summary["buphen_kg_per_t"] > 0
    streams = plant.stream_table(model, row)
    assert len(streams) == 5
    assert streams[0]["Stream"] == "Raw brine feed"
    assert streams[-1]["Stream"] == "Battery-grade Li2CO3"
    inputs = plant.input_register(model)
    assert len(inputs) >= 30
    assert any("O_A" in item["Input"] for item in inputs)
    assert any("BuPhen" in item["Input"] for item in inputs)
    check_detailed_stream_table(model, row, streams)


@pytest.mark.component
def test_screen_operating_controls(monkeypatch):
    _require_finishing_engine()
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    model = plant.build(square_start=True)
    plant.set_operating_conditions(model)
    plant.set_scaling(model)
    plant.initialize_system(model)
    plant.solve_system(model)
    plant.add_costing(model)

    rows = plant.screen_operating_controls(model)
    assert [r["control"] for r in rows] == list(model.operating_controls)
    savings = {r["control"]: r["savings_usd_t"] for r in rows}
    for r in rows:
        assert round(r["base_usd_t"], 2) == 26638.94
        assert r["base"] == model.operating_basis[r["control"]]
        assert r["lower"] - 1e-8 <= r["optimum"] <= r["upper"] + 1e-8
        assert r["Na_ppm"] < 100 + 1e-6
    assert min(savings.values()) > 0
    assert max(savings, key=savings.get) == "B"
    assert round(savings["B"]) == 8295
    assert (
        round(next(r["opt_usd_t"] for r in rows if r["control"] == "B"), 2) == 18343.90
    )
    # No single control reaches the simultaneous ten-control optimum.
    assert min(r["opt_usd_t"] for r in rows) > 16052.79

    # The square recipe and solution are restored.
    assert degrees_of_freedom(model) == 0
    for name, var in model.operating_controls.items():
        assert var.fixed and pe.value(var) == model.operating_basis[name]
    assert round(plant.solve_system(model)["total_usd_t"], 2) == 26638.94


def check_detailed_stream_table(model, row, streams):
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    table = plant.detailed_stream_table(model, row)
    assert [name.split()[0] for name in table.columns] == [
        f"S{i}" for i in range(1, 13)
    ]
    numbers = [v for v in table.drop(index="Phase").to_numpy().ravel() if v != "—"]
    assert all(isinstance(v, float) and math.isfinite(v) for v in numbers)
    li = {name.split()[0]: kg for name, kg in table.loc["Li flow (kg/h)"].items()}
    li_per_lce = 2 * 6.941 / 73.891
    fs = model.fs
    # Lithium closes over extraction, strip, carbonation, and finishing.
    returned = pe.value(fs.mother_liquor_return.fraction)
    assert li["S1"] + returned * li["S8"] + li["S4"] == pytest.approx(
        li["S2"] + li["S3"], rel=1e-6
    )
    assert li["S3"] == pytest.approx(li["S4"] + li["S5"], rel=1e-6)
    assert li["S6"] == li["S7"]
    finishing_return = fs.component("finishing_return")
    bleed_li = 0.0
    if finishing_return is not None:
        capacity_l_h = model.unified_candidate["objective"]["capacity_m3_h"] * 1000
        bleed_li = pe.value(finishing_return.stream["Li"]) * capacity_l_h * 6.941e-3
    assert li["S7"] + bleed_li == pytest.approx(li["S8"] + li["S9"], rel=1e-4)
    wash_li = row["wash_loss_kg_h"] * li_per_lce
    assert li["S9"] == pytest.approx(li["S11"] + li["S12"] + wash_li, rel=1e-4)
    assert li["S11"] == pytest.approx(row["purge_loss_kg_h"] * li_per_lce, rel=1e-4)
    product = table["S12 Battery-grade Li2CO3"]
    assert product["Li₂CO₃ purity (wt%)"] == row["purity_pct"]
    assert product["Li₂CO₃(s) (kg/h)"] == pytest.approx(row["dry_product_kg_h"])
    assert product["Total mass flow (kg/h)"] == pytest.approx(
        row["dry_product_kg_h"] / (row["purity_pct"] / 100), rel=1e-9
    )
    assert li["S1"] == pytest.approx(streams[0]["Li (kg/h)"], abs=0.01)
    assert table.loc["LiB2A (kg/h)", "S1 Raw brine"] == "—"

    fig, _ = plant.plot_flowsheet(model=model, row=row, title="Solved", show=False)
    texts = {t.get_text() for t in fig.axes[0].texts}
    assert {f"S{i}" for i in range(1, 13)} <= texts
    assert any(f"{row['Na_ppm']:.1f} ppm Na" in t for t in texts)
    plt.close(fig)


@pytest.mark.unit
def test_plotting_helpers_render_without_epcsaft():
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cases = {
        "Baseline": {
            "capex_usd_t": 4000.0,
            "fom_usd_t": 1500.0,
            "vom_usd_t": 10500.0,
            "buphen_vom_usd_t": 6000.0,
            "other_vom_usd_t": 4500.0,
        }
    }
    fig1, _ = plant.plot_cost_breakdown(cases, show=False)
    fig2, _ = plant.plot_purge_tradeoff(
        [
            {"Bleed (%)": 2.0, "Cost (USD/t)": 15800.0, "Na (mg/kg carbonate)": 140.0},
            {"Bleed (%)": 6.0, "Cost (USD/t)": 16053.0, "Na (mg/kg carbonate)": 100.0},
        ],
        show=False,
    )
    fig3, _ = plant.plot_cost_uncertainty([14000.0, 16000.0, 18000.0], show=False)
    fig4, _ = plant.plot_flowsheet(
        highlight=("cold_bicarb", "hot_recryst", "bleed_return"),
        show=False,
    )
    fig5, _ = plant.plot_cost_sensitivity(show=False)
    fig6, _ = plant.plot_cost_waterfall(show=False)
    fig7, _ = plant.plot_buphen_sensitivity(
        {
            "buphen_price_usd_kg": 569.0,
            "buphen_kg_per_t": 13.7,
            "total_usd_t": 16053.0,
        },
        quote=200.0,
        show=False,
    )
    screened = [
        {
            "control": name,
            "base": 1.0,
            "optimum": optimum,
            "lower": 0.5,
            "upper": 2.0,
            "base_usd_t": 26639.0,
            "opt_usd_t": 26639.0 - saving,
            "savings_usd_t": saving,
            "overall_pct": 92.0,
            "Na_ppm": na,
        }
        for name, optimum, saving, na in (
            ("hot_C", 0.5, 100.0, 26.0),
            ("B", 0.6, 8295.0, 27.0),
            ("bleed_fraction", 0.04, 1527.0, 99.98),
        )
    ]
    fig8, ax8 = plant.plot_control_sensitivity(
        screened, simultaneous_usd_t=16053.0, show=False
    )
    ticks = [t.get_text() for t in ax8.get_yticklabels()]
    assert ticks[-1] == "BuPhen molarity (B)"  # largest saving drawn on top
    texts = {t.get_text() for t in ax8.texts}
    assert {"−$8,295/t", "1 → 0.5  (at bound)", "1 → 0.04  (Na limit)"} <= texts
    legend = [t.get_text() for t in fig8.legends[0].get_texts()]
    assert "All ten together: −$10,586/t ($16,053/t)" in legend
    for fig in (fig1, fig2, fig3, fig4, fig5, fig6, fig7, fig8):
        plt.close(fig)


@pytest.mark.unit
def test_flowsheet_cards_follow_built_unit_class():
    from prommis.produced_water import plotting

    def built(name, module):
        return type(name, (), {"__module__": module})()

    spec = plotting.PFD_UNIT_REGISTRY["fs.bicarbonation"]
    # pylint: disable=protected-access
    native = plotting._as_built(spec, built("_ScalarFlash", "idaes.models.flash"))
    assert native == spec
    assert (spec.cls, spec.library, spec.new_unit) == ("Flash", "IDAES", False)
    reactive = plotting._as_built(
        spec,
        built(
            "_ScalarReactiveElectrolyteFlash",
            "prommis.produced_water.unit_models.reactive_electrolyte_flash",
        ),
    )
    assert (reactive.cls, reactive.library, reactive.new_unit) == (
        "ReactiveElectrolyteFlash",
        "PrOMMiS",
        True,
    )
    assert plotting._as_built(spec, None) == spec
