#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Tests for the produced-water lithium solvent-extraction flowsheet."""

import math
import os
from types import SimpleNamespace

import pyomo.environ as pe
from pyomo.network import Arc, Port

from idaes.core import FlowsheetBlock, UnitModelBlock, UnitModelBlockData
from idaes.core.util.diagnostics_tools.diagnostics_toolbox import DiagnosticsToolbox
from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.models.unit_models import Flash, HeatExchanger, Mixer, Separator, Translator
from idaes.models.unit_models.flash import FlashData

import pytest

from prommis.precipitate.precipitator import Precipitator
from prommis.produced_water import carbonation
from prommis.produced_water import produced_water_flowsheet as plant
from prommis.produced_water.finishing_units import (
    IonExchangePolisher,
    SensibleEconomizer,
    SolidDryer,
    SolidWasher,
)
from prommis.produced_water.reactive_electrolyte_flash import ReactiveElectrolyteFlash
from prommis.solvent_extraction.solvent_extraction import SolventExtraction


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


@pytest.mark.build
@pytest.mark.unit
@pytest.mark.parametrize("ratio", [-1, 2])
def test_operating_window_rejects_invalid_strip_ratio(ratio):
    from prommis.produced_water.feeds import OutsideDomain

    settings = {"strip_aqueous_to_organic": ratio}
    window = plant.operating_window("MarsHill", design_point=settings)
    assert window["square_recipe"] is None
    assert "Strip A/O" in window["diagnostic"]
    with pytest.raises(OutsideDomain, match="Strip A/O"):
        plant.build_upstream(design_point=settings)


@pytest.mark.component
@pytest.mark.solver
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


@pytest.mark.build
@pytest.mark.unit
def test_dilute_feed_rejected_before_ipopt(monkeypatch):
    from prommis.produced_water.feeds import OutsideDomain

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

    monkeypatch.setattr(carbonation, "seed_equilibrium", lambda fs: engine_messages())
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

    if "phase_outlet_map" not in FlashData.CONFIG:
        pytest.importorskip("epcsaft_pse")


@pytest.mark.integration
@pytest.mark.solver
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
@pytest.mark.solver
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
@pytest.mark.solver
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


@pytest.mark.build
@pytest.mark.component
def test_held_requires_its_own_fit():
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


@pytest.mark.build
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


# Reference diagram labels and connections, independent of the reporting registry.
_UNITS = {
    "fs.extraction": ("Extraction", SolventExtraction, "PrOMMiS"),
    "fs.feed_mixer": ("Feed Mixer", Mixer, "IDAES"),
    "fs.concentration": ("MVR Evaporator", Separator, "IDAES"),
    "fs.bicarbonation": ("Bicarbonation", Flash, "IDAES"),
    "fs.ix_polishing": ("IX Polisher", IonExchangePolisher, "PrOMMiS"),
    "fs.decarbonation": ("Decarbonation", Flash, "IDAES"),
    "fs.economizer": ("Economizer", HeatExchanger, "IDAES"),
    "fs.hot_wash": ("Solid Washer", SolidWasher, "PrOMMiS"),
    "fs.product_handling": ("Solid Dryer", SolidDryer, "PrOMMiS"),
    "fs.strip.unit": ("Acid Strip", SolventExtraction, "PrOMMiS"),
    "fs.organic_recycle.splitter": ("Entrainment Splitter", Separator, "IDAES"),
    "fs.organic_recycle.makeup_mixer": ("Make-up Mixer", Mixer, "IDAES"),
    "fs.organic_recycle.regeneration": (
        "NaOH Regenerator",
        SolventExtraction,
        "PrOMMiS",
    ),
    "fs.organic_recycle.translator": ("Organic Translator", Translator, "IDAES"),
    "fs.mother_liquor_return.splitter": ("Return Splitter", Separator, "IDAES"),
    "fs.mother_liquor_return.conditioner": ("HCl Conditioner", Translator, "IDAES"),
    "fs.cleanup.mixer": ("Reagent Mixer", Mixer, "IDAES"),
    "fs.cleanup.precipitator": ("Softener", Precipitator, "PrOMMiS"),
    "fs.cleanup.wash": ("Wash Mixer", Mixer, "IDAES"),
    "fs.cleanup.filter": ("Cake Filter", Separator, "IDAES"),
    "fs.cleanup.translator": ("Liquor Translator", Translator, "IDAES"),
    "fs.carbonation.mixer": ("Soda Mixer", Mixer, "IDAES"),
    "fs.carbonation.reactor": ("Carbonation", Flash, "IDAES"),
    "fs.carbonation.splitter": ("Recycle Splitter", Separator, "IDAES"),
}

_ARCS = {
    (
        "fs.mixed_feed",
        "fs.feed_mixer.outlet",
        "fs.extraction.mscontactor.aqueous_inlet",
    ),
    ("fs.cold_filtrate", "fs.bicarbonation.liquor_outlet", "fs.ix_polishing.inlet"),
    (
        "fs.polished_liquor",
        "fs.ix_polishing.liquor_state",
        "fs.economizer.cold_side_inlet",
    ),
    (
        "fs.preheated_liquor",
        "fs.economizer.cold_side_outlet",
        "fs.decarbonation.preheated_feed",
    ),
    ("fs.crude_feed", "fs.crude_cake", "fs.hot_wash.inlet"),
    ("fs.washed_cake", "fs.hot_wash.outlet", "fs.bicarbonation.cake_feed"),
    ("fs.co2_recycle", "fs.decarbonation.gas_out", "fs.bicarbonation.gas_feed"),
    (
        "fs.mother_liquor",
        "fs.decarbonation.mother_outlet",
        "fs.economizer.hot_side_inlet",
    ),
    (
        "fs.cooled_mother",
        "fs.economizer.hot_side_outlet",
        "fs.bicarbonation.recycle_feed",
    ),
    ("fs.crystal_cake", "fs.decarbonation.cake_outlet", "fs.product_handling.feed"),
    (
        "fs.hardness_slip",
        "fs.ix_polishing.slip_outlet",
        "fs.product_handling.hardness_inlet",
    ),
    (
        "fs.organic_recycle.loaded_organic",
        "fs.strip.unit.organic_outlet",
        "fs.organic_recycle.splitter.inlet",
    ),
    (
        "fs.organic_recycle.returned_organic",
        "fs.organic_recycle.splitter.returned",
        "fs.organic_recycle.makeup_mixer.returned",
    ),
    (
        "fs.organic_recycle.regeneration_feed",
        "fs.organic_recycle.makeup_mixer.outlet",
        "fs.organic_recycle.regeneration.organic_inlet",
    ),
    (
        "fs.organic_recycle.regenerated_organic",
        "fs.organic_recycle.regeneration.organic_outlet",
        "fs.organic_recycle.translator.inlet",
    ),
    (
        "fs.organic_recycle.barren_organic",
        "fs.organic_recycle.translator.outlet",
        "fs.extraction.organic_inlet",
    ),
    (
        "fs.mother_liquor_return.returned_liquor",
        "fs.mother_liquor_return.splitter.returned",
        "fs.mother_liquor_return.conditioner.inlet",
    ),
    (
        "fs.mother_liquor_return.conditioned_liquor",
        "fs.mother_liquor_return.conditioner.outlet",
        "fs.feed_mixer.conditioned_return",
    ),
    (
        "fs.mother_liquor_return.purge",
        "fs.carbonation.splitter.purge",
        "fs.mother_liquor_return.splitter.inlet",
    ),
    (
        "fs.cleanup.feed",
        "fs.cleanup.mixer.outlet",
        "fs.cleanup.precipitator.aqueous_inlet",
    ),
    (
        "fs.cleanup.slurry_liquor",
        "fs.cleanup.precipitator.aqueous_outlet",
        "fs.cleanup.wash.liquor",
    ),
    ("fs.cleanup.washed_slurry", "fs.cleanup.wash.outlet", "fs.cleanup.filter.inlet"),
    (
        "fs.cleanup.filtrate",
        "fs.cleanup.filter.filtrate",
        "fs.cleanup.translator.inlet",
    ),
    (
        "fs.cleanup.concentrator_feed",
        "fs.cleanup.translator.outlet",
        "fs.concentration.inlet",
    ),
    (
        "fs.carbonation.feed",
        "fs.carbonation.mixer.outlet",
        "fs.carbonation.reactor.inlet",
    ),
    (
        "fs.carbonation.mother_liquor",
        "fs.carbonation.reactor.liq_outlet",
        "fs.carbonation.splitter.inlet",
    ),
    (
        "fs.carbonation.recycle",
        "fs.carbonation.splitter.recycle",
        "fs.carbonation.mixer.recycle",
    ),
    (
        "fs.carbonation.concentrate_feed",
        "fs.concentration.concentrate",
        "fs.carbonation.mixer.concentrate",
    ),
}

_RELEASED_PORTS = {
    "fs.ix_polishing.liquor_state": "fs.ix_polishing.outlet",
    "fs.economizer.cold_side_inlet": "fs.economizer.cold_inlet",
    "fs.economizer.cold_side_outlet": "fs.economizer.cold_outlet",
    "fs.decarbonation.preheated_feed": "fs.decarbonation.liquor_inlet",
    "fs.economizer.hot_side_inlet": "fs.economizer.hot_inlet",
    "fs.economizer.hot_side_outlet": "fs.economizer.hot_outlet",
    "fs.carbonation.reactor.inlet": "fs.carbonation.reactor.aqueous_inlet",
    "fs.carbonation.reactor.liq_outlet": "fs.carbonation.reactor.aqueous_outlet",
}

_BOUNDARIES = {
    "fs.extraction.aqueous_outlet",
    "fs.extraction.organic_outlet",
    "fs.feed_mixer.raw_brine",
    "fs.feed_mixer.bleed_return",
    "fs.concentration.vapor",
    "fs.strip.unit.aqueous_inlet",
    "fs.strip.unit.aqueous_outlet",
    "fs.strip.unit.organic_inlet",
    "fs.organic_recycle.splitter.entrained_loss",
    "fs.organic_recycle.makeup_mixer.makeup",
    "fs.organic_recycle.regeneration.aqueous_inlet",
    "fs.organic_recycle.regeneration.aqueous_outlet",
    "fs.mother_liquor_return.splitter.waste",
    "fs.cleanup.mixer.strip_liquor",
    "fs.cleanup.mixer.reagents",
    "fs.cleanup.precipitator.precipitate_outlet",
    "fs.cleanup.wash.wash_water",
    "fs.cleanup.filter.cake",
    "fs.carbonation.mixer.soda_ash",
    "fs.carbonation.mixer.bleed_return",
}

# Batch-basis and reporting views of streams carried on other ports.
_REPORTING = {
    "fs.bicarbonation.inlet",
    "fs.bicarbonation.filtrate",
    "fs.bicarbonation.recycle_in",
    "fs.ix_polishing.feed",
    "fs.economizer.hot_feed",
    "fs.decarbonation.mother",
    "fs.decarbonation.cake",
}
_NATIVE_REPORTING = {
    "fs.bicarbonation.liq_outlet",
    "fs.bicarbonation.vap_outlet",
    "fs.bicarbonation.sol_outlet",
    "fs.ix_polishing.outlet",
    "fs.decarbonation.inlet",
    "fs.decarbonation.liq_outlet",
    "fs.decarbonation.vap_outlet",
    "fs.decarbonation.sol_outlet",
}
_RELEASED_REPORTING = {
    "fs.bicarbonation.solid_outlet",
    "fs.bicarbonation.vapor_outlet",
    "fs.decarbonation.liquid_outlet",
    "fs.decarbonation.solid_outlet",
    "fs.decarbonation.vapor_outlet",
}


def _process_units(fs):
    # A nested contactor belongs to the outer unit even across intermediate blocks.
    units = {
        block.name: block
        for block in fs.component_data_objects(pe.Block, descend_into=True)
        if isinstance(block, UnitModelBlockData)
        and not isinstance(block, UnitModelBlock)
    }
    for block in units.values():
        parent = block.parent_block()
        while parent is not fs and parent.name not in units:
            parent = parent.parent_block()
        if parent is fs:
            yield block


def _check_inventory(model, units, native):
    expected = _UNITS.copy()
    if not native:
        for name, cls in {
            "fs.carbonation.reactor": Precipitator,
            "fs.bicarbonation": ReactiveElectrolyteFlash,
            "fs.decarbonation": ReactiveElectrolyteFlash,
            "fs.economizer": SensibleEconomizer,
        }.items():
            expected[name] = (expected[name][0], cls, "PrOMMiS")
    assert len(units) == 24
    assert {u.name for u in units} == expected.keys()
    for unit in units:
        assert isinstance(unit, expected[unit.name][1]), unit.name
    inventory = plant.unit_inventory(model)
    assert len(inventory) == len(units)
    assert {
        r["Unit model"]: (r["PFD label"], r["Class"], r["Library"]) for r in inventory
    } == {
        name: (label, cls.__name__, library)
        for name, (label, cls, library) in expected.items()
    }


def _port_data(port):
    return {
        id(data)
        for var in port.vars.values()
        for data in (var.values() if var.is_indexed() else [var])
    }


@pytest.mark.build
@pytest.mark.component
def test_pfd_unit_and_arc_parity(monkeypatch):
    _require_finishing_engine()
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    model = plant.build()
    fs = model.fs
    native = "phase_outlet_map" in FlashData.CONFIG
    units = list(_process_units(fs))
    _check_inventory(model, units, native)
    arcs = list(fs.component_data_objects(Arc, descend_into=True, active=None))
    replacements = {} if native else _RELEASED_PORTS
    assert len(arcs) == 28
    assert {(a.name, a.source.name, a.destination.name) for a in arcs} == {
        (name, replacements.get(src, src), replacements.get(dst, dst))
        for name, src, dst in _ARCS
    }
    assert fs.crude_feed.source is fs.crude_cake
    reactor = fs.carbonation.reactor
    solid = reactor.sol_outlet if native else reactor.precipitate_outlet
    assert (
        fs.carbonation.product_mol.expr
        is solid.flow_mol_comp[0, "C" if native else "Li2CO3"]
    )
    joined = [_port_data(p) for a in arcs for p in (a.source, a.destination)]
    unjoined = {
        port.name
        for unit in units
        for port in unit.component_data_objects(Port, descend_into=False)
        if not any(_port_data(port) <= data for data in joined)
    }
    reporting = _NATIVE_REPORTING if native else _RELEASED_REPORTING
    assert unjoined == _BOUNDARIES | _REPORTING | reporting | {solid.name}
    for mixer in (fs.feed_mixer, fs.carbonation.mixer):
        assert all(
            v.fixed and v.value == 0 for v in mixer.bleed_return.flow_mol_comp.values()
        )


@pytest.mark.integration
@pytest.mark.solver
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
    _check_finishing_boundaries(model, row)


def _check_finishing_boundaries(model, row):
    chem = pytest.importorskip("epcsaft.examples.li_bicarbonate.model")
    fs = model.fs
    wash, dryer = fs.hot_wash, fs.product_handling
    cold, hot = fs.bicarbonation, fs.decarbonation
    flow_l_h = model.unified_candidate["objective"]["capacity_m3_h"] * 1000
    crude = pe.value(fs.carbonation.product_mol) * flow_l_h * 0.07389
    assert pe.value(fs.crude_cake.lce_kg_h[0]) == pytest.approx(crude)
    assert pe.value(wash.wash_water_kg_h[0]) == pytest.approx(
        crude * pe.value(wash.wash_ratio)
    )
    assert pe.value(wash.wash_loss_kg_h[0]) == pytest.approx(row["wash_loss_kg_h"])
    product = pe.value(dryer.product_lce_kg_h[0])
    assert product == pytest.approx(row["dry_product_kg_h"])
    assert pe.value(dryer.water_evaporated_kg_h[0]) == pytest.approx(
        product * 0.105 / 0.895
    )
    assert crude == pytest.approx(
        product + row["wash_loss_kg_h"] + row["purge_loss_kg_h"], abs=1e-6
    )

    # The drain includes both purged mother liquor and liquor retained by crystals.
    batches = 1000 * pe.value(cold.circulation)
    drain_l_h = 1000 * (
        batches * pe.value(hot.liquid_volume_m3) - pe.value(hot.mother.liquid_m3_h)
    )
    assert pe.value(cold.water_makeup_mol_h) == pytest.approx(
        drain_l_h * pe.value(hot.mother.water_equiv_mol_l)
    )
    gross = batches * pe.value(hot.vapor_mol_comp[chem.GAS]) * 0.04401
    vent = gross * (1 - pe.value(hot.co2_capture))
    assert gross == pytest.approx(vent + pe.value(cold.gas_feed.co2_kg_h[0]))
    assert pe.value(cold.co2_makeup_kg_h) == pytest.approx(
        vent + drain_l_h * pe.value(hot.mother.excess_co2_mol_l) * 0.04401
    )


@pytest.mark.integration
@pytest.mark.solver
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
