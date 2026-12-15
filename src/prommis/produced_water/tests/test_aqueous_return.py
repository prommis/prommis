#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Tests for the mother-liquor return from carbonation to the extraction feed."""

import pyomo.environ as pe

from idaes.models.unit_models import Mixer, Separator, Translator

import pytest

from prommis.produced_water import produced_water_flowsheet as plant
from prommis.produced_water.feeds import SPECIES_LABELS


def require_engine(monkeypatch):
    pytest.importorskip("epcsaft.examples.li_bicarbonate.model")
    from idaes.models.unit_models.flash import FlashData

    if "phase_outlet_map" not in FlashData.CONFIG:
        pytest.importorskip("epcsaft_pse")
    monkeypatch.setenv("OMP_NUM_THREADS", "1")


def check_closure(model, bleed_return):
    from prommis.produced_water import carbonation
    from prommis.produced_water.liquor_properties import LIQUOR

    fs = model.fs
    loop = fs.mother_liquor_return
    splitter, conditioner, mixer = loop.splitter, loop.conditioner, fs.feed_mixer
    for route, unit in (("extraction", mixer), ("carbonation", fs.carbonation.mixer)):
        if route != bleed_return:
            assert all(
                v.fixed and v.value == 0
                for v in unit.bleed_return.flow_mol_comp.values()
            )
    fraction = pe.value(loop.fraction)
    purge = fs.carbonation.splitter.purge_state[0].flow_mol_comp
    inlet = splitter.mixed_state[0].flow_mol_comp
    for e in LIQUOR:
        scale = max(1.0, abs(pe.value(purge[e])))
        assert pe.value(inlet[e]) == pytest.approx(pe.value(purge[e]), abs=1e-9 * scale)
        returned = pe.value(splitter.returned_state[0].flow_mol_comp[e])
        waste = pe.value(splitter.waste_state[0].flow_mol_comp[e])
        assert returned + waste == pytest.approx(pe.value(inlet[e]), abs=1e-9 * scale)
        assert returned == pytest.approx(
            fraction * pe.value(inlet[e]), abs=1e-9 * scale
        )
        assert pe.value(conditioner.properties_in[0].flow_mol_comp[e]) == (
            pytest.approx(returned, abs=1e-9 * scale)
        )
    # The conditioner acidifies only its own inlet, 2 mol HCl per mol carbonate.
    conditioned = carbonation.condition(
        {e: pe.value(n) for e, n in conditioner.properties_in[0].flow_mol_comp.items()}
    )
    carbonate = pe.value(conditioner.properties_in[0].flow_mol_comp["C"])
    assert pe.value(loop.conditioned["CO2"]) == pytest.approx(carbonate, rel=1e-9)
    assert pe.value(loop.conditioned["HCl31_kg"]) == pytest.approx(
        2 * carbonate * 0.036461 / 0.31, rel=1e-9
    )
    bleed = dict.fromkeys(conditioned, 0.0)
    if bleed_return == "extraction":
        bleed = carbonation.condition(
            {e: pe.value(n) for e, n in fs.finishing_return.stream.items()}
        )
    feed = model.case.feeds[0]
    aqueous_inlet = fs.extraction.mscontactor.aqueous_inlet_state[0].flow_mol_comp
    for s in fs.aqueous_properties.component_list:
        e = {"water": "H2O"}.get(s, SPECIES_LABELS[s])
        scale = max(1.0, abs(conditioned.get(e, 0.0)), feed.get(s, 0.0))
        out = pe.value(conditioner.properties_out[0].flow_mol_comp[s])
        assert out == pytest.approx(conditioned.get(e, 0.0), abs=1e-9 * scale)
        raw = pe.value(mixer.raw_brine_state[0].flow_mol_comp[s])
        assert raw == feed.get(s, 0.0)
        returned = pe.value(mixer.conditioned_return_state[0].flow_mol_comp[s])
        assert returned == pytest.approx(out, abs=1e-9 * scale)
        recycled = pe.value(mixer.bleed_return_state[0].flow_mol_comp[s])
        assert recycled == pytest.approx(bleed.get(e, 0.0), abs=1e-9 * scale)
        mixed = pe.value(mixer.mixed_state[0].flow_mol_comp[s])
        assert mixed == pytest.approx(raw + returned + recycled, abs=1e-9 * scale)
        assert pe.value(aqueous_inlet[s]) == pytest.approx(mixed, abs=1e-9 * scale)
    # Conditioning acid covers the mother liquor and any bleed sent to extraction.
    assert pe.value(loop.conditioned["HCl31_kg"]) == pytest.approx(
        conditioned["HCl31_kg"], rel=1e-9
    )
    assert pe.value(loop.conditioning_load["HCl31_kg"]) == pytest.approx(
        conditioned["HCl31_kg"] + bleed["HCl31_kg"], rel=1e-9
    )
    # The soda mixer takes concentrate, soda ash, recycled mother liquor and any bleed.
    carbon = fs.carbonation.mixer
    for e in LIQUOR:
        sent = (
            pe.value(fs.finishing_return.stream[e])
            if bleed_return == "carbonation"
            else 0.0
        )
        recycled = pe.value(carbon.bleed_return_state[0].flow_mol_comp[e])
        assert recycled == pytest.approx(sent, abs=1e-12)
        total = sum(
            pe.value(getattr(carbon, f"{name}_state")[0].flow_mol_comp[e])
            for name in ("concentrate", "soda_ash", "recycle", "bleed_return")
        )
        mixed = pe.value(carbon.mixed_state[0].flow_mol_comp[e])
        assert mixed == pytest.approx(total, rel=1e-9, abs=1e-12)


@pytest.mark.build
@pytest.mark.component
def test_mother_liquor_return_units(monkeypatch):
    require_engine(monkeypatch)
    model = plant.build()
    fs = model.fs
    loop = fs.mother_liquor_return
    assert isinstance(loop.splitter, Separator)
    assert isinstance(loop.conditioner, Translator)
    assert isinstance(fs.feed_mixer, Mixer)
    assert loop.feed_mixer is fs.feed_mixer
    arcs = [
        (loop.purge, fs.carbonation.splitter.purge, loop.splitter.inlet),
        (loop.returned_liquor, loop.splitter.returned, loop.conditioner.inlet),
        (
            loop.conditioned_liquor,
            loop.conditioner.outlet,
            fs.feed_mixer.conditioned_return,
        ),
        (
            fs.mixed_feed,
            fs.feed_mixer.outlet,
            fs.extraction.mscontactor.aqueous_inlet,
        ),
    ]
    for arc, source, destination in arcs:
        assert arc.source is source and arc.destination is destination
        # Expanded Arcs are deactivated and carry their equalities in the expanded block.
        assert not arc.active and arc.expanded_block is not None
    assert loop.fraction.fixed and (loop.fraction.lb, loop.fraction.ub) == (0, 1)
    raw = fs.feed_mixer.raw_brine_state[0].flow_mol_comp
    assert all(raw[s].fixed for s in fs.aqueous_properties.component_list)
    # Without a finishing bleed both bleed-return inlets are closed at zero.
    for state in (
        fs.feed_mixer.bleed_return_state,
        fs.carbonation.mixer.bleed_return_state,
    ):
        assert all(v.fixed and v.value == 0 for v in state[0].flow_mol_comp.values())
    assert not any(fs.boundary[s].fixed for s in fs.aqueous_properties.component_list)


@pytest.mark.build
@pytest.mark.component
@pytest.mark.solver
@pytest.mark.parametrize("fraction", [0.5, 0.0])
def test_return_fraction_sets_split(fraction, monkeypatch):
    pytest.importorskip("epcsaft")
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    model = plant.build_upstream()
    loop = model.fs.mother_liquor_return
    loop.fraction.fix(fraction)
    # pylint: disable-next=protected-access
    pe.assert_optimal_termination(plant._square_solver().solve(model))
    splitter = loop.splitter
    assert pe.value(splitter.split_fraction[0, "returned"]) == pytest.approx(
        fraction, abs=1e-9
    )
    for e in ("H2O", "Li", "Na", "Cl"):
        inlet = pe.value(splitter.mixed_state[0].flow_mol_comp[e])
        returned = pe.value(splitter.returned_state[0].flow_mol_comp[e])
        waste = pe.value(splitter.waste_state[0].flow_mol_comp[e])
        assert inlet > 0
        # The split equations close to the 1e-9 solver tolerance.
        assert returned == pytest.approx(fraction * inlet, abs=1e-8 * inlet)
        assert waste == pytest.approx((1 - fraction) * inlet, abs=1e-8 * inlet)
    check_closure(model, "none")


def solve_square(model):
    plant.set_operating_conditions(model)
    plant.set_scaling(model)
    plant.initialize_system(model)
    return plant.solve_system(model)


@pytest.mark.integration
@pytest.mark.solver
def test_live_square_baseline(monkeypatch):
    require_engine(monkeypatch)
    model = plant.build(square_start=True)
    row = solve_square(model)
    assert row["dof"] == 0
    assert round(row["total_usd_t"], 2) == 26638.94
    assert round(row["purity_pct"], 3) == 99.993
    assert round(row["Na_ppm"], 1) == 26.3
    assert round(row["overall_pct"], 2) == 92.01
    check_closure(model, "none")


@pytest.mark.integration
@pytest.mark.solver
@pytest.mark.parametrize(
    ("bleed_return", "optimum"),
    [("none", 16052.79), ("extraction", 15903.15), ("carbonation", 15873.10)],
)
def test_live_optimum(bleed_return, optimum, monkeypatch):
    require_engine(monkeypatch)
    model = plant.build(bleed_return=bleed_return)
    assert solve_square(model)["dof"] == 0
    check_closure(model, bleed_return)
    plant.add_costing(model)
    row = plant.optimize_model(
        model, bleed_return_fraction=0 if bleed_return == "none" else 1
    )
    assert row["dof"] == 10
    assert round(row["total_usd_t"], 2) == optimum
    if bleed_return == "none":
        assert round(row["purity_pct"], 3) == 99.975
        assert round(row["Na_ppm"], 1) == 100.0
        assert round(row["overall_pct"], 2) == 89.34
    else:
        port = {
            "extraction": model.fs.feed_mixer,
            "carbonation": model.fs.carbonation.mixer,
        }[bleed_return]
        li = "lithium-cation" if bleed_return == "extraction" else "Li"
        assert pe.value(port.bleed_return_state[0].flow_mol_comp[li]) > 0
    check_closure(model, bleed_return)


@pytest.mark.integration
@pytest.mark.solver
def test_sweep_restores_carbonation_return(monkeypatch):
    require_engine(monkeypatch)
    model, optimum = plant.main(bleed_return="carbonation", bleed_return_fraction=1)
    rows = plant.sweep_finishing_bleed(model, [0.05])
    # The 5% bleed is off-spec. Reoptimization must restore the active sodium limit.
    assert rows[0]["Na (mg/kg carbonate)"] > 100
    assert model.fs.product_handling.limit_Na.active
    assert pe.value(model.fs.finishing_return.fraction) == 1
    assert pe.value(model.fs.decarbonation.bleed) == pytest.approx(
        optimum["bleed_fraction"]
    )
    assert 1000 * pe.value(model.obj) == pytest.approx(15873.10, abs=0.005)
    check_closure(model, "carbonation")
