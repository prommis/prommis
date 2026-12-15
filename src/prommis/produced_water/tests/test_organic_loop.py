#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Tests for the stripped-organic recycle: entrainment split, make-up and NaOH regeneration."""

import pyomo.environ as pe

from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.models.unit_models.mixer import MixerData
from idaes.models.unit_models.separator import SeparatorData
from idaes.models.unit_models.translator import TranslatorData

import pytest

from prommis.produced_water import feeds
from prommis.produced_water import produced_water_flowsheet as plant
from prommis.solvent_extraction.solvent_extraction import SolventExtractionData


@pytest.fixture(autouse=True)
def _engine(monkeypatch):
    pytest.importorskip("epcsaft.examples.li_bicarbonate.model")
    pytest.importorskip("epcsaft")
    from idaes.models.unit_models.flash import FlashData

    if "phase_outlet_map" not in FlashData.CONFIG:
        pytest.importorskip("epcsaft_pse")
    monkeypatch.setenv("OMP_NUM_THREADS", "1")


def check_structure(fs):
    loop = fs.organic_recycle
    assert isinstance(loop.splitter, SeparatorData)
    assert isinstance(loop.makeup_mixer, MixerData)
    assert isinstance(loop.regeneration, SolventExtractionData)
    assert isinstance(loop.translator, TranslatorData)
    arcs = {
        "loaded_organic": (fs.strip.unit.organic_outlet, loop.splitter.inlet),
        "returned_organic": (loop.splitter.returned, loop.makeup_mixer.returned),
        "regeneration_feed": (
            loop.makeup_mixer.outlet,
            loop.regeneration.organic_inlet,
        ),
        "regenerated_organic": (
            loop.regeneration.organic_outlet,
            loop.translator.inlet,
        ),
        "barren_organic": (loop.translator.outlet, fs.extraction.organic_inlet),
    }
    for name, (source, destination) in arcs.items():
        arc = loop.component(name)
        assert arc.source is source and arc.destination is destination
        assert not arc.active and arc.expanded_block.active


def near(actual, expected):
    return actual == pytest.approx(expected, rel=1e-8, abs=1e-12)


def check_closure(fs):
    loop, v = fs.organic_recycle, pe.value
    loss = v(loop.splitter.split_fraction[0, "entrained_loss"])
    assert loss == pytest.approx(
        v(loop.strip_entrained_volume_l / loop.loaded_volume_l), rel=1e-9
    )
    makeup = loop.makeup_mixer.makeup_state[0].flow_mol_comp
    mixed = loop.makeup_mixer.mixed_state[0].flow_mol_comp
    for s, stripped in fs.strip.organic_out.items():
        assert near(v(loop.strip_loss[s]), loss * v(stripped))
        assert near(v(loop.returned[s]), (1 - loss) * v(stripped))
        assert near(v(mixed[s]), v(loop.returned[s] + makeup[s]))
    contactor = loop.regeneration.mscontactor
    regenerated = contactor.organic[0, 1].flow_mol_comp
    caustic_in = contactor.aqueous_inlet_state[0].flow_mol_comp
    caustic_out = contactor.aqueous[0, 1].flow_mol_comp
    naoh = v(loop.regeneration_naoh)
    # One NaOH saponifies each acid-form site: returned HA plus fresh make-up HA.
    assert near(naoh, v(mixed["ha"]))
    assert naoh == pytest.approx(v(loop.returned["ha"]) + v(loop.fresh_acid_form_sites))
    assert near(v(caustic_in["hydroxide-anion"]), naoh)
    assert v(regenerated["ha"]) == pytest.approx(0, abs=1e-12)
    assert near(v(regenerated["naa"]), v(mixed["naa"]) + naoh)
    assert v(caustic_out["sodium-cation"]) == pytest.approx(0, abs=1e-12)
    assert near(v(loop.regeneration_water_kg), naoh * feeds.WATER_MOLAR_MASS_KG)
    # The regenerated organic is the extraction organic feed.
    for s in fs.organic_properties.component_list:
        assert near(v(regenerated[s]), v(fs.boundary[s]))
    assert near(naoh, v(fs.boundary["naa"] - loop.returned["naa"]))
    return naoh, v(sum(loop.strip_loss.values()))


@pytest.mark.integration
@pytest.mark.solver
def test_optimum_organic_loop():
    model, row = plant.main()
    fs = model.fs
    check_structure(fs)
    assert row["dof"] == degrees_of_freedom(model) == 10
    assert round(row["total_usd_t"], 2) == 16052.79
    assert round(row["purity_pct"], 3) == 99.975
    assert round(row["Na_ppm"], 1) == 100.0
    assert round(row["overall_pct"], 2) == 89.34
    naoh, entrained = check_closure(fs)
    assert naoh == pytest.approx(0.1025609393, rel=1e-8)
    assert entrained == pytest.approx(1.053463e-4, rel=1e-6)


@pytest.mark.integration
@pytest.mark.solver
def test_square_baseline_organic_loop():
    model = plant.build(square_start=True)
    plant.set_operating_conditions(model)
    plant.set_scaling(model)
    plant.initialize_system(model)
    assert degrees_of_freedom(model) == 0
    row = plant.solve_system(model)
    check_structure(model.fs)
    assert round(row["total_usd_t"], 2) == 26638.94
    assert round(row["purity_pct"], 3) == 99.993
    assert round(row["Na_ppm"], 1) == 26.3
    assert round(row["overall_pct"], 2) == 92.01
    check_closure(model.fs)
