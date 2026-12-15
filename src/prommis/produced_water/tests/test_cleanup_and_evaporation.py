#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Tests for the softening cleanup and MVR concentration unit train."""

import math

import pyomo.environ as pe
from pyomo.network import Arc

from idaes.core import FlowsheetBlock
from idaes.core.solvers import get_solver
from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.models.unit_models import Mixer, Separator, Translator

import pytest

from prommis.precipitate.precipitator import Precipitator
from prommis.produced_water import cleanup_and_evaporation as ce
from prommis.produced_water import feeds as brines
from prommis.produced_water.liquor_properties import MASSES

# Mars Hill acid strip liquor per raw litre from the default build_upstream square start.
MARS_HILL = {
    "stripped": {
        "Li": 0.06771563963243687,
        "Na": 0.01441073532272814,
        "Mg": 0.002960365982181542,
        "Ca": 0.0072385884831592815,
        "Sr": 0.0,
    },
    "acid": 0.109783768534067,
    "strip_liquor_water_kg": 0.36194306912996066,
    "assumptions": {"moisture": 0.7, "wash_volumes": 1, "concentrate_li_mol_kg": 1.0},
}
# Sr-bearing liquor at a dilute target, so the concentrator must add trim water.
TRIM = {
    **MARS_HILL,
    "stripped": MARS_HILL["stripped"] | {"Sr": 0.0005},
    "acid": MARS_HILL["acid"] + 0.001,
    "assumptions": MARS_HILL["assumptions"] | {"concentrate_li_mol_kg": 0.1},
}


def closed_form(case):
    """Exact-stoichiometry softening, displacement wash and MVR water balance written out by hand."""
    stripped, acid, assumptions = case["stripped"], case["acid"], case["assumptions"]
    mg, ca, sr = (stripped[e] for e in ("Mg", "Ca", "Sr"))
    water_mol, atomic = brines.WATER_MOLAR_MASS_KG, brines.MOLAR_MASS
    free_h = acid - stripped["Li"] - stripped["Na"] - 2 * (mg + ca + sr)
    naoh, soda = free_h + 2 * mg, ca + sr
    before = {"Li": stripped["Li"], "Na": stripped["Na"] + naoh + 2 * soda, "Cl": acid}
    water = case["strip_liquor_water_kg"] + free_h * water_mol
    liquor = water + sum(n * MASSES[e] for e, n in before.items())
    dry = (
        mg * (atomic["Mg"] + 2 * (atomic["O"] + atomic["H"]))
        + ca * (atomic["Ca"] + atomic["C"] + 3 * atomic["O"])
        + sr * (atomic["Sr"] + atomic["C"] + 3 * atomic["O"])
    ) / 1000
    moisture, washes = assumptions["moisture"], assumptions["wash_volumes"]
    held = dry * moisture / (1 - moisture)
    fraction = held / liquor
    loss = fraction * math.exp(-washes)
    clean = {e: (1 - loss) * n for e, n in before.items()}
    concentrate = clean["Li"] / assumptions["concentrate_li_mol_kg"]
    wash = washes * held
    filtrate = (1 - fraction) * water + wash
    return {
        "naoh_mol": naoh,
        "na2co3_mol": soda,
        "unconsumed_hcl_mol": free_h,
        "dry_sludge_kg": dry,
        "wet_sludge_kg": dry / (1 - moisture),
        "liquor_kg": liquor,
        "held_liquid_kg": held,
        "solute_loss_fraction": loss,
        "concentrate_water_kg": concentrate,
        "post_precipitation_water_kg": water,
        "neutralization_reaction_water_kg": free_h * water_mol,
        "fresh_wash_water_kg": wash,
        "final_cake_water_kg": fraction * water,
        "recovered_wash_water_kg": wash,
        "combined_filtrate_water_kg": filtrate,
        "concentrator_vapor_kg": max(filtrate - concentrate, 0.0),
        "concentrator_trim_water_kg": max(concentrate - filtrate, 0.0),
        "cleaned_mol": clean,
    }


def build(case):
    m = pe.ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    ce.build(m.fs, case["assumptions"])
    feed = dict(
        case["stripped"],
        H2O=case["strip_liquor_water_kg"] / brines.WATER_MOLAR_MASS_KG,
        Cl=case["acid"],
        C=0.0,
    )
    for e, n in feed.items():
        m.fs.cleanup.mixer.strip_liquor_state[0].flow_mol_comp[e].fix(n)
    return m


@pytest.mark.build
@pytest.mark.unit
def test_unit_train_structure():
    fs = build(MARS_HILL).fs
    c = fs.cleanup
    assert isinstance(c.mixer, Mixer) and isinstance(c.wash, Mixer)
    assert isinstance(c.precipitator, Precipitator)
    assert isinstance(c.filter, Separator) and isinstance(fs.concentration, Separator)
    assert isinstance(c.translator, Translator)
    topology = {
        arc.local_name: (arc.source, arc.destination)
        for arc in c.component_objects(Arc)
    }
    assert topology == {
        "feed": (c.mixer.outlet, c.precipitator.aqueous_inlet),
        "slurry_liquor": (c.precipitator.aqueous_outlet, c.wash.liquor),
        "washed_slurry": (c.wash.outlet, c.filter.inlet),
        "filtrate": (c.filter.filtrate, c.translator.inlet),
        "concentrator_feed": (c.translator.outlet, fs.concentration.inlet),
    }
    for arc in c.component_objects(Arc):
        assert not arc.active and arc.expanded_block is not None


@pytest.mark.component
@pytest.mark.solver
@pytest.mark.parametrize("case", [MARS_HILL, TRIM], ids=["mars_hill", "trim_water"])
def test_matches_closed_form(case):
    m = build(case)
    fs, c = m.fs, m.fs.cleanup
    assert degrees_of_freedom(m) == 0
    ce.initialize_cleanup_and_evaporation(fs)
    result = get_solver().solve(m)
    assert pe.check_optimal_termination(result)

    legacy = closed_form(case)
    water = brines.WATER_MOLAR_MASS_KG
    concentrate = fs.concentration.concentrate_state[0].flow_mol_comp
    actual = {
        **{
            k: pe.value(c.component(k))
            for k in (
                "naoh_mol",
                "na2co3_mol",
                "unconsumed_hcl_mol",
                "dry_sludge_kg",
                "wet_sludge_kg",
                "liquor_kg",
                "held_liquid_kg",
                "solute_loss_fraction",
            )
        },
        **{k: pe.value(v) for k, v in c.water.items()},
        **{f"cleaned_{e}": pe.value(n) for e, n in c.liquor.items()},
        **{f"concentrate_{e}": pe.value(concentrate[e]) for e in ("Li", "Na", "Cl")},
        "concentrate_H2O": pe.value(concentrate["H2O"]),
        "concentrate_C": pe.value(concentrate["C"]),
    }
    expected = {
        **{k: legacy[k] for k in actual if k in legacy},
        **{f"cleaned_{e}": legacy["cleaned_mol"][e] for e in ("Li", "Na", "Cl")},
        **{f"concentrate_{e}": legacy["cleaned_mol"][e] for e in ("Li", "Na", "Cl")},
        "concentrate_H2O": legacy["concentrate_water_kg"] / water,
        "concentrate_C": 0.0,
    }
    assert actual.keys() == expected.keys()
    assert actual == pytest.approx(expected, rel=1e-10)
    trim = case is TRIM
    assert (legacy["concentrator_trim_water_kg"] > 0) == trim
    assert (legacy["concentrator_vapor_kg"] > 0) != trim


@pytest.mark.build
@pytest.mark.component
def test_upstream_flowsheet_runs_on_unit_train(monkeypatch):
    pytest.importorskip("epcsaft")
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    from prommis.produced_water import produced_water_flowsheet as plant

    model = plant.build_upstream()
    fs = model.fs
    c, carbon = fs.cleanup, fs.carbonation
    assert isinstance(c.precipitator, Precipitator)
    assert isinstance(c.translator, Translator)
    assert isinstance(fs.concentration, Separator)
    feed = carbon.concentrate_feed
    assert (feed.source, feed.destination) == (
        fs.concentration.concentrate,
        carbon.mixer.concentrate,
    )
    assert not feed.active and feed.expanded_block is not None
    assert carbon.component("concentrate") is None

    # The live train reproduces the closed form at the strip liquor it is tied to.
    inlet = c.mixer.strip_liquor_state[0].flow_mol_comp
    stripped = {e: pe.value(fs.strip.metals[e]) for e in ("Li", "Na", "Mg", "Ca")}
    assert pe.value(inlet["Sr"]) == 0
    live = {
        "stripped": stripped | {"Sr": 0.0},
        "acid": pe.value(fs.strip.acid_mol),
        "strip_liquor_water_kg": pe.value(
            fs.strip.preparation["strip_liquor_water_kg"]
        ),
        "assumptions": model.case.process_assumptions,
    }
    for e, n in live["stripped"].items():
        assert pe.value(inlet[e]) == pytest.approx(n, rel=1e-10)
    expected = closed_form(live)
    for k in ("naoh_mol", "na2co3_mol", "wet_sludge_kg", "solute_loss_fraction"):
        assert pe.value(c.component(k)) == pytest.approx(expected[k], rel=1e-8)
    for e, n in c.liquor.items():
        assert pe.value(n) == pytest.approx(expected["cleaned_mol"][e], rel=1e-8)
