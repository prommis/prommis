#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Verify the Mars Hill staged API and both product-cost bases."""

import csv

import pyomo.environ as pe

import pytest

from prommis.produced_water import produced_water_flowsheet as plant
from prommis.produced_water.lithium_extraction.paths import REPO_ROOT

HERE = REPO_ROOT / "analyses/prototypes/end_to_end_battery_grade_sx"


def test_retained_full_chain_basis():
    with (HERE / "results/unified_mars_hill/summary.csv").open() as stream:
        cases = {row["case"]: row for row in csv.DictReader(stream)}
    assert int(cases["Square"]["dof"]) == 0
    assert int(cases["All controls"]["dof"]) == 10
    assert round(float(cases["All controls"]["total_usd_t"]), 2) == 16052.79
    assert round(float(cases["Square"]["total_usd_t"])) == 26639


def test_operating_conditions_restore_retained_controls():
    model = pe.ConcreteModel()
    model.buphen = pe.Var(initialize=0.30)
    model.operating_controls = {"B": model.buphen}
    model.operating_basis = {"B": 0.40}
    plant.set_operating_conditions(model)
    assert model.buphen.fixed and pe.value(model.buphen) == 0.40


@pytest.mark.parametrize(
    ("destination", "fraction", "expected"),
    [("none", 0, 16052.79), ("carbonation", 1, 15873.10)],
)
def test_live_full_chain(destination, fraction, expected, monkeypatch):
    pytest.importorskip("epcsaft.examples.li_bicarbonate.model")
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    model, row = plant.main(bleed_return=destination, bleed_return_fraction=fraction)
    assert row["dof"] == 10
    assert row["Na_ppm"] < 100
    assert row["purity_pct"] >= 99.5
    assert round(row["total_usd_t"], 2) == expected
    assert pe.value(
        model.fs.delivered_cost_usd_y / model.fs.finished_t_y
    ) == pytest.approx(expected, abs=0.005)
