#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Verify the fixed MS-2 HBTA/TOPO plant with the selected ePC-SAFT carbonation fit."""

import json

import pytest


@pytest.mark.component
def test_ms2_fixed_design_reproduces_retained_feed_and_cost(tmp_path, monkeypatch):
    # The conda Engine's threaded numerical libraries can exhaust IPOPT's CPU budget at iteration zero (#425).
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    pytest.importorskip("epcsaft")
    from prommis.produced_water.lithium_extraction.process.candidate import (
        STUDY,
        solve_candidate,
    )
    from prommis.produced_water.lithium_extraction.process.carbonation import (
        saturation_molality,
    )
    from prommis.produced_water.lithium_extraction.thermodynamics.hbta_topo_constants import (
        LI_MOLAR_MASS_G_MOL,
    )

    records = STUDY / "results/campaign"
    retained = json.loads(
        (records / "fixed/C_MS2_full_process_base_n5_low.json").read_text()
    )
    result = solve_candidate(
        dict(retained["candidate"], phase="fixed"), records, tmp_path
    )

    # The campaign compares costs at 1e-6 relative and recovery at 1e-9 absolute.
    assert result["status"] == retained["status"]
    cost_per_m3 = retained["cost_usd_m3_raw_brine"]
    assert result["cost_usd_m3_raw_brine"] == pytest.approx(
        cost_per_m3, rel=1e-6, abs=0
    )

    # Use the retained stripped Li and net carbonation water (per litre of raw water).
    # The independent saturation solve supplies Li in the purge for the #517 fit.
    process = retained["full_process"]
    solubility = saturation_molality(
        process["assumptions"]["carbonation_temperature_k"],
        process["mother_nacl_mol_kg"],
        {"carbonation_fit": "343_15_k_wang_zhou_fit.json"},
    )
    product_li = (
        process["stripped_mol"]["Li"] - 2 * solubility * process["fresh_water_kg"]
    )
    raw_li = process["inputs_mol"]["Li"]
    assert result["product_recovery_fraction"] == pytest.approx(
        product_li / raw_li, rel=0, abs=1e-9
    )
    assert result["cost_usd_kg_li"] == pytest.approx(
        cost_per_m3 / (product_li * LI_MOLAR_MASS_G_MOL), rel=1e-6, abs=0
    )
