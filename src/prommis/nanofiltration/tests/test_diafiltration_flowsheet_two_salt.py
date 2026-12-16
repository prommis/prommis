#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""
Tests the two-salt diafiltration flowsheet
"""

from pyomo.environ import value

from idaes.core.util import DiagnosticsToolbox
from idaes.core.util.testing import assert_solution_equivalent
from idaes.models.unit_models import Feed, Product

import matplotlib.pyplot as plt

import pytest

from prommis.nanofiltration.diafiltration_flowsheet_two_salt import main


@pytest.mark.component
def test_main():
    """
    Tests the execution of the main function in diafiltration.py
    """
    (
        m,
        overall_results_plot,
        boundary_layer_results_plot,
        membrane_results_plot,
    ) = main()
    dt = DiagnosticsToolbox(m)
    dt.assert_no_numerical_warnings()

    # verify flowsheet structure
    assert isinstance(m.fs.feed_block, Feed)
    assert isinstance(m.fs.diafiltrate_block, Feed)
    assert isinstance(m.fs.retentate_block, Product)
    assert isinstance(m.fs.permeate_block, Product)
    assert hasattr(m.fs, "feed_stream")
    assert hasattr(m.fs, "diafiltrate_stream")
    assert hasattr(m.fs, "retentate_stream")
    assert hasattr(m.fs, "permeate_stream")

    # verify necessary variables are fixed
    assert m.fs.membrane.total_module_length.fixed
    assert m.fs.membrane.total_membrane_length.fixed
    for t in m.fs.membrane.time:
        assert m.fs.membrane.feed_flow_volume[t].fixed
        assert m.fs.membrane.diafiltrate_flow_volume[t].fixed
        for j in m.fs.membrane.solutes:
            assert m.fs.membrane.feed_conc_mol_comp[t, j].fixed
            assert m.fs.membrane.diafiltrate_conc_mol_comp[t, j].fixed

    # verify plots exist
    assert isinstance(overall_results_plot, plt.Figure)
    assert isinstance(boundary_layer_results_plot, plt.Figure)
    assert isinstance(membrane_results_plot, plt.Figure)

    test_dict = {
        "applied_pressure": {(0): (11.342, 1e-4, None)},
        "retentate_flow_volume": {(0, 1): (12.970, 1e-4, None)},
        "retentate_conc_mol_comp": {
            (0, 1, "Li"): (162.67, 1e-4, None),
            (0, 1, "Co"): (177.02, 1e-4, None),
            (0, 1, "Cl"): (516.70, 1e-4, None),
        },
        "permeate_outlet_flow": {(0): (3.2800, 1e-4, None)},
        "permeate_outlet_conc_mol_comp": {
            (0, "Li"): (134.98, 1e-4, None),
            (0, "Co"): (65.659, 1e-4, None),
            (0, "Cl"): (266.29, 1e-4, None),
        },
    }

    assert_solution_equivalent(m.fs.membrane, test_dict)

    # verify component balances close (inlet = retentate + integrated permeate)
    t = m.fs.membrane.time.first()
    x_last = m.fs.membrane.dimensionless_module_length.last()
    for j in m.fs.membrane.cations:
        inlet = value(
            m.fs.membrane.feed_flow_volume[t] * m.fs.membrane.feed_conc_mol_comp[t, j]
            + m.fs.membrane.diafiltrate_flow_volume[t]
            * m.fs.membrane.diafiltrate_conc_mol_comp[t, j]
        )
        outlet = value(
            m.fs.membrane.retentate_flow_volume[t, x_last]
            * m.fs.membrane.retentate_conc_mol_comp[t, x_last, j]
            + m.fs.membrane.permeate_outlet_flow[t]
            * m.fs.membrane.permeate_outlet_conc_mol_comp[t, j]
        )
        assert outlet == pytest.approx(inlet, abs=1e-6)
