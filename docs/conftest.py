#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
import importlib.util
from typing import List

import pytest

NOTEBOOK_MARKERS = {
    "tutorial": "Notebook implementing a tutorial",
    "solution": "Notebook for the solution part of a tutorial",
}


def pytest_configure(config: pytest.Config):
    config.pluginmanager.set_blocked("python")

    for name, descr in NOTEBOOK_MARKERS.items():
        config.addinivalue_line("markers", f"{name}: {descr}")


def _produced_water_skip_reason(path):
    if importlib.util.find_spec("epcsaft") is None:
        return "Requires epcsaft (see lithium_setup.md)"

    flash = importlib.import_module("idaes.models.unit_models.flash")
    if "phase_outlet_map" in flash.FlashData.CONFIG:
        return None
    if path.name == "lithium_produced_water_developer_walkthrough.ipynb":
        return "Requires native IDAES Flash phase_outlet_map routing"
    if importlib.util.find_spec("epcsaft_pse") is None:
        return "Requires IDAES Flash phase_outlet_map routing or epcsaft-pse"
    return None


def pytest_collection_modifyitems(items: List[pytest.Item]):
    for item in items:
        if "tutorials" in item.path.parts:
            item.add_marker("tutorial")
            if item.path.stem.endswith("-solution"):
                item.add_marker("solution")
            if (
                item.path.parent.name == "produced_water"
                and item.path.suffix == ".ipynb"
            ):
                reason = _produced_water_skip_reason(item.path)
                if reason:
                    item.add_marker(pytest.mark.skip(reason=reason))
