#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Supported Li2CO3 database-extension loader for sourced Reaktoro-PSE runs."""

from __future__ import annotations

from pathlib import Path

from prommis.produced_water.lithium_extraction.paths import REPO_ROOT

SELECTED_DATABASE = "pitzer.dat"
ACTIVITY_MODEL = "ActivityModelPitzer"
CUSTOM_EXTENSION_RELATIVE = Path(
    "data/reference/thermodynamics/reaktoro_li2co3_pitzer_extension.dat"
)


def project_root() -> Path:
    return REPO_ROOT


def custom_pitzer_contents(root: Path) -> str:
    try:
        import reaktoro
    except ModuleNotFoundError as exc:
        if exc.name != "reaktoro":
            raise
        raise ModuleNotFoundError(
            "Install the lithium tutorial environment (lithium_setup.md)."
        ) from exc

    base_contents = reaktoro.PhreeqcDatabase.contents(SELECTED_DATABASE)
    extension = (root / CUSTOM_EXTENSION_RELATIVE).read_text(encoding="utf-8").strip()
    lines = base_contents.splitlines()
    for index, line in enumerate(lines):
        if line.strip() == "END":
            return "\n".join(lines[:index] + ["", extension, ""] + lines[index:]) + "\n"
    raise ValueError(
        f"{SELECTED_DATABASE} embedded contents do not contain an END marker"
    )
