#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Read the #511 five-water selections and their archived plant records."""

import csv
import json
import tarfile

from prommis.produced_water.lithium_extraction.paths import REPO_ROOT

RESULTS = (
    REPO_ROOT
    / "analyses/prototypes/modular_process/results/levelized_cost/second_draft/five_water"
)
FITS = {
    "all_data": "D2EHDTPA/BuPhen (all-data fit)",
    "low": "HBTA/TOPO (single-stage fit)",
    "high": "HBTA/TOPO (cascade fit)",
}
SELECTED = RESULTS / "base_cost_table.csv"
BASE_WATERS = ("MarsHill", "45903", "BR2", "MS2", "Westmoreland")


def selected_plants():
    """Read the selection table and the corresponding archived plant records."""
    with SELECTED.open(encoding="utf-8", newline="") as stream:
        selections = list(csv.DictReader(stream))
    checks = json.loads((RESULTS / "result_checks.json").read_text(encoding="utf-8"))
    folders = {p["record"]: p["result_folder"] for p in checks["selected_plants"]}
    members = {
        f"{folders[row['record']]}/records/{row['record']}.json": row
        for row in selections
    }
    with tarfile.open(RESULTS / "attempt_records.tar.gz") as archive:
        # Read wanted members in archive order to decompress the campaign only once.
        plants = {
            member.name: json.load(archive.extractfile(member))
            for member in archive
            if member.name in members
        }
    return {
        (row["water"], row["fit"]): (row, plants[member])
        for member, row in members.items()
    }
