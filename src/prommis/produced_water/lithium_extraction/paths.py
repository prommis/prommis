#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Data root for produced-water lithium extraction and the Engine's library file name.

The models read retained inputs as ``REPO_ROOT / "<path>"``, where the path is relative to the Lithium_Extraction
project that owns these models and data. The data root keeps those relative paths, so retained records and
fingerprinted inputs stay byte-identical to that project's copies.
"""

import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent / "data"
# The Engine's AMPL external-function library, next to its Python package.
ENGINE_ASL_LIBRARY = "epcsaft_asl.dll" if os.name == "nt" else "libepcsaft_asl.so"
