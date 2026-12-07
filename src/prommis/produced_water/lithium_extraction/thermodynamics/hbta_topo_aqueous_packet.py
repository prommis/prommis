#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Aqueous chloride parameter sources for extraction calculations."""

from prommis.produced_water.lithium_extraction.paths import REPO_ROOT

AQUEOUS_PACKET = "figiel-2025-chloride-mixture-refit/4"
SHARED_AQUEOUS_PACKET = "lithium-extraction-aqueous-chlorides-option-1-primary/2"


def shared_packet_directory():
    return REPO_ROOT / "data/reference/aqueous_chloride_packets" / SHARED_AQUEOUS_PACKET


def shared_parameter_path():
    return shared_packet_directory() / "parameters/parameters.json"
