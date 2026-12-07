#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Record Engine domain violations with their source and physical limits."""


def domain_receipts(violations):
    """Convert typed violations to JSON records and accept historical dictionaries."""
    fields = (
        "packet",
        "domain_id",
        "variable",
        "value",
        "bound",
        "side",
        "unit",
        "solute",
        "row",
        "phase",
    )
    return [
        v if isinstance(v, dict) else {field: getattr(v, field) for field in fields}
        for v in violations
    ]
