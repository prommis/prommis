#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Triangular population-balance systems and their numeric solve.

Each row is the balance equation for one size interval. Callers supply bins
from finest to coarsest, so breakage into finer bins makes the coefficient
matrix upper triangular. The numeric solve checks each diagonal, coarsest
first, and names the size interval of the first bad one before calling
``scipy.linalg.solve_triangular``.
"""

__author__ = "Daison Yancy Caballero"

import math

import numpy
from scipy.linalg import solve_triangular

# Minimum diagonal magnitude for a numeric triangular solve.
DIAGONAL_TOL = 1e-8


def solve_upper_triangular(matrix, rhs, index_list):
    """Solve ``matrix @ x = rhs`` for an upper-triangular ``matrix``.

    ``matrix`` and the right-hand side vector ``rhs`` are converted to float
    arrays, and ``index_list`` names the size interval of each row, in row
    order, for the error messages. Return ``x`` as a NumPy array in row order.
    Raise ``ValueError`` for a non-finite or near-zero diagonal, checked from
    the coarsest row down; other entries are not checked.
    """
    matrix = numpy.asarray(matrix, dtype=float)
    rhs = numpy.asarray(rhs, dtype=float)
    labels = list(index_list)
    diagonal = matrix.diagonal()
    for position in reversed(range(len(labels))):
        i, d = labels[position], float(diagonal[position])
        if not math.isfinite(d):
            raise ValueError(
                f"triangular system has a non-finite diagonal at interval "
                f"{i}: diagonal = {d}."
            )
        if abs(d) < DIAGONAL_TOL:
            raise ValueError(
                f"triangular system has a near-zero diagonal at interval {i}: "
                f"|diagonal| = {abs(d):.3e} < {DIAGONAL_TOL:.3e} "
                f"(diagonal = {d:.3e})."
            )
    return solve_triangular(matrix, rhs, lower=False, check_finite=False)
