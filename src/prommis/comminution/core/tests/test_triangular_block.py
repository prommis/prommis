#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Tests for prommis.comminution.core.triangular_block."""

import numpy
import pytest


from prommis.comminution.core.triangular_block import solve_upper_triangular


def _matrix(idx, diag, coup):
    """Upper-triangular matrix with ``diag(i)`` on the diagonal and
    ``-coup(i, j)`` above it."""
    return numpy.array(
        [
            [diag(i) if i == j else (-coup(i, j) if j > i else 0.0) for j in idx]
            for i in idx
        ]
    )


# Rows 0, 1, 2 carry the interval labels 10, 20, 30, so an error message that
# printed a row position instead of its label would not match.
_LABELS = [10, 20, 30]
_COUP = {(0, 1): 0.2, (0, 2): 0.1, (1, 2): 0.3}


def _solve(diag):
    matrix = _matrix(range(3), lambda i: diag[i], lambda i, j: _COUP.get((i, j), 0.0))
    return solve_upper_triangular(matrix, [1.0, 2.0, 3.0], _LABELS)


@pytest.mark.unit
def test_solve_upper_triangular_hand_values():
    x = _solve([0.9, 0.8, 1.0])
    assert x[2] == pytest.approx(3.0, rel=1e-14)
    assert x[1] == pytest.approx(3.625, rel=1e-14)
    assert x[0] == pytest.approx(2.25, rel=1e-14)

    # Both signs are checked against the absolute diagonal floor of 1e-8.
    for small in (5e-9, -5e-9, 0.0):
        with pytest.raises(ValueError, match="near-zero diagonal at interval 20"):
            _solve([1.0, small, 1.0])
    for small in (2e-8, -2e-8):
        x = _solve([1.0, small, 1.0])
        assert x[1] == pytest.approx((2.0 + 0.3 * 3.0) / small, rel=1e-14)
    # Reject nonfinite diagonals before they propagate through the calculation.
    for bad in (float("nan"), float("inf")):
        with pytest.raises(ValueError, match="non-finite diagonal at interval 20"):
            _solve([1.0, bad, 1.0])
    # With two bad diagonals the coarsest one is named.
    with pytest.raises(ValueError, match="near-zero diagonal at interval 30"):
        _solve([float("nan"), 1.0, 0.0])
    with pytest.raises(ValueError, match="non-finite diagonal at interval 20"):
        _solve([0.0, float("nan"), 1.0])
