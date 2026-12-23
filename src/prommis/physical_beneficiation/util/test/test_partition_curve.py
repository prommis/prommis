#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""
Tests for the partition curves (Lynch and Tromp) in the partition_curve module.

* lynch_curve: heavy-side fraction limits and cut point, agreement of 1 - Lynch with King et
  al.'s (1992) complementary Lynch function (LyC), and no overflow for a very sharp curve.
* tromp_curve: 25%, 50% and 75% at cut - Ep, cut and cut + Ep, and the limit at zero.
* Both curves as Pyomo expressions, with units.
"""

import math

from pyomo.environ import ConcreteModel, Param, Var
from pyomo.environ import units as pyunits
from pyomo.environ import value
from pyomo.util.check_units import assert_units_consistent

import pytest

from prommis.physical_beneficiation.util.partition_curve import (
    LN3,
    lynch_curve,
    tromp_curve,
)


# -----------------------------------------------------------------------------
@pytest.mark.unit
def test_ln3():
    assert LN3 == pytest.approx(math.log(3.0), rel=1e-15)


# -----------------------------------------------------------------------------
# Lynch curve
@pytest.mark.unit
def test_lynch_curve_limits():
    # heavy-side fraction: 0.5 at the cut point, 0 at zero, -> 1 for large values
    assert lynch_curve(1.5, 1.5, 0.15) == pytest.approx(0.5, rel=1e-12)
    assert lynch_curve(0.0, 1.5, 0.15) == pytest.approx(0.0, abs=1e-12)
    assert lynch_curve(10.0, 1.5, 0.15) == pytest.approx(1.0, rel=1e-9)


@pytest.mark.unit
@pytest.mark.parametrize("x", [0.8, 0.95, 1.1, 1.3])
def test_lynch_curve_matches_king_lyc(x):
    # 1 - Lynch equals King et al.'s complementary Lynch function, LyC
    b = 1.099 / 0.15
    lyc = (math.exp(b) - 1) / (math.exp(b) + math.exp(b * x) - 2)
    assert 1 - lynch_curve(x * 1.5, 1.5, 0.15) == pytest.approx(lyc, rel=1e-10)


@pytest.mark.unit
def test_lynch_curve_no_overflow():
    # very sharp curve (b = 109.9) and a value far above the cut point
    assert lynch_curve(30.0, 1.86, 0.01) == pytest.approx(1.0, rel=1e-12)


# -----------------------------------------------------------------------------
# Tromp curve
@pytest.mark.unit
@pytest.mark.parametrize(
    "value_, expected",
    [(1.4, 0.25), (1.5, 0.5), (1.6, 0.75)],
)
def test_tromp_curve_quartiles(value_, expected):
    # heavy-side fraction: 25% / 50% / 75% at cut - Ep, cut, cut + Ep (cut 1.5, Ep 0.1)
    assert tromp_curve(value_, 1.5, 0.1) == pytest.approx(expected, rel=1e-10)


@pytest.mark.unit
def test_tromp_curve_limit_at_zero():
    # very sharp curve (Ep = 0.01 * cut): essentially nothing goes to the heavy side
    assert tromp_curve(0.0, 1.86, 0.0186) == pytest.approx(0.0, abs=1e-40)


# -----------------------------------------------------------------------------
# Use inside Pyomo models
@pytest.mark.unit
def test_curves_as_pyomo_expressions():
    m = ConcreteModel()
    m.v = Var(initialize=1.2, units=pyunits.mm / pyunits.s)
    m.cut = Param(initialize=1.86, units=pyunits.mm / pyunits.s)
    m.Ep = Param(initialize=0.0186, units=pyunits.mm / pyunits.s)
    m.imp = Param(initialize=0.01, units=pyunits.dimensionless)

    lynch = lynch_curve(m.v, m.cut, m.imp)
    tromp = tromp_curve(m.v, m.cut, m.Ep)
    assert_units_consistent(lynch)
    assert_units_consistent(tromp)

    # evaluated expressions equal the plain-number results
    assert value(lynch) == pytest.approx(lynch_curve(1.2, 1.86, 0.01), rel=1e-12)
    assert value(tromp) == pytest.approx(tromp_curve(1.2, 1.86, 0.0186), rel=1e-12)
