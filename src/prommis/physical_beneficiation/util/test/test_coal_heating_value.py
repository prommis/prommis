#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Tests for the coal heating value surrogate models (inputs dry wt.%, results MJ/kg dry)."""

from pyomo.environ import ConcreteModel, Var
from pyomo.environ import units as pyunits
from pyomo.environ import value

import pytest

from prommis.physical_beneficiation.util.coal_heating_value import (
    HEATING_VALUE_METHODS,
    MJ_PER_KG_IN_BTU_PER_LB,
    igt_heating_value,
    mesroghli_heating_value,
    mesroghli_proximate_heating_value,
    parr_heating_value,
)

# a dry coal: C 75, H 5, N 1.5, S 2, ash 10, O by difference 6.5 wt.%
COAL = dict(carbon=75.0, hydrogen=5.0, nitrogen=1.5, sulfur=2.0, ash=10.0)
F = MJ_PER_KG_IN_BTU_PER_LB
MMF = 14896.0 / F  # 34.648 MJ/kg, the Parr fit to the Isabella refuse


@pytest.mark.unit
def test_unit_conversion():
    assert F == pytest.approx(
        pyunits.convert_value(
            1.0, from_units=pyunits.MJ / pyunits.kg, to_units=pyunits.BTU / pyunits.lb
        ),
        rel=1e-7,
    )


@pytest.mark.unit
def test_methods_list():
    assert HEATING_VALUE_METHODS == (
        "measured",
        "igt",
        "mesroghli",
        "mesroghli_proximate",
        "parr",
    )


@pytest.mark.unit
def test_igt():
    # 146.58*75 + 568.78*5 + 29.4*2 - 6.58*10 - 51.53*(6.5 + 1.5) = 13,418.16 Btu/lb
    assert igt_heating_value(**COAL) == pytest.approx(13418.16 / F, rel=1e-9)
    assert igt_heating_value(**COAL) == pytest.approx(31.210645, rel=1e-6)


@pytest.mark.unit
def test_mesroghli():
    # dry (M = 0): 6.971 + 0.269*75 + 0.195*1.5 - 0.061*10 - 0.251*6.5 + 1.08*5 = 30.597 MJ/kg
    assert mesroghli_heating_value(**COAL) == pytest.approx(30.597, rel=1e-9)
    # 8% moisture: inputs x 0.92 and -0.21*8; 27.02692 MJ/kg as received, / 0.92 for dry
    assert mesroghli_heating_value(**COAL, moisture=8.0) == pytest.approx(
        27.02692 / 0.92, rel=1e-9
    )


@pytest.mark.unit
def test_mesroghli_proximate():
    # 37.777 - 0.387*10 - 0.089*35 = 30.792 MJ/kg
    assert mesroghli_proximate_heating_value(35.0, 10.0) == pytest.approx(
        30.792, rel=1e-9
    )
    # 8% moisture: 37.777 - 0.647*8 - 0.92*(0.387*10 + 0.089*35) = 26.1748 as received
    assert mesroghli_proximate_heating_value(35.0, 10.0, 8.0) == pytest.approx(
        26.1748 / 0.92, rel=1e-9
    )


@pytest.mark.unit
def test_parr():
    # 14,896 * (100 - 10.8 - 1.1) / 100 + 50 * 2 = 13,223.376 Btu/lb
    assert parr_heating_value(10.0, 2.0, MMF) == pytest.approx(13223.376 / F, rel=1e-9)
    # no ash or sulfur: the mineral-matter-free value
    assert parr_heating_value(0.0, 0.0, MMF) == pytest.approx(MMF)
    # nearly pure mineral matter: negative (the property package clips it at zero)
    assert parr_heating_value(99.0, 0.0, MMF) < 0


@pytest.mark.unit
def test_surrogates_agree_for_ordinary_coal():
    # below 30% ash the surrogates agree within a few percent
    values = [
        igt_heating_value(**COAL),
        mesroghli_heating_value(**COAL),
        parr_heating_value(10.0, 2.0, MMF),
    ]
    assert max(values) / min(values) < 1.04


@pytest.mark.unit
def test_pyomo_expressions():
    # the same functions build Pyomo expressions
    m = ConcreteModel()
    m.c = Var(initialize=COAL["carbon"])
    expr = igt_heating_value(
        m.c, COAL["hydrogen"], COAL["nitrogen"], COAL["sulfur"], COAL["ash"]
    )
    assert value(expr) == pytest.approx(igt_heating_value(**COAL), rel=1e-12)
