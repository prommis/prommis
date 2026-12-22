#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""
Partition curves
================

Partition (separation) curves for gravity and size separators, written as Pyomo expressions
so they can be used inside unit models.

Heavy-side and light-side fractions
-----------------------------------

Both curves are written in their usual form, the HEAVY-SIDE FRACTION: the fraction of
particles reporting to the heavy (sink, coarse or fast-settling) product. It rises from 0 to 1
as the particle's value (density, size or settling velocity) increases, and is 0.5 at the cut
point. For a light product, such as a spiral's clean coal, use

    light-side fraction = 1 - heavy-side fraction

Functions
---------

lynch_curve(value, cut_value, imperfection)
    Lynch function:

        Lynch = (e**(b*x) - 1) / (e**(b*x) + e**b - 2),   x = value / cut_value,
                                                          b = 1.099 / imperfection

    King et al. (1992) use the light-side form, 1 - Lynch = (e**b - 1) / (e**b + e**(b*x) - 2),
    and call it the "complementary Lynch function, LyC".

tromp_curve(value, cut_value, Ep)
    Logistic Tromp curve:

        Tromp = 1 / (1 + e**(ln3 * (cut_value - value) / Ep))

    It is 50% at the cut point and 25% / 75% at cut_value -/+ Ep, so Ep (ecart probable) is
    half the 25-75% spread, in the same units as value.

Using the two curves interchangeably
------------------------------------

The imperfection I of the Lynch function is the half-spread on the x = value / cut_value
scale, so the Tromp curve with Ep = I * cut_value has the same cut point and the same 25-75%
spread. The two then agree closely for sharp curves (large b) and differ for broad ones.
Constants fitted with one curve (e.g. King et al.'s, fitted with the Lynch function) are an
approximation when used with the other.

References
----------

Lynch, A. J. (1977). Mineral Crushing and Grinding Circuits: Their Simulation, Optimisation,
    Design and Control. Elsevier, Amsterdam. (The Lynch efficiency curve.)
King, R. P., Juckes, A. H., & Stirling, P. A. (1992). A quantitative model for the prediction
    of fine coal cleaning in a spiral concentrator. Coal Preparation, 11, 51-66.
    (Complementary Lynch function, Eqs. 2-4.)
Wills, B. A., & Finch, J. A. (2016). Wills' Mineral Processing Technology (8th ed.).
    Butterworth-Heinemann, Oxford. ISBN 978-0-08-097053-0. (Partition curves and Ep.)
"""

__author__ = "Lingyan Deng"

import math

from pyomo.environ import exp

LN3 = math.log(3.0)  # 1.0986: the Tromp curve is 25% / 75% at cut_value -/+ Ep


def lynch_curve(value, cut_value, imperfection):
    """Lynch partition curve: the HEAVY-SIDE fraction.

        Lynch = (e**(b*x) - 1) / (e**(b*x) + e**b - 2),
        x = value / cut_value,   b = 1.099 / imperfection

    It is 0 at value = 0, 0.5 at the cut point and approaches 1 for large values. The
    light-side fraction, 1 - lynch_curve(...), is the complementary Lynch function (LyC) of
    King et al. (1992).

    Computed in the equivalent form (1 - e**(-b*x)) / (1 + e**(b*(1 - x)) - 2 e**(-b*x)),
    obtained by dividing top and bottom by e**(b*x). For value >= 0 the largest exponent is
    then b (110 for a very sharp curve, imperfection = 0.01), so e**(...) cannot overflow and
    no cap is needed.

    Args:
        value: particle value (density, size or settling velocity); number or Pyomo expression
        cut_value: value with a 50% chance of reporting to either side, same units as value
        imperfection: spread of the curve on the value / cut_value scale (dimensionless)

    Returns:
        Heavy-side fraction, 0-1 (number or Pyomo expression).
    """
    x = value / cut_value
    b = 1.099 / imperfection
    return (1.0 - exp(-b * x)) / (1.0 + exp(b * (1.0 - x)) - 2.0 * exp(-b * x))


def tromp_curve(value, cut_value, Ep):
    """Logistic Tromp (partition) curve: the HEAVY-SIDE fraction.

    Fraction reporting to the heavy (sink) product, as the Tromp curve is conventionally
    drawn:

        Tromp = 1 / (1 + e**(ln3 * (cut_value - value) / Ep))

    It is 50% at value = cut_value and 25% / 75% at cut_value -/+ Ep. The light-side fraction
    is 1 - tromp_curve(...).

    No overflow guard is needed: for value >= 0 the exponent is largest at value = 0, where it
    equals ln3 * cut_value / Ep (110 when Ep = 0.01 * cut_value), well within floating-point
    range.

    Args:
        value: particle value (density, size or settling velocity); number or Pyomo expression
        cut_value: value with a 50% chance of reporting to either side, same units as value
        Ep: ecart probable, half the 25-75% spread, same units as value

    Returns:
        Heavy-side fraction, 0-1 (number or Pyomo expression).
    """
    return 1.0 / (1.0 + exp(LN3 * (cut_value - value) / Ep))
