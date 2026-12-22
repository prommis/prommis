#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""
Coal heating value: published surrogate models
==============================================

Surrogate models for the dry gross calorific value (gcv) of coal from its proximate and/or
ultimate analysis. They are used by the coal PSD property package
(prommis.physical_beneficiation.spiral_concentrator.coal_psd_properties, option ``gcv_method``),
which gives every particle class a gcv, so that every stream on a flowsheet reports its own gcv.

Every function takes dry wt.% (e.g. 65 for 65 wt.% C), as plain numbers or Pyomo
expressions, and returns the dry gross calorific value in MJ/kg, using the equations as
published. Equations published in Btu/lb are evaluated in Btu/lb and divided by
MJ_PER_KG_IN_BTU_PER_LB = 429.92 (1 MJ/kg = 429.92 Btu/lb).

=====================  ==================================================  ========
Method                 Inputs (dry wt.%)                                   Equation
=====================  ==================================================  ========
"igt"                  carbon, hydrogen, nitrogen, sulfur, ash              (1)
"mesroghli"            as "igt", plus moisture (as received)                (2)
"mesroghli_proximate"  volatile_matter, ash, plus moisture (as received)    (3)
"parr"                 ash, sulfur, plus heating_value_mmf (MJ/kg)          (4)
=====================  ==================================================  ========

"measured" (a gcv measured in the lab) is not a surrogate, but it is listed in
``HEATING_VALUE_METHODS`` with them: it is always the best choice when it exists.

Which method, and when (ash limits are those of the data each was fitted to)
----------------------------------------------------------------------------

* "measured" - use whenever float-sink fractions have measured calorific value. The
  surrogates below only estimate this value; use them when no measurement is available.
* "igt", Mason & Gandhi (1983) - the first choice for ordinary coal with an ultimate
  analysis. Fitted to 775 US coals of all ranks (Penn State and US Bureau of Mines data);
  standard deviation 129 Btu/lb (0.30 MJ/kg), and 73-123 Btu/lb (0.17-0.29 MJ/kg, after bias
  correction) on 454 coals from other laboratories. Lower scatter than the Dulong, Boie,
  Grummel-Davis and Mott-Spooner formulas on the same data, and one of the coal heating value
  options of Aspen Plus. Named after the Institute of Gas Technology, where it was developed.
  Limits: coals with <= 30% dry ash; ash enters only as a small linear term.
* "mesroghli", Mesroghli et al. (2009) Eq. 6 - the largest fitting set: 4,540 US coals from
  25 states (USGS COALQUAL), R^2 = 0.995, standard deviation 0.46 MJ/kg. It treats the
  hydrogen and oxygen of the coal itself separately from the water in the coal, and it was
  fitted to as-received analyses, so it suits wet, run-of-mine or as-received coal; ``moisture``
  is the coal's as-received moisture (0 = dry). Limits: as-received ash 0.9-32.9%; a pure empirical
  fit (its intercept leaves ~0.87 MJ/kg at 100% ash, so it overpredicts high-ash refuse).
* "mesroghli_proximate", Mesroghli et al. (2009) Eq. 4 - when only a proximate analysis
  (volatile matter, ash, moisture) exists, the most common lab report. Same data; R^2 =
  0.97 but standard deviation 1.14 MJ/kg, about 2.5 times the error of the ultimate-analysis
  form.
* "parr", the Parr formula of ASTM D388 Eq.(4) - the choice for high-ash material (refuse, tailings,
  pond slurry), or when only ash and sulfur are known. It corrects for mineral matter
  (1.08 A + 0.55 S), which the surrogates above, fitted to coals with <= 33% ash, do not.
  It needs one value for the coal, the mineral-matter-free heating value
  ``heating_value_mmf``, which depends on the coal and has no general default. Fit it to a
  few measured analyses (ash, sulfur and gross calorific value) of the same material, by
  least squares on Eq. (4); without such data, estimate it from the coal's rank (ASTM
  D388).

Equations
---------

Symbols:

    C, H, N, S, O, A, VM   carbon, hydrogen, nitrogen, sulfur, oxygen, ash and volatile
                           matter, DRY wt.% (e.g. C = 65 for 65 wt.% C).
                           O is by difference: O = 100 - C - H - N - S - A.
    M                      moisture of the coal as received, wt.% (0 = dry).
    X_ar                   value X on an as-received basis, wt.%: X_ar = X (100 - M) / 100.
    HV                     result: dry gross calorific value, MJ/kg.
    GCV_ar                 gross calorific value of the wet (as-received) coal, MJ/kg.
    HV_mmf                 mineral-matter-free gross calorific value, MJ/kg.
    Btu, Btu_mmf           HV and HV_mmf in Btu/lb, as written in ASTM D388 (Eq. 4 only).

(1) "igt" (published in Btu/lb; / 429.92 for MJ/kg):
    HV = [146.58 C + 568.78 H + 29.4 S - 6.58 A - 51.53 (O + N)] / 429.92
    N and O enter only as their sum, O + N = 100 - C - H - S - A.
(2) "mesroghli" (published on an as-received basis, so the dry inputs are first put on that
    basis and the result is returned to dry):
    GCV_ar = 6.971 + 0.269 C_ar + 0.195 N_ar - 0.061 A_ar - 0.251 O_ar + 1.08 H_ar - 0.21 M
    HV = 100 GCV_ar / (100 - M)
    H_ar and O_ar are those of the coal itself; the water's hydrogen and oxygen enter only
    through M.
(3) "mesroghli_proximate" (as-received, converted the same way):
    GCV_ar = 37.777 - 0.647 M - 0.387 A_ar - 0.089 VM_ar
    HV = 100 GCV_ar / (100 - M)
(4) "parr". ASTM D388-05, Section 9.2.1, Eq. 4 (Parr formula), as published:
        Btu_mmf = 100 (Btu - 50 S) / (100 - (1.08 A + 0.55 S))
    D388 applies it on the inherent-moisture basis; here it is applied on a dry basis.
    Solved for Btu, then divided by 429.92 (HV = Btu / 429.92, HV_mmf = Btu_mmf / 429.92):
        Btu = Btu_mmf (100 - 1.08 A - 0.55 S) / 100 + 50 S
        HV  = HV_mmf (100 - 1.08 A - 0.55 S) / 100 + 50 S / 429.92

A surrogate can give a negative value for nearly pure mineral matter; the property package
sets any negative class value to zero.

References
----------

Mason, D. M., & Gandhi, K. N. (1983). Formulas for calculating the calorific value of coal
    and coal chars: development, tests, and uses. Fuel Processing Technology, 7(1), 11-22.
    (Institute of Gas Technology, "IGT" formula.)
Mesroghli, Sh., Jorjani, E., & Chehreh Chelgani, S. (2009). Estimation of gross calorific
    value based on coal analysis using regression and artificial neural networks.
    International Journal of Coal Geology, 79, 49-54. https://doi.org/10.1016/j.coal.2009.04.002
ASTM D388-05 (2012). Standard Classification of Coals by Rank, Section 9.2.1, Eq. 4 (Parr
    formula for gross calorific value, mineral-matter-free basis). ASTM International.
    https://store.astm.org/d0388-05.html
"""

__author__ = "Lingyan Deng"

HEATING_VALUE_METHODS = ("measured", "igt", "mesroghli", "mesroghli_proximate", "parr")
MJ_PER_KG_IN_BTU_PER_LB = 429.92255  # 1 MJ/kg in Btu/lb (International Table Btu)


def igt_heating_value(carbon, hydrogen, nitrogen, sulfur, ash):
    """Dry gross heating value (MJ/kg), IGT formula of Mason & Gandhi (1983), Eq. (1).

    HV = [146.58 C + 568.78 H + 29.4 S - 6.58 A - 51.53 (O + N)] / 429.92, inputs dry wt.%,
    O = 100 - C - H - N - S - A. Fitted to 775 US coals with <= 30% dry ash; SD 129 Btu/lb
    (0.30 MJ/kg).

    nitrogen is accepted as an argument but not used in the equation directly, it enters only
    through O + N, which is taken by difference.
    """
    o_plus_n = 100 - carbon - hydrogen - sulfur - ash
    btu_lb = (
        146.58 * carbon
        + 568.78 * hydrogen
        + 29.4 * sulfur
        - 6.58 * ash
        - 51.53 * o_plus_n
    )
    return btu_lb / MJ_PER_KG_IN_BTU_PER_LB


def mesroghli_heating_value(carbon, hydrogen, nitrogen, sulfur, ash, moisture=0.0):
    """Dry gross heating value (MJ/kg), Mesroghli et al. (2009) Eq. 6, Eq. (2).

    GCV_ar = 6.971 + 0.269 C_ar + 0.195 N_ar - 0.061 A_ar - 0.251 O_ar + 1.08 H_ar - 0.21 M,
    HV = 100 GCV_ar / (100 - M), inputs dry wt.%, O = 100 - C - H - N - S - A,
    M = ``moisture`` (wt.%, as received) and X_ar = X (100 - M) / 100. Sulfur was dropped by
    the authors' stepwise regression; it enters only through oxygen by difference. Fitted to
    4,540 US coals (USGS COALQUAL), as-received ash 0.9-32.9%.
    """
    f = (100 - moisture) / 100  # dry wt.% -> as-received wt.%
    oxygen = 100 - carbon - hydrogen - nitrogen - sulfur - ash
    gcv_ar = (
        6.971
        + 0.269 * f * carbon
        + 0.195 * f * nitrogen
        - 0.061 * f * ash
        - 0.251 * f * oxygen
        + 1.08 * f * hydrogen
        - 0.21 * moisture
    )
    return 100 * gcv_ar / (100 - moisture)


def mesroghli_proximate_heating_value(volatile_matter, ash, moisture=0.0):
    """Dry gross heating value (MJ/kg), Mesroghli et al. (2009) Eq. 4, Eq. (3).

    GCV_ar = 37.777 - 0.647 M - 0.387 A_ar - 0.089 VM_ar, HV = 100 GCV_ar / (100 - M),
    inputs dry wt.%, M = ``moisture`` (wt.%, as received), X_ar = X (100 - M) / 100.
    SD 1.14 MJ/kg on 4,540 US coals.
    """
    f = (100 - moisture) / 100
    gcv_ar = 37.777 - 0.647 * moisture - 0.387 * f * ash - 0.089 * f * volatile_matter
    return 100 * gcv_ar / (100 - moisture)


def parr_heating_value(ash, sulfur, heating_value_mmf):
    """Dry gross heating value (MJ/kg), Parr formula of ASTM D388, Eq. (4).

    HV = HV_mmf (100 - 1.08 A - 0.55 S) / 100 + 50 S / 429.92, with A and S in dry wt.%,
    HV and HV_mmf = ``heating_value_mmf`` in MJ/kg: the D388 formula (in Btu/lb) solved for
    the gross calorific value and divided by 429.92.
    """
    return (
        heating_value_mmf * (100 - 1.08 * ash - 0.55 * sulfur) / 100
        + 50 * sulfur / MJ_PER_KG_IN_BTU_PER_LB
    )
