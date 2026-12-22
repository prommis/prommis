#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""
Tests for the coal analysis configs and gcv methods of the coal PSD property package.

Every test builds a CoalPSDParameterBlock with two components ("light" and "heavy") and two
size intervals (0 and 1), and compares what the package built with values worked out by hand
(shown in the comments). Analyses are dry mass fractions; gcv is in MJ/kg, dry basis.
"""

import logging

from pyomo.environ import ConcreteModel, Expression, Param, value
from pyomo.util.check_units import assert_units_consistent

from idaes.core import FlowsheetBlock
from idaes.core.util.exceptions import ConfigurationError

import pytest

from prommis.physical_beneficiation.util.coal_psd_properties import (
    CoalPSDParameterBlock,
)

# Test coal (dry mass fractions)
#   light: ash 0.05, VM 0.36, C 0.78, H 0.052, N 0.016, S 0.007
#   heavy: ash 0.25, VM 0.25, C 0.58, H 0.038, N 0.011, S 0.020
PROXIMATE = {
    "light": {"ash": 0.05, "volatile_matter": 0.36},
    "heavy": {"ash": 0.25, "volatile_matter": 0.25},
}
ULTIMATE = {
    "light": {"C": 0.78, "H": 0.052, "N": 0.016, "S": 0.007},
    "heavy": {"C": 0.58, "H": 0.038, "N": 0.011, "S": 0.02},
}
# the same proximate analysis with a measured gcv (MJ/kg)
MEASURED = {
    "light": {"ash": 0.05, "volatile_matter": 0.36, "gcv": 30.0},
    "heavy": {"ash": 0.25, "volatile_matter": 0.25, "gcv": 30.0},
}
# refuse form: ash only (plus a measured gcv, if any) and total sulphur only
ASH_ONLY = {"light": {"ash": 0.45}, "heavy": {"ash": 0.73}}
ASH_GCV = {"light": {"ash": 0.45, "gcv": 17.0}, "heavy": {"ash": 0.73, "gcv": 7.4}}
S_ONLY = {"light": {"S": 0.012}, "heavy": {"S": 0.03}}
# mineral-matter-free heating value for "parr", MJ/kg (14,896 Btu/lb, the Isabella refuse fit)
MMF = 34.648


def _params(proximate=PROXIMATE, ultimate=ULTIMATE, **options):
    """Build a CoalPSDParameterBlock (two components, two size intervals) from the given
    analyses and options, and return it. Building it runs the package's checks and fills
    values by difference."""
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.coal = CoalPSDParameterBlock(
        size_edges=[75e-6, 300e-6, 1000e-6],
        sized_solid_component_list=["light", "heavy"],
        solid_density={"light": 1300.0, "heavy": 1800.0},
        proximate_analysis=proximate,
        ultimate_analysis=ultimate,
        **options,
    )
    return m.fs.coal


# -----------------------------------------------------------------------------
# Analyses: values found by difference, the two forms, ash in both analyses
@pytest.mark.unit
def test_both_analyses():
    p = _params()
    assert list(p.proximate_set) == ["ash", "volatile_matter", "fixed_carbon"]
    assert list(p.element_set) == ["C", "H", "N", "S", "O"]
    prox = p.proximate_mass_frac_comp_size
    ult = p.ultimate_mass_frac_comp_size
    # heavy: FC = 1 - 0.25 - 0.25 = 0.50
    assert value(prox["heavy", 0, "fixed_carbon"]) == pytest.approx(0.50, rel=1e-12)
    # heavy: O = 1 - 0.58 - 0.038 - 0.011 - 0.020 - 0.25 (ash from proximate) = 0.101
    assert value(ult["heavy", 0, "O"]) == pytest.approx(0.101, rel=1e-12)


@pytest.mark.unit
def test_proximate_fixed_carbon_by_difference():
    given = {"ash": 0.05, "volatile_matter": 0.36}
    p = _params({"light": given, "heavy": given}, ultimate=None)
    # FC = 1 - 0.05 - 0.36 = 0.59
    fc = value(p.proximate_mass_frac_comp_size["light", 0, "fixed_carbon"])
    assert fc == pytest.approx(0.59, rel=1e-12)


@pytest.mark.unit
def test_proximate_volatile_matter_by_difference():
    given = {"ash": 0.05, "fixed_carbon": 0.59}
    p = _params({"light": given, "heavy": given}, ultimate=None)
    # VM = 1 - 0.05 - 0.59 = 0.36
    vm = value(p.proximate_mass_frac_comp_size["light", 0, "volatile_matter"])
    assert vm == pytest.approx(0.36, rel=1e-12)


@pytest.mark.unit
def test_proximate_ash_by_difference():
    given = {"volatile_matter": 0.36, "fixed_carbon": 0.59}
    p = _params({"light": given, "heavy": given}, ultimate=None)
    # ash = 1 - 0.36 - 0.59 = 0.05
    ash = value(p.proximate_mass_frac_comp_size["light", 0, "ash"])
    assert ash == pytest.approx(0.05, rel=1e-12)


@pytest.mark.unit
def test_ultimate_alone_by_difference():
    # Ultimate analysis alone: any five of C, H, N, S, O, ash give the sixth. The full
    # analysis below sums to 1; each pass leaves one value out and checks it is recovered.
    full = {"C": 0.78, "H": 0.052, "N": 0.016, "S": 0.007, "O": 0.095, "ash": 0.05}
    for missing in ("C", "H", "N", "S", "O", "ash"):
        given = {key: v for key, v in full.items() if key != missing}
        p = _params(proximate=None, ultimate={"light": given, "heavy": given})
        if missing == "ash":  # ash is kept with the proximate analysis
            found = value(p.proximate_mass_frac_comp_size["light", 0, "ash"])
        else:
            found = value(p.ultimate_mass_frac_comp_size["light", 0, missing])
        assert found == pytest.approx(full[missing], rel=1e-9)
        # without proximate_analysis, ash is the only proximate key
        assert list(p.proximate_set) == ["ash"]


@pytest.mark.unit
def test_ash_from_proximate_counts_as_one_of_five():
    # C, N, S, O given, ash from proximate_analysis: H is found by difference
    ultimate = {
        "light": {"C": 0.78, "N": 0.016, "S": 0.007, "O": 0.095},
        "heavy": {"C": 0.58, "N": 0.011, "S": 0.020, "O": 0.101},
    }
    p = _params(ultimate=ultimate)
    # light: H = 1 - 0.78 - 0.016 - 0.007 - 0.095 - 0.05 = 0.052
    h = value(p.ultimate_mass_frac_comp_size["light", 0, "H"])
    assert h == pytest.approx(0.052, rel=1e-9)


@pytest.mark.unit
def test_ash_in_both_analyses_within_tolerance():
    # ash 0.003 above the proximate ash (tolerance 0.005): accepted, proximate value kept
    ultimate = {
        "light": {"C": 0.78, "H": 0.052, "N": 0.016, "S": 0.007, "ash": 0.053},
        "heavy": {"C": 0.58, "H": 0.038, "N": 0.011, "S": 0.020, "ash": 0.253},
    }
    p = _params(ultimate=ultimate)
    assert value(p.proximate_mass_frac_comp_size["light", 0, "ash"]) == 0.05


@pytest.mark.unit
def test_per_size_form():
    # proximate_analysis per component, ultimate_analysis per size interval; light carbon
    # differs between the two size intervals
    ultimate = {
        ("light", 0): {"C": 0.78, "H": 0.052, "N": 0.016, "S": 0.007},
        ("light", 1): {"C": 0.77, "H": 0.052, "N": 0.016, "S": 0.007},
        ("heavy", 0): {"C": 0.58, "H": 0.038, "N": 0.011, "S": 0.020},
        ("heavy", 1): {"C": 0.58, "H": 0.038, "N": 0.011, "S": 0.020},
    }
    p = _params(ultimate=ultimate)
    assert value(p.ultimate_mass_frac_comp_size["light", 0, "C"]) == 0.78
    assert value(p.ultimate_mass_frac_comp_size["light", 1, "C"]) == 0.77
    # the per-component proximate analysis applies to both size intervals
    assert value(p.proximate_mass_frac_comp_size["light", 1, "ash"]) == 0.05


# -----------------------------------------------------------------------------
# gcv methods: one test per surrogate. Expected values are worked out by hand from the
# test analyses (dry wt.%):
#   light: ash 5,  VM 36, C 78, H 5.2, N 1.6, S 0.7, O = 100 - 78 - 5.2 - 1.6 - 0.7 - 5 = 9.5
#   heavy: ash 25, VM 25, C 58, H 3.8, N 1.1, S 2.0, O = 100 - 58 - 3.8 - 1.1 - 2.0 - 25 = 10.1
# Each component has the same analysis in both size intervals, so both are checked.
@pytest.mark.unit
def test_gcv_igt():
    p = _params(gcv_method="igt")
    assert p.gcv_method == "igt"
    assert isinstance(p.gcv_comp_size, Expression)
    # light: [146.58*78 + 568.78*5.2 + 29.4*0.7 - 6.58*5 - 51.53*(9.5 + 1.6)] / 429.92
    #        = 13,806.59 Btu/lb / 429.92 = 32.11414 MJ/kg
    # heavy: 9,980.17 Btu/lb / 429.92 = 23.21387 MJ/kg
    for k in (0, 1):
        assert value(p.gcv_comp_size["light", k]) == pytest.approx(32.11414, rel=1e-6)
        assert value(p.gcv_comp_size["heavy", k]) == pytest.approx(23.21387, rel=1e-6)
    assert_units_consistent(p)


@pytest.mark.unit
def test_gcv_mesroghli():
    p = _params(gcv_method="mesroghli", correlation_moisture=0.05)
    assert p.gcv_method == "mesroghli"
    assert isinstance(p.gcv_comp_size, Expression)
    # M = 5 wt.%, X_ar = 0.95 X
    # light: GCV_ar = 6.971 + 0.95*(0.269*78 + 0.195*1.6 - 0.061*5 - 0.251*9.5 + 1.08*5.2)
    #                 - 0.21*5 = 28.93047 MJ/kg;  HV = 100*28.93047/95 = 30.45313 MJ/kg
    # heavy: GCV_ar = 20.98838 MJ/kg;  HV = 22.09303 MJ/kg
    for k in (0, 1):
        assert value(p.gcv_comp_size["light", k]) == pytest.approx(30.45313, rel=1e-6)
        assert value(p.gcv_comp_size["heavy", k]) == pytest.approx(22.09303, rel=1e-6)
    assert_units_consistent(p)


@pytest.mark.unit
def test_gcv_mesroghli_proximate():
    p = _params(gcv_method="mesroghli_proximate", correlation_moisture=0.03)
    assert p.gcv_method == "mesroghli_proximate"
    assert isinstance(p.gcv_comp_size, Expression)
    # M = 3 wt.%, X_ar = 0.97 X
    # light: GCV_ar = 37.777 - 0.647*3 - 0.97*(0.387*5 + 0.089*36) = 30.85117 MJ/kg
    #        HV = 100*30.85117/97 = 31.80533 MJ/kg
    # heavy: GCV_ar = 24.29300 MJ/kg;  HV = 25.04433 MJ/kg
    for k in (0, 1):
        assert value(p.gcv_comp_size["light", k]) == pytest.approx(31.80533, rel=1e-6)
        assert value(p.gcv_comp_size["heavy", k]) == pytest.approx(25.04433, rel=1e-6)
    assert_units_consistent(p)


@pytest.mark.unit
def test_gcv_parr():
    p = _params(gcv_method="parr", heating_value_mmf=MMF)
    assert p.gcv_method == "parr"
    assert isinstance(p.gcv_comp_size, Expression)
    # HV_mmf = 34.648 MJ/kg
    # light: 34.648*(100 - 1.08*5 - 0.55*0.7)/100 + 50*0.7/429.92
    #        = 34.648*0.94215 + 0.08141 = 32.72502 MJ/kg
    # heavy: 34.648*0.71900 + 0.23260 = 25.14451 MJ/kg
    for k in (0, 1):
        assert value(p.gcv_comp_size["light", k]) == pytest.approx(32.72502, rel=1e-6)
        assert value(p.gcv_comp_size["heavy", k]) == pytest.approx(25.14451, rel=1e-6)
    assert_units_consistent(p)


@pytest.mark.unit
def test_gcv_measured():
    p = _params(MEASURED, gcv_method="measured")
    assert p.gcv_method == "measured"
    assert p.gcv_source == "input"
    # measured values are stored as given, in a Param
    assert isinstance(p.gcv_comp_size, Param)
    assert value(p.gcv_comp_size["light", 0]) == 30.0


@pytest.mark.unit
def test_gcv_follows_analysis_params():
    # the surrogate gcv is an Expression of the analysis Params, so it updates when they do
    p = _params(gcv_method="igt")
    before = value(p.gcv_comp_size["light", 0])  # 32.11414 MJ/kg, see test_gcv_igt
    p.ultimate_mass_frac_comp_size["light", 0, "C"] = 0.80
    after = value(p.gcv_comp_size["light", 0])
    # C up 2 wt.%, so O + N (by difference) down 2 wt.%:
    # change = (146.58*2 + 51.53*2) / 429.92 = 0.92161 MJ/kg
    assert after - before == pytest.approx(0.92161, rel=1e-5)


# -----------------------------------------------------------------------------
# gcv_method="auto": which methods are applicable, and which one is chosen
@pytest.mark.unit
def test_auto_with_measured_gcv(caplog):
    with caplog.at_level(logging.INFO):
        p = _params(MEASURED, ULTIMATE)
    assert p.gcv_methods_applicable == [
        "measured",
        "igt",
        "mesroghli",
        "mesroghli_proximate",
        "parr",
    ]
    assert p.gcv_method == "measured"
    assert "gcv_method='auto' chose 'measured'" in caplog.text


@pytest.mark.unit
def test_auto_with_both_analyses(caplog):
    with caplog.at_level(logging.INFO):
        p = _params(PROXIMATE, ULTIMATE)
    assert p.gcv_methods_applicable == [
        "igt",
        "mesroghli",
        "mesroghli_proximate",
        "parr",
    ]
    assert p.gcv_method == "igt"
    assert (
        "gcv_method='auto' chose 'igt'; also applicable: "
        "['mesroghli', 'mesroghli_proximate', 'parr']"
    ) in caplog.text


@pytest.mark.unit
def test_auto_with_proximate_only(caplog):
    with caplog.at_level(logging.INFO):
        p = _params(PROXIMATE, ultimate=None)
    assert p.gcv_methods_applicable == ["mesroghli_proximate"]
    assert p.gcv_method == "mesroghli_proximate"
    assert "gcv_method='auto' chose 'mesroghli_proximate'" in caplog.text


@pytest.mark.unit
def test_auto_with_ultimate_only(caplog):
    ultimate = {
        "light": {"C": 0.78, "H": 0.052, "N": 0.016, "S": 0.007, "ash": 0.05},
        "heavy": {"C": 0.58, "H": 0.038, "N": 0.011, "S": 0.020, "ash": 0.25},
    }
    with caplog.at_level(logging.INFO):
        p = _params(proximate=None, ultimate=ultimate)
    assert p.gcv_methods_applicable == ["igt", "mesroghli", "parr"]
    assert p.gcv_method == "igt"
    assert "gcv_method='auto' chose 'igt'" in caplog.text


# -----------------------------------------------------------------------------
# Refuse form: proximate_analysis with ash only, ultimate_analysis with S only
@pytest.mark.unit
def test_refuse_form_parr():
    p = _params(ASH_ONLY, S_ONLY, heating_value_mmf=MMF)
    assert list(p.proximate_set) == ["ash"]
    assert list(p.element_set) == ["S"]
    assert p.gcv_methods_applicable == ["parr"]
    assert p.gcv_method == "parr"  # chosen by "auto"
    # light: 34.648*(100 - 1.08*45 - 0.55*1.2)/100 + 50*1.2/429.92
    #        = 34.648*0.50740 + 0.13956 = 17.71996 MJ/kg
    # heavy: 34.648*(100 - 1.08*73 - 0.55*3.0)/100 + 50*3.0/429.92
    #        = 34.648*0.19510 + 0.34890 = 7.10872 MJ/kg
    assert value(p.gcv_comp_size["light", 0]) == pytest.approx(17.71996, rel=1e-6)
    assert value(p.gcv_comp_size["heavy", 1]) == pytest.approx(7.10872, rel=1e-6)
    assert_units_consistent(p)


@pytest.mark.unit
def test_refuse_form_measured_and_stream_properties():
    p = _params(ASH_GCV, S_ONLY)
    assert p.gcv_methods_applicable == ["measured", "parr"]
    assert p.gcv_method == "measured"
    assert value(p.gcv_comp_size["heavy", 0]) == 7.4

    # A stream of 0.5 kg/s light and 0.5 kg/s heavy solids, plus 1 kg/s water
    m = p.parent_block().parent_block()
    m.fs.sb = p.build_state_block([0], defined_state=True)
    sb = m.fs.sb[0]
    sb.flow_mass_sized_comp_size["light", 0].fix(0.3)
    sb.flow_mass_sized_comp_size["light", 1].fix(0.2)
    sb.flow_mass_sized_comp_size["heavy", 0].fix(0.4)
    sb.flow_mass_sized_comp_size["heavy", 1].fix(0.1)
    sb.flow_mass_liquid_comp["H2O"].fix(1.0)
    # flow-weighted averages: ash = 0.5*0.45 + 0.5*0.73 = 0.59
    #                         S   = 0.5*0.012 + 0.5*0.03 = 0.021
    #                         gcv = 0.5*17.0 + 0.5*7.4 = 12.2 MJ/kg
    assert value(sb.proximate_mass_frac["ash"]) == pytest.approx(0.59, rel=1e-6)
    assert value(sb.ultimate_mass_frac["S"]) == pytest.approx(0.021, rel=1e-6)
    assert value(sb.gcv) == pytest.approx(12.2, rel=1e-6)


@pytest.mark.unit
def test_refuse_form_other_methods_not_applicable():
    with pytest.raises(ConfigurationError, match=r"applicable methods are \['parr'\]"):
        _params(ASH_ONLY, S_ONLY, gcv_method="igt")


# -----------------------------------------------------------------------------
# Messages and warnings
@pytest.mark.unit
def test_method_not_applicable_lists_all_methods():
    with pytest.raises(ConfigurationError) as err:
        _params(PROXIMATE, ultimate=None, gcv_method="igt")
    msg = str(err.value)
    assert "gcv_method='igt' needs ultimate_analysis" in msg
    assert "applicable methods are ['mesroghli_proximate']" in msg
    # every method is listed with what it needs; only the applicable one is marked
    assert "'measured'             needs gcv in proximate_analysis\n" in msg
    assert "'igt'                  needs ultimate_analysis\n" in msg
    assert (
        "'mesroghli_proximate'  needs proximate_analysis (+ correlation_moisture, "
        "default 0 = dry)   (applicable: its inputs are given)"
    ) in msg


@pytest.mark.unit
def test_low_ash_warning(caplog):
    # heavy class with 45% ash: beyond the data IGT was fitted to (<= 33%)
    proximate = {
        "light": {"ash": 0.05, "volatile_matter": 0.36},
        "heavy": {"ash": 0.45, "volatile_matter": 0.25},
    }
    ultimate = {
        "light": {"C": 0.78, "H": 0.052, "N": 0.016, "S": 0.007},
        "heavy": {"C": 0.42, "H": 0.038, "N": 0.011, "S": 0.020},
    }
    with caplog.at_level(logging.WARNING):
        _params(proximate, ultimate, gcv_method="igt")
    assert "fitted to coals with <= 33% ash, but ['heavy'] have more" in caplog.text

    # Parr is meant for high-ash material: no warning
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        _params(proximate, ultimate, gcv_method="parr", heating_value_mmf=MMF)
    assert "fitted to coals" not in caplog.text


@pytest.mark.unit
def test_correlation_moisture_ignored_by_igt(caplog):
    with caplog.at_level(logging.WARNING):
        p = _params(gcv_method="igt", correlation_moisture=0.05)
    assert "correlation_moisture is used only by" in caplog.text
    # IGT has no moisture input: the setting is kept in p.config, but the package does
    # not add a correlation_moisture parameter to the model
    assert p.config.correlation_moisture == 0.05
    assert not hasattr(p, "correlation_moisture")


@pytest.mark.unit
def test_correlation_moisture_used_by_mesroghli(caplog):
    with caplog.at_level(logging.WARNING):
        p = _params(gcv_method="mesroghli", correlation_moisture=0.05)
    assert "correlation_moisture" not in caplog.text
    assert value(p.correlation_moisture) == 0.05


# -----------------------------------------------------------------------------
# Configuration errors: gcv methods
@pytest.mark.unit
def test_error_surrogate_with_measured_gcv():
    with pytest.raises(ConfigurationError, match="would replace it"):
        _params(MEASURED, ULTIMATE, gcv_method="igt")


@pytest.mark.unit
def test_error_measured_without_gcv():
    with pytest.raises(ConfigurationError, match="needs gcv in proximate_analysis"):
        _params(PROXIMATE, ULTIMATE, gcv_method="measured")


@pytest.mark.unit
def test_error_parr_without_sulfur():
    with pytest.raises(ConfigurationError, match="gcv_method='parr' needs ash and S"):
        _params(PROXIMATE, ultimate=None, gcv_method="parr")


@pytest.mark.unit
def test_error_parr_without_heating_value_mmf():
    with pytest.raises(
        ConfigurationError, match=r"needs a positive heating_value_mmf \(got None\)"
    ):
        _params(PROXIMATE, ULTIMATE, gcv_method="parr")


@pytest.mark.unit
def test_error_refuse_form_without_heating_value_mmf():
    # "auto" chooses "parr" for the refuse form, which needs heating_value_mmf
    with pytest.raises(
        ConfigurationError, match=r"needs a positive heating_value_mmf \(got None\)"
    ):
        _params(ASH_ONLY, S_ONLY)


@pytest.mark.unit
def test_error_negative_heating_value_mmf():
    with pytest.raises(
        ConfigurationError, match=r"needs a positive heating_value_mmf \(got -34.648\)"
    ):
        _params(PROXIMATE, ULTIMATE, gcv_method="parr", heating_value_mmf=-MMF)


@pytest.mark.unit
def test_error_correlation_moisture_above_one():
    with pytest.raises(ConfigurationError, match="correlation_moisture must be"):
        _params(gcv_method="mesroghli", correlation_moisture=1.2)


@pytest.mark.unit
def test_error_invalid_method():
    with pytest.raises(ValueError, match="invalid value"):
        _params(gcv_method="channiwala_parikh")


# -----------------------------------------------------------------------------
# Configuration errors: missing or incomplete analyses
@pytest.mark.unit
def test_error_no_analysis():
    with pytest.raises(
        ConfigurationError,
        match="requires proximate_analysis, ultimate_analysis or both",
    ):
        _params(proximate=None, ultimate=None)


@pytest.mark.unit
def test_error_proximate_ash_only():
    # one of ash, VM, FC is not enough; the message points to the refuse form
    proximate = {"light": {"ash": 0.05}, "heavy": {"ash": 0.25}}
    with pytest.raises(
        ConfigurationError,
        match=r"needs at least two of .* got \['ash'\]\. For refuse data",
    ):
        _params(proximate, ultimate=None)


@pytest.mark.unit
def test_error_refuse_ash_with_full_ultimate():
    # ash only is accepted only together with S only
    with pytest.raises(
        ConfigurationError, match=r"needs at least two of .* got \['ash'\]"
    ):
        _params(ASH_ONLY, ULTIMATE)


@pytest.mark.unit
def test_error_refuse_sulfur_with_full_proximate():
    # S only is accepted only together with ash only
    with pytest.raises(
        ConfigurationError, match=r"needs at least five .* S alone is accepted only"
    ):
        _params(PROXIMATE, S_ONLY)


@pytest.mark.unit
def test_error_sulfur_only_without_proximate():
    with pytest.raises(ConfigurationError, match=r"needs at least five .* got \['S'\]"):
        _params(proximate=None, ultimate=S_ONLY)


@pytest.mark.unit
def test_error_refuse_with_ash_in_ultimate():
    # the refuse form is S only in ultimate_analysis; S and ash there is not the refuse form
    ultimate = {"light": {"S": 0.012, "ash": 0.45}, "heavy": {"S": 0.03, "ash": 0.73}}
    with pytest.raises(
        ConfigurationError, match=r"needs at least two of .* got \['ash'\]"
    ):
        _params(ASH_ONLY, ultimate)


@pytest.mark.unit
def test_error_ultimate_three_values_plus_proximate_ash():
    # C, H, S plus ash from proximate_analysis is only four of six
    ultimate = {
        "light": {"C": 0.78, "H": 0.052, "S": 0.007},
        "heavy": {"C": 0.58, "H": 0.038, "S": 0.020},
    }
    with pytest.raises(
        ConfigurationError,
        match="needs at least five .* plus ash from proximate_analysis",
    ):
        _params(PROXIMATE, ultimate)


@pytest.mark.unit
def test_error_ultimate_four_values_alone():
    # C, H, N, S without ash (and no proximate_analysis) is only four of six
    with pytest.raises(
        ConfigurationError,
        match=r"needs at least five .* got \['C', 'H', 'N', 'S'\]\. S alone",
    ):
        _params(proximate=None, ultimate=ULTIMATE)


# -----------------------------------------------------------------------------
# Configuration errors: inconsistent values
@pytest.mark.unit
def test_error_proximate_sum_not_one():
    # all three given: light 0.05 + 0.36 + 0.50 = 0.91
    proximate = {
        "light": {"ash": 0.05, "volatile_matter": 0.36, "fixed_carbon": 0.50},
        "heavy": {"ash": 0.25, "volatile_matter": 0.25, "fixed_carbon": 0.50},
    }
    with pytest.raises(ConfigurationError, match=r"ash \+ VM \+ FC = 0\.9100, not 1"):
        _params(proximate, ultimate=None)


@pytest.mark.unit
def test_error_proximate_negative_by_difference():
    # FC = 1 - 0.6 - 0.5 = -0.1
    proximate = {
        "light": {"ash": 0.6, "volatile_matter": 0.5},
        "heavy": {"ash": 0.6, "volatile_matter": 0.5},
    }
    with pytest.raises(
        ConfigurationError, match=r"fixed_carbon = -0\.1000 is not a mass fraction"
    ):
        _params(proximate, ultimate=None)


@pytest.mark.unit
def test_error_ultimate_sum_not_one():
    # all six given: light 0.78 + 0.052 + 0.016 + 0.007 + 0.2 + 0.05 = 1.105
    ultimate = {
        "light": {"C": 0.78, "H": 0.052, "N": 0.016, "S": 0.007, "O": 0.2},
        "heavy": {"C": 0.58, "H": 0.038, "N": 0.011, "S": 0.020, "O": 0.2},
    }
    with pytest.raises(
        ConfigurationError, match=r"C \+ H \+ N \+ S \+ O \+ ash = 1\.1050, not 1"
    ):
        _params(PROXIMATE, ultimate)


@pytest.mark.unit
def test_error_ultimate_negative_by_difference():
    # light O = 1 - 0.95 - 0.052 - 0.016 - 0.007 - 0.05 = -0.075
    ultimate = {
        "light": {"C": 0.95, "H": 0.052, "N": 0.016, "S": 0.007},
        "heavy": {"C": 0.58, "H": 0.038, "N": 0.011, "S": 0.020},
    }
    with pytest.raises(
        ConfigurationError, match=r"O = -0\.0750 is not a mass fraction"
    ):
        _params(PROXIMATE, ultimate)


@pytest.mark.unit
def test_error_ash_in_both_analyses_differs():
    # ash 0.02 above the proximate ash: beyond the 0.005 tolerance
    ultimate = {
        "light": {"C": 0.78, "H": 0.052, "N": 0.016, "S": 0.007, "ash": 0.07},
        "heavy": {"C": 0.58, "H": 0.038, "N": 0.011, "S": 0.020, "ash": 0.27},
    }
    with pytest.raises(
        ConfigurationError,
        match="ash 0.0700 differs from proximate_analysis ash 0.0500",
    ):
        _params(PROXIMATE, ultimate)


# -----------------------------------------------------------------------------
# Configuration errors: config format
@pytest.mark.unit
def test_error_unknown_key_in_proximate():
    # "C" belongs in ultimate_analysis
    proximate = {
        "light": {"ash": 0.05, "volatile_matter": 0.36, "C": 0.78},
        "heavy": {"ash": 0.25, "volatile_matter": 0.25, "C": 0.58},
    }
    with pytest.raises(
        ConfigurationError, match=r"proximate_analysis .* unknown keys \['C'\]"
    ):
        _params(proximate, ultimate=None)


@pytest.mark.unit
def test_error_unknown_key_in_ultimate():
    # "volatile_matter" belongs in proximate_analysis
    ultimate = {
        "light": {
            "C": 0.78,
            "H": 0.052,
            "N": 0.016,
            "S": 0.007,
            "volatile_matter": 0.36,
        },
        "heavy": {
            "C": 0.58,
            "H": 0.038,
            "N": 0.011,
            "S": 0.020,
            "volatile_matter": 0.25,
        },
    }
    with pytest.raises(
        ConfigurationError,
        match=r"ultimate_analysis .* unknown keys \['volatile_matter'\]",
    ):
        _params(PROXIMATE, ultimate)


@pytest.mark.unit
def test_error_missing_component_in_proximate():
    proximate = {"light": {"ash": 0.05, "volatile_matter": 0.36}}  # no "heavy"
    with pytest.raises(
        ConfigurationError, match=r"proximate_analysis has no entry for \('heavy', 0\)"
    ):
        _params(proximate, ultimate=None)


@pytest.mark.unit
def test_error_missing_component_in_ultimate():
    ultimate = {"heavy": {"C": 0.58, "H": 0.038, "N": 0.011, "S": 0.020}}  # no "light"
    with pytest.raises(
        ConfigurationError, match=r"ultimate_analysis has no entry for \('light', 0\)"
    ):
        _params(PROXIMATE, ultimate)


@pytest.mark.unit
def test_error_different_keys_per_component():
    # light gives VM, heavy gives FC
    proximate = {
        "light": {"ash": 0.05, "volatile_matter": 0.36},
        "heavy": {"ash": 0.25, "fixed_carbon": 0.50},
    }
    with pytest.raises(
        ConfigurationError,
        match="proximate_analysis: every component must have the same keys",
    ):
        _params(proximate, ultimate=None)
