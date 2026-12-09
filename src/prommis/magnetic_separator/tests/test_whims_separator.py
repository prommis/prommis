#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Tests for the mineral-by-size WHIMS separator.

The reference cases use Dobby and Finch, "An Empirical Model of
Capture in a High Gradient Magnetic Separator and Its Use in Performance
Prediction", AIME preprint 77-B-87 (1977), Tables 2, 3 and 5.
"""

import math
from dataclasses import replace

from pyomo.environ import ConcreteModel, units, value
from pyomo.util.check_units import assert_units_equivalent

from idaes.core import FlowsheetBlock
from idaes.core.util.exceptions import ConfigurationError
from idaes.core.util.scaling import get_scaling_factor

import pytest

from prommis.comminution.properties.solid_psd_properties import SolidPSDParameterBlock
from prommis.magnetic_separator.whims_separator import (
    MagneticCutPointOption,
    WHIMSCalibrationObservation,
    WHIMSSeparator,
    WHIMSSeparatorScaler,
    calibrate_magnetic_cut_point,
)


@pytest.mark.unit
def test_physical_entrapment_recovery_domain():
    model = ConcreteModel()
    model.fs = FlowsheetBlock(dynamic=False)
    model.fs.properties = SolidPSDParameterBlock(
        size_edges=[1e-3, 2e-3, 4e-3],
        sized_solid_component_list=["Ore"],
        solid_density={"Ore": 2700.0},
    )
    model.fs.unit = unit = WHIMSSeparator(property_package=model.fs.properties)
    unit.physical_entrapment_recovery[0].set_value(0.0)
    unit.physical_entrapment_recovery[1].set_value(1.0)
    for invalid in (-0.01, 1.01, float("nan"), float("inf")):
        with pytest.raises(ValueError, match="UnitInterval"):
            unit.physical_entrapment_recovery[1].set_value(invalid)
        assert value(unit.physical_entrapment_recovery[1]) == 1.0
    assert value(unit.physical_entrapment_recovery[0]) == 0.0


@pytest.mark.unit
def test_cut_point_default_override_and_validation():
    model = ConcreteModel()
    model.fs = FlowsheetBlock(dynamic=False)
    model.fs.properties = SolidPSDParameterBlock(
        size_edges=[1e-3, 2e-3],
        sized_solid_component_list=["Ore"],
        solid_density={"Ore": 2700.0},
    )
    model.fs.default = WHIMSSeparator(property_package=model.fs.properties)
    assert value(model.fs.default.magnetic_cut_point) == pytest.approx(
        _hematite_reference_cut_point(), rel=1e-5, abs=0
    )
    with pytest.raises(ConfigurationError, match="magnetic_cut_point is required"):
        model.fs.missing = WHIMSSeparator(
            property_package=model.fs.properties, magnetic_cut_point=None
        )
    model.fs.calibrated = WHIMSSeparator(
        property_package=model.fs.properties, magnetic_cut_point=1e-8
    )
    assert value(model.fs.calibrated.magnetic_cut_point) == pytest.approx(
        1e-8, rel=1e-12, abs=0
    )
    model.fs.default_option = WHIMSSeparator(
        property_package=model.fs.properties,
        magnetic_cut_point_option=MagneticCutPointOption.Default,
    )
    assert value(model.fs.default_option.magnetic_cut_point) == pytest.approx(
        _hematite_reference_cut_point(), rel=1e-5, abs=0
    )
    model.fs.literature = WHIMSSeparator(
        property_package=model.fs.properties,
        magnetic_cut_point_option=MagneticCutPointOption.Literature,
    )
    assert value(model.fs.literature.magnetic_cut_point) == pytest.approx(
        0.01269, rel=1e-12, abs=0
    )
    for i, invalid in enumerate((0, -1, float("nan"), float("inf"))):
        with pytest.raises(ConfigurationError, match="magnetic_cut_point"):
            model.fs.add_component(
                f"invalid_{i}",
                WHIMSSeparator(
                    property_package=model.fs.properties, magnetic_cut_point=invalid
                ),
            )


@pytest.mark.unit
def test_calibrated_cut_point_option():
    model = ConcreteModel()
    model.fs = FlowsheetBlock(dynamic=False)
    model.fs.properties = SolidPSDParameterBlock(
        size_edges=[0.001, 0.002, 0.004],
        sized_solid_component_list=["Ore"],
        solid_density={"Ore": 2700.0},
    )
    slope, exponent = 0.21, 0.9
    model.fs.reference = reference = WHIMSSeparator(
        property_package=model.fs.properties,
        magnetic_field_strength=0.3,
        saturation_field_strength=0.2,
        slurry_velocity=0.08,
        matrix_loading=0.1,
        recovery_slope=slope,
        susceptibility_exponent=exponent,
    )
    for k in model.fs.properties.size_interval_set:
        reference.chi[k, "Ore"].set_value(1e-6)
    expected_cut_point = 1.4 * value(reference.M[0, 0, "Ore"])
    observations = [
        WHIMSCalibrationObservation(
            field=0.3,
            saturation_field=0.2,
            velocity=0.08,
            loading=0.1,
            diameter=value(model.fs.properties.size_char[k]),
            density=2700.0,
            susceptibility=1e-6,
            magnetic_recovery=0.5
            + slope * math.log10(value(reference.M[0, k, "Ore"]) / expected_cut_point),
        )
        for k in model.fs.properties.size_interval_set
    ]
    model.fs.fitted = fitted = WHIMSSeparator(
        property_package=model.fs.properties,
        magnetic_cut_point_option=MagneticCutPointOption.Calibrated,
        calibration_observations=observations,
        magnetic_field_strength=0.3,
        saturation_field_strength=0.2,
        slurry_velocity=0.08,
        matrix_loading=0.1,
        recovery_slope=slope,
        susceptibility_exponent=exponent,
    )
    assert value(fitted.magnetic_cut_point) == pytest.approx(
        expected_cut_point, rel=1e-10
    )
    for k in model.fs.properties.size_interval_set:
        fitted.chi[k, "Ore"].set_value(1e-6)
        fitted.feed_state[0].flow_mass_sized_comp_size["Ore", k].fix(1.0)
    fitted.feed_state[0].flow_mass_liquid_comp["H2O"].fix(0.0)
    fitted.feed_state[0].temperature.fix(298.15)
    fitted.feed_state[0].pressure.fix(101325.0)
    fitted.default_initializer().initialize(fitted)
    for k, observation in enumerate(observations):
        assert value(fitted.magnetic_recovery[0, k, "Ore"]) == pytest.approx(
            observation.magnetic_recovery, abs=1e-9
        )

    with pytest.raises(
        ConfigurationError, match="calibration_observations is required"
    ):
        model.fs.missing_observations = WHIMSSeparator(
            property_package=model.fs.properties,
            magnetic_cut_point_option=MagneticCutPointOption.Calibrated,
        )
    with pytest.raises(ValueError, match="at least one"):
        model.fs.empty_observations = WHIMSSeparator(
            property_package=model.fs.properties,
            magnetic_cut_point_option=MagneticCutPointOption.Calibrated,
            calibration_observations=[],
        )
    with pytest.raises(ValueError, match="magnetic_recovery"):
        model.fs.invalid_observation = WHIMSSeparator(
            property_package=model.fs.properties,
            magnetic_cut_point_option=MagneticCutPointOption.Calibrated,
            calibration_observations=[replace(observations[0], magnetic_recovery=1)],
        )
    with pytest.raises(ConfigurationError, match="calibration_observations requires"):
        model.fs.wrong_option = WHIMSSeparator(
            property_package=model.fs.properties,
            calibration_observations=observations,
        )


@pytest.mark.unit
def test_calibrate_cut_point_from_physical_observations():
    model = ConcreteModel()
    model.fs = FlowsheetBlock(dynamic=False)
    model.fs.properties = SolidPSDParameterBlock(
        size_edges=[0.001, 0.002, 0.004],
        sized_solid_component_list=["Ore"],
        solid_density={"Ore": 2700.0},
    )
    expected_cut_point = 2e-5
    model.fs.unit = unit = WHIMSSeparator(
        property_package=model.fs.properties,
        magnetic_field_strength=0.3,
        saturation_field_strength=0.2,
        slurry_velocity=0.08,
        matrix_loading=0.1,
        magnetic_cut_point=expected_cut_point,
    )
    unit.H_ref.set_value(2.0)
    unit.d_ref.set_value(0.01)
    unit.u_ref.set_value(0.5)
    observations = []
    for k in model.fs.properties.size_interval_set:
        unit.chi[k, "Ore"].set_value(1e-6)
        group = value(unit.M[0, k, "Ore"])
        recovery = 0.5 + 0.348 * math.log10(group / expected_cut_point)
        observations.append(
            WHIMSCalibrationObservation(
                field=0.3,
                saturation_field=0.2,
                velocity=0.08,
                loading=0.1,
                diameter=value(model.fs.properties.size_char[k]),
                density=2700.0,
                susceptibility=1e-6,
                magnetic_recovery=recovery,
            )
        )
    fitted = calibrate_magnetic_cut_point(
        observations, field_ref=2.0, diameter_ref=0.01, velocity_ref=0.5
    )
    assert fitted == pytest.approx(expected_cut_point, rel=1e-10)
    unit.magnetic_cut_point.set_value(fitted)
    for k in model.fs.properties.size_interval_set:
        unit.feed_state[0].flow_mass_sized_comp_size["Ore", k].fix(1.0)
    unit.feed_state[0].flow_mass_liquid_comp["H2O"].fix(0.0)
    unit.feed_state[0].temperature.fix(298.15)
    unit.feed_state[0].pressure.fix(101325.0)
    unit.default_initializer().initialize(unit)
    for k, obs in enumerate(observations):
        assert value(unit.magnetic_recovery[0, k, "Ore"]) == pytest.approx(
            obs.magnetic_recovery, abs=1e-9
        )
    noisy = [
        replace(observations[0], magnetic_recovery=0.35),
        replace(observations[1], magnetic_recovery=0.65),
    ]
    fitted_noisy = calibrate_magnetic_cut_point(
        noisy, field_ref=2.0, diameter_ref=0.01, velocity_ref=0.5
    )

    def objective(cut):
        return sum(
            (
                (
                    0.5
                    + 0.348 * math.log10(value(unit.M[0, k, "Ore"]) / cut)
                    - obs.magnetic_recovery
                )
                / obs.magnetic_recovery
            )
            ** 2
            for k, obs in enumerate(noisy)
        )

    assert objective(fitted_noisy) < objective(fitted_noisy * 1.01)
    assert objective(fitted_noisy) < objective(fitted_noisy / 1.01)
    with pytest.raises(ValueError, match="at least one"):
        calibrate_magnetic_cut_point([])
    with pytest.raises((ValueError, ConfigurationError), match="magnetic_recovery"):
        calibrate_magnetic_cut_point([replace(observations[0], magnetic_recovery=0)])
    with pytest.raises(ValueError, match="magnetic_recovery"):
        calibrate_magnetic_cut_point([replace(observations[0], magnetic_recovery=1)])
    with pytest.raises(ValueError, match="clipped recovery"):
        calibrate_magnetic_cut_point(
            [
                replace(observations[0], diameter=1e-9, magnetic_recovery=0.5),
                replace(observations[1], magnetic_recovery=0.5),
            ],
            field_ref=2.0,
            diameter_ref=0.01,
            velocity_ref=0.5,
        )


@pytest.mark.unit
@pytest.mark.parametrize(
    "field,saturation",
    [
        (0.0, 0.0),
        (0.0, 1.0),
        (0.2, 1.0),
        (0.999, 1.0),
        (1.0, 1.0),
        (1.001, 1.0),
        (2.0, 1.0),
        (1.0, 0.0),
    ],
)
def test_saturated_field_in_magnetic_force_group(field, saturation):
    model = ConcreteModel()
    model.fs = FlowsheetBlock(dynamic=False)
    model.fs.properties = SolidPSDParameterBlock(
        size_edges=[1e-3, 2e-3],
        sized_solid_component_list=["Ore"],
        solid_density={"Ore": 2700.0},
    )
    model.fs.unit = unit = WHIMSSeparator(
        property_package=model.fs.properties, magnetic_cut_point=1e-8
    )
    unit.magnetic_field_strength.set_value(field)
    unit.saturation_field_strength.set_value(saturation)
    # A non-default reference checks the normalization rather than hiding it.
    unit.H_ref.set_value(2.0)
    assert_units_equivalent(unit.M[0, 0, "Ore"], units.dimensionless)

    size_factor = (value(model.fs.properties.size_char[0]) / value(unit.d_ref)) ** 2.5
    velocity_factor = (value(unit.slurry_velocity) / value(unit.u_ref)) ** 1.8
    susceptibility = value(unit.rho[0, "Ore"] * unit.chi[0, "Ore"])
    other_factors = (
        susceptibility ** value(unit.susceptibility_exponent)
        * size_factor
        / (velocity_factor * value(unit.matrix_loading) ** 0.8)
    )
    expected = field * min(field, saturation) / value(unit.H_ref) ** 2
    assert value(unit.M[0, 0, "Ore"]) >= 0
    assert value(unit.M[0, 0, "Ore"]) / other_factors == pytest.approx(
        expected, abs=1e-6
    )


@pytest.mark.unit
def test_whims_scaling_routines():
    model = ConcreteModel()
    model.fs = FlowsheetBlock(dynamic=False)
    model.fs.properties = SolidPSDParameterBlock(
        size_edges=[1e-3, 2e-3, 4e-3],
        sized_solid_component_list=["Ore1", "Ore2"],
        solid_density={"Ore1": 4600.0, "Ore2": 4600.0},
    )
    model.fs.unit = WHIMSSeparator(
        property_package=model.fs.properties, magnetic_cut_point=1e-8
    )
    unit = model.fs.unit
    scaler = WHIMSSeparatorScaler()

    scaler.variable_scaling_routine(unit)

    feed_flow = unit.feed_state[0].flow_mass_sized_comp_size["Ore1", 0]
    feed_factor = get_scaling_factor(feed_flow)
    assert feed_factor is not None and feed_factor > 0
    for size in model.fs.properties.size_interval_set:
        for mineral in model.fs.properties.sized_solid_list:
            assert get_scaling_factor(unit.recovery[0, size, mineral]) == pytest.approx(
                scaler.RECOVERY_SCALING_FACTOR
            )
            assert get_scaling_factor(
                unit.magnetic_recovery[0, size, mineral]
            ) == pytest.approx(scaler.RECOVERY_SCALING_FACTOR)

    scaler.constraint_scaling_routine(unit)

    for size in model.fs.properties.size_interval_set:
        for mineral in model.fs.properties.sized_solid_list:
            assert get_scaling_factor(
                unit.mags_solid_balance[0, size, mineral]
            ) == pytest.approx(
                get_scaling_factor(
                    unit.feed_state[0].flow_mass_sized_comp_size[mineral, size]
                )
            )
            assert get_scaling_factor(
                unit.nonmags_solid_balance[0, size, mineral]
            ) == pytest.approx(
                get_scaling_factor(
                    unit.feed_state[0].flow_mass_sized_comp_size[mineral, size]
                )
            )
            assert get_scaling_factor(
                unit.magnetic_recovery_eqn[0, size, mineral]
            ) == pytest.approx(1.0 / scaler.RECOVERY_SCALING_FACTOR)
            assert get_scaling_factor(
                unit.recovery_eqn[0, size, mineral]
            ) == pytest.approx(1.0 / scaler.RECOVERY_SCALING_FACTOR)


@pytest.mark.unit
@pytest.mark.parametrize("physical_recovery", [(0.0, 0.0), (0.03, 0.07)])
def test_whims_synthetic_parameters(physical_recovery):
    """Check a synthetic example against the unsmoothed recovery equation.

    With H=1 T, Hs=2 T, and 1 SI unit reference scales, G=min(H,Hs)=1 T.
    For d=sqrt(0.0005*0.001) m and chi=0.01 m^3/kg, the dimensionless
    group is 1*(2700*0.01)^1.2*d^2.5/(0.05^1.8*0.05^0.8)
    = 0.00167504705308. With M50=0.01269 and B=0.348, recovery is
    0.5 + 0.348*log10(0.00167504705308/0.01269) = 0.193956755387.
    Other entries use the same calculation with geometric-mean bin sizes,
    clamped to [0, 1]. These are synthetic inputs, not empirical validation.
    """
    model = ConcreteModel()
    model.fs = FlowsheetBlock(dynamic=False)
    minerals = ("Nonmagnetic", "Weak", "Medium", "Strong")
    susceptibilities = (0.0, 0.01, 0.1, 1.0)  # m^3/kg
    feed = ((0.4, 0.3, 0.2, 0.1), (0.0, 0.6, 0.5, 0.4))  # kg/s
    magnetic_recovery = (
        (0.0, 0.193956755387, 0.611556755387, 1.0),
        (0.0, 0.455852851614, 0.873452851614, 1.0),
    )
    model.fs.properties = SolidPSDParameterBlock(
        size_edges=[0.0005, 0.001, 0.002],
        sized_solid_component_list=list(minerals),
        solid_density={mineral: 2700.0 for mineral in minerals},
    )
    model.fs.unit = unit = WHIMSSeparator(
        property_package=model.fs.properties, magnetic_cut_point=0.01269
    )
    for k in model.fs.properties.size_interval_set:
        unit.physical_entrapment_recovery[k].set_value(physical_recovery[k])
        for i, mineral in enumerate(minerals):
            unit.chi[k, mineral].set_value(susceptibilities[i])
            unit.feed_state[0].flow_mass_sized_comp_size[mineral, k].fix(feed[k][i])
    unit.feed_state[0].flow_mass_liquid_comp["H2O"].fix(0.0)
    unit.feed_state[0].temperature.fix(298.15)
    unit.feed_state[0].pressure.fix(101325.0)

    unit.default_initializer().initialize(unit)

    for k in model.fs.properties.size_interval_set:
        for i, mineral in enumerate(minerals):
            expected_rm = magnetic_recovery[k][i]
            expected_recovery = min(1.0, expected_rm + physical_recovery[k])
            expected_mags = feed[k][i] * expected_recovery
            expected_nonmags = feed[k][i] - expected_mags
            # A 1e-6 recovery tolerance accommodates the model's smooth
            # field and clamp approximations to these exact clipped values.
            assert value(unit.magnetic_recovery[0, k, mineral]) == pytest.approx(
                expected_rm, rel=0, abs=1e-6
            )
            assert value(unit.recovery[0, k, mineral]) == pytest.approx(
                expected_recovery, rel=0, abs=1e-6
            )
            for constraint in (
                unit.magnetic_recovery_eqn[0, k, mineral],
                unit.recovery_eqn[0, k, mineral],
                unit.mags_solid_balance[0, k, mineral],
                unit.nonmags_solid_balance[0, k, mineral],
            ):
                assert value(constraint.body) == pytest.approx(0.0, abs=1e-10)
            for state, expected in (
                (unit.mags_state[0], expected_mags),
                (unit.nonmags_state[0], expected_nonmags),
            ):
                assert value(
                    state.flow_mass_sized_comp_size[mineral, k]
                ) == pytest.approx(expected, rel=0, abs=1e-6 * feed[k][i])


# Table 2 feed fractions are on a whole-feed basis; Table 3 gives magnetic
# recovery. The 6.4 um and 33.1 um bins are outside the regression range for
# particle size and magnetic recovery, respectively.
_HEMATITE_BINS = (
    # mean size (um), total feed fraction, hematite feed fraction, R_M
    (10.2, 0.123, 0.060, 0.486),
    (14.0, 0.302, 0.148, 0.611),
    (19.4, 0.268, 0.185, 0.733),
    (25.7, 0.134, 0.134, 0.838),
)

# The fit's max recovery relative error is 0.525%; non-magnetics flow amplifies
# that to 0.740%, so the flow tolerance is rounded up to 0.8%.
_HEMATITE_RECOVERY_REL_TOL = 0.006
_HEMATITE_FLOW_REL_TOL = 0.008
_CONCENTRATE_K_SCALE = 4 * math.pi * 1e-4
_TIN_CONCENTRATE_ROWS = (
    # mean size (um), table k, magnetic recovery
    (15.0, 4.2, 0.53),
    (21.2, 4.2, 0.66),
    (28.0, 4.2, 0.74),
    (15.0, 1.4, 0.33),
    (21.2, 1.4, 0.46),
    (28.0, 1.4, 0.54),
)


def _hematite_reference_cut_point():
    """Fit M50 by unweighted least squares of relative Table 3 errors."""
    density = 5200.0  # kg/m^3, Table 1
    mass_susceptibility_si = 152e-6 * 4 * math.pi * 1e-3  # m^3/kg, Table 1
    field, velocity, loading = 0.3, 0.099, 0.33  # T, m/s, dimensionless
    recovery_slope = 0.348
    anchor_size, anchor_recovery = 14.0, 0.611  # um, Table 3
    group = (
        field**2
        * (density * mass_susceptibility_si) ** 1.2
        * (anchor_size * 1e-6) ** 2.5
        / (velocity**1.8 * loading**0.8)
    )
    baseline_recoveries = [
        anchor_recovery + recovery_slope * 2.5 * math.log10(diameter / anchor_size)
        for diameter, _, _, _ in _HEMATITE_BINS
    ]
    relative_weights = [1 / recovery**2 for _, _, _, recovery in _HEMATITE_BINS]
    recovery_offset = sum(
        weight * (expected - baseline)
        for weight, (_, _, _, expected), baseline in zip(
            relative_weights, _HEMATITE_BINS, baseline_recoveries
        )
    ) / sum(relative_weights)
    fitted_anchor_recovery = anchor_recovery + recovery_offset
    return group / 10 ** ((fitted_anchor_recovery - 0.5) / recovery_slope)


def _tin_concentrate_reference_cut_point():
    """Fit M50 to in-range Table 5 recoveries by relative least squares."""
    field, velocity, loading = 0.2, 0.156, 0.04
    recovery_slope = 0.348
    groups = [
        field**2
        * (_CONCENTRATE_K_SCALE * susceptibility) ** 1.2
        * (diameter * 1e-6) ** 2.5
        / (velocity**1.8 * loading**0.8)
        for diameter, susceptibility, _ in _TIN_CONCENTRATE_ROWS
    ]
    relative_weights = [1 / recovery**2 for _, _, recovery in _TIN_CONCENTRATE_ROWS]
    fitted_intercept = sum(
        weight * (recovery - recovery_slope * math.log10(group))
        for weight, (_, _, recovery), group in zip(
            relative_weights, _TIN_CONCENTRATE_ROWS, groups
        )
    ) / sum(relative_weights)
    return 10 ** ((0.5 - fitted_intercept) / recovery_slope)


@pytest.mark.unit
def test_whims_dobby_finch_hematite_predictions():
    """Compare in-range size recoveries with the paper's predictions.

    The paper reports mass susceptibility in CGS; convert to SI via
    chi_SI = 4*pi*1e-3*chi_CGS and use the Table 1 hematite density. Since the
    paper does not establish M50 for this dimensionless group, use the default
    fitted to all four in-range Table 3 recoveries by minimizing the unweighted
    sum of squared relative errors. This tests the fitted trend, not independent
    predictive accuracy.

    The mesh starts at an arbitrary 8 um edge, not specified by the paper;
    subsequent edges are chosen so geometric-mean sizes match the reported
    mean sizes. Table 2 does not provide the actual size-bin edges.

    The feed is the retained hematite portion of a 1 kg/s whole-feed basis;
    it excludes gangue and the two omitted size fractions.
    """
    edges_um = [8.0]
    for diameter, _, _, _ in _HEMATITE_BINS:
        edges_um.append(diameter**2 / edges_um[-1])

    density = 5200.0  # kg/m^3, Table 1
    susceptibility = 152e-6 * 4 * math.pi * 1e-3  # m^3/kg, Table 1
    field, velocity, loading = 0.3, 0.099, 0.33  # T, m/s, dimensionless
    model = ConcreteModel()
    model.fs = FlowsheetBlock(dynamic=False)
    model.fs.properties = SolidPSDParameterBlock(
        size_edges=[edge * 1e-6 for edge in edges_um],
        sized_solid_component_list=["Hematite"],
        solid_density={"Hematite": density},
    )
    model.fs.unit = unit = WHIMSSeparator(
        property_package=model.fs.properties,
        magnetic_field_strength=field,
        saturation_field_strength=1.0,
        slurry_velocity=velocity,
        matrix_loading=loading,
    )
    for k in model.fs.properties.size_interval_set:
        unit.rho[k, "Hematite"].set_value(density)
        unit.chi[k, "Hematite"].set_value(susceptibility)
        unit.physical_entrapment_recovery[k].set_value(0.01)
        unit.feed_state[0].flow_mass_sized_comp_size["Hematite", k].fix(
            _HEMATITE_BINS[k][2]
        )
    unit.feed_state[0].flow_mass_liquid_comp["H2O"].fix(0.0)
    unit.feed_state[0].temperature.fix(298.15)
    unit.feed_state[0].pressure.fix(101325.0)

    unit.default_initializer().initialize(unit)

    # The fitted maximum relative error is about 0.525%; allow 0.6%.
    for k, (_, _, hematite, expected_rm) in enumerate(_HEMATITE_BINS):
        assert value(unit.magnetic_recovery[0, k, "Hematite"]) == pytest.approx(
            expected_rm, rel=_HEMATITE_RECOVERY_REL_TOL, abs=0
        )
        assert value(
            unit.mags_state[0].flow_mass_sized_comp_size["Hematite", k]
        ) == pytest.approx(
            hematite * (expected_rm + 0.01), rel=_HEMATITE_FLOW_REL_TOL, abs=0
        )
        assert value(
            unit.nonmags_state[0].flow_mass_sized_comp_size["Hematite", k]
        ) == pytest.approx(
            hematite * (0.99 - expected_rm), rel=_HEMATITE_FLOW_REL_TOL, abs=0
        )

    expected_feed = sum(hematite for _, _, hematite, _ in _HEMATITE_BINS)
    expected_mags = sum(
        hematite * (recovery + 0.01) for _, _, hematite, recovery in _HEMATITE_BINS
    )
    assert value(unit.feed_state[0].flow_mass_sized) == pytest.approx(expected_feed)
    assert value(unit.mags_state[0].flow_mass_sized) == pytest.approx(
        expected_mags, rel=_HEMATITE_FLOW_REL_TOL, abs=0
    )
    assert value(unit.nonmags_state[0].flow_mass_sized) == pytest.approx(
        expected_feed - expected_mags, rel=_HEMATITE_FLOW_REL_TOL, abs=0
    )


@pytest.mark.unit
def test_whims_dobby_finch_hematite_silica_feed():
    """Compare in-range size fractions of the paper's hematite-silica feed.

    Feed fractions from Table 2 are scaled to an arbitrary 1 kg/s total feed;
    material other than hematite in these bins is assumed to be silica.
    Silica susceptibility is taken as zero and its physical recovery as 1%,
    as a modeling assumption rather than a reported mineral-specific result.
    The cut point is fit to all four Table 3 hematite recoveries as described
    above.
    The mesh starts at an arbitrary 8 um edge, not specified by the paper;
    subsequent edges are chosen so geometric-mean sizes match the reported
    mean sizes. Table 2 does not provide the actual size-bin edges.
    """
    edges_um = [8.0]
    for diameter, _, _, _ in _HEMATITE_BINS:
        edges_um.append(diameter**2 / edges_um[-1])  # Geometric mean

    densities = {"Hematite": 5200.0, "Silica": 2650.0}
    model = ConcreteModel()
    model.fs = FlowsheetBlock(dynamic=False)
    model.fs.properties = SolidPSDParameterBlock(
        size_edges=[edge * 1e-6 for edge in edges_um],
        sized_solid_component_list=list(densities),
        solid_density=densities,
    )
    model.fs.unit = unit = WHIMSSeparator(
        property_package=model.fs.properties,
        magnetic_field_strength=0.3,
        saturation_field_strength=1.0,
        slurry_velocity=0.099,
        matrix_loading=0.33,
        magnetic_cut_point=_hematite_reference_cut_point(),
    )
    for k, (_, total, hematite, _) in enumerate(_HEMATITE_BINS):
        unit.physical_entrapment_recovery[k].set_value(0.01)
        for mineral, feed, susceptibility in (
            ("Hematite", hematite, 152e-6 * 4 * math.pi * 1e-3),
            ("Silica", total - hematite, 0.0),
        ):
            unit.rho[k, mineral].set_value(densities[mineral])
            unit.chi[k, mineral].set_value(susceptibility)
            unit.feed_state[0].flow_mass_sized_comp_size[mineral, k].fix(feed)
    unit.feed_state[0].flow_mass_liquid_comp["H2O"].fix(0.0)
    unit.feed_state[0].temperature.fix(298.15)
    unit.feed_state[0].pressure.fix(101325.0)

    unit.default_initializer().initialize(unit)

    for k, (_, total, hematite, expected_rm) in enumerate(_HEMATITE_BINS):
        for mineral, feed, recovery, tolerance in (
            ("Hematite", hematite, expected_rm + 0.01, _HEMATITE_FLOW_REL_TOL),
            ("Silica", total - hematite, 0.01, 1e-6),
        ):
            mags = value(unit.mags_state[0].flow_mass_sized_comp_size[mineral, k])
            nonmags = value(unit.nonmags_state[0].flow_mass_sized_comp_size[mineral, k])
            assert mags == pytest.approx(feed * recovery, rel=tolerance, abs=0)
            assert nonmags == pytest.approx(feed * (1 - recovery), rel=tolerance, abs=0)
            assert mags + nonmags == pytest.approx(feed, rel=1e-12, abs=0)
    assert value(unit.feed_state[0].flow_mass_sized) == pytest.approx(0.827)
    assert value(unit.mags_state[0].flow_mass_sized) + value(
        unit.nonmags_state[0].flow_mass_sized
    ) == pytest.approx(0.827)


@pytest.mark.unit
def test_whims_dobby_finch_concentrate_predictions():
    """Compare tin concentrate predictions with Table 5.

    Fit M50 to all six predictions within the size and recovery ranges using
    unweighted squared relative errors. Lm=0.04 is below the regression range,
    and the fitted cut point depends on the assumed susceptibility scale.
    """
    sizes_um = sorted({diameter for diameter, _, _ in _TIN_CONCENTRATE_ROWS})
    edges_um = [12.0]
    for diameter in sizes_um:
        edges_um.append(diameter**2 / edges_um[-1])

    density = 4500.0  # kg/m^3, assumed and canceled by the susceptibility
    # Susceptibility classes are modeled as pseudo-components, not minerals.
    classes = list(dict.fromkeys(k for _, k, _ in _TIN_CONCENTRATE_ROWS))
    names = {k: f"Class{i}" for i, k in enumerate(classes)}
    model = ConcreteModel()
    model.fs = FlowsheetBlock(dynamic=False)
    model.fs.properties = SolidPSDParameterBlock(
        size_edges=[edge * 1e-6 for edge in edges_um],
        sized_solid_component_list=list(names.values()),
        solid_density={name: density for name in names.values()},
    )
    model.fs.unit = unit = WHIMSSeparator(
        property_package=model.fs.properties,
        magnetic_field_strength=0.2,
        saturation_field_strength=1.0,
        slurry_velocity=0.156,
        matrix_loading=0.04,
        magnetic_cut_point=_tin_concentrate_reference_cut_point(),
    )
    for size in model.fs.properties.size_interval_set:
        for k, name in names.items():
            unit.rho[size, name].set_value(density)
            unit.chi[size, name].set_value(_CONCENTRATE_K_SCALE * k / density)
            unit.feed_state[0].flow_mass_sized_comp_size[name, size].fix(1.0)
    unit.feed_state[0].flow_mass_liquid_comp["H2O"].fix(0.0)
    unit.feed_state[0].temperature.fix(298.15)
    unit.feed_state[0].pressure.fix(101325.0)
    unit.default_initializer().initialize(unit)

    # Maximum fitted relative error is about 3.8%.
    for diameter, k, expected in _TIN_CONCENTRATE_ROWS:
        size = sizes_um.index(diameter)
        actual = value(unit.magnetic_recovery[0, size, names[k]])
        assert actual == pytest.approx(expected, rel=0.04, abs=0)
        mags = value(unit.mags_state[0].flow_mass_sized_comp_size[names[k], size])
        nonmags = value(unit.nonmags_state[0].flow_mass_sized_comp_size[names[k], size])
        assert mags == pytest.approx(actual, rel=1e-10, abs=0)
        assert nonmags == pytest.approx(1 - actual, rel=1e-10, abs=0)


@pytest.mark.unit
def test_whims_synthetic_multicomponent_nondefault_parameters():
    """This synthetic case checks the current model, not proprietary results.
    References use the exact min and clamp; 1e-6 covers smoothing errors.
    """
    minerals = ("Weak", "Strong", "Nonmagnetic")
    densities = {"Weak": 3200.0, "Strong": 4200.0, "Nonmagnetic": 2600.0}
    susceptibilities = {"Weak": 0.0005, "Strong": 0.001, "Nonmagnetic": 0.0}
    feed = ((0.25, 0.4, 0.35), (0.6, 0.2, 0.1))  # kg/s
    physical = (0.02, 0.04)
    # Hand-calculated R_M: H=0.32 T, Hs=0.20 T, u=0.08 m/s,
    # Lm=0.1, B=0.4, beta=1.1, M50=2e-6; SI reference scales are 1.
    expected_rm = (
        (0.279799243446, 0.464216138852, 0.0),
        (0.580829239110, 0.765246134516, 0.0),
    )
    model = ConcreteModel()
    model.fs = FlowsheetBlock(dynamic=False)
    model.fs.properties = SolidPSDParameterBlock(
        size_edges=[0.0004, 0.0009, 0.0016],
        sized_solid_component_list=list(minerals),
        solid_density=densities,
    )
    model.fs.unit = unit = WHIMSSeparator(
        property_package=model.fs.properties,
        magnetic_field_strength=0.32,
        saturation_field_strength=0.20,
        slurry_velocity=0.08,
        matrix_loading=0.1,
        magnetic_cut_point=2e-6,
        recovery_slope=0.4,
        susceptibility_exponent=1.1,
    )
    for size in model.fs.properties.size_interval_set:
        unit.physical_entrapment_recovery[size].set_value(physical[size])
        for i, mineral in enumerate(minerals):
            unit.rho[size, mineral].set_value(densities[mineral])
            unit.chi[size, mineral].set_value(susceptibilities[mineral])
            unit.feed_state[0].flow_mass_sized_comp_size[mineral, size].fix(
                feed[size][i]
            )
    unit.feed_state[0].flow_mass_liquid_comp["H2O"].fix(0.0)
    unit.feed_state[0].temperature.fix(298.15)
    unit.feed_state[0].pressure.fix(101325.0)
    unit.default_initializer().initialize(unit)

    for size in model.fs.properties.size_interval_set:
        for i, mineral in enumerate(minerals):
            recovery = expected_rm[size][i] + physical[size]
            mags = value(unit.mags_state[0].flow_mass_sized_comp_size[mineral, size])
            nonmags = value(
                unit.nonmags_state[0].flow_mass_sized_comp_size[mineral, size]
            )
            assert value(unit.magnetic_recovery[0, size, mineral]) == pytest.approx(
                expected_rm[size][i], rel=0, abs=1e-6
            )
            assert mags == pytest.approx(
                feed[size][i] * recovery, rel=0, abs=feed[size][i] * 1e-6
            )
            assert nonmags == pytest.approx(
                feed[size][i] * (1 - recovery), rel=0, abs=feed[size][i] * 1e-6
            )
