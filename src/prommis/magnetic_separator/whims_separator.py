#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""
Wet High-Intensity Magnetic Separator (WHIMS) unit model built on top
of :mod:`solid_psd_properties`, the per-component slurry PSD property package.

Total recovery is the sum of a magnetically-captured fraction R_M and a
physically-entrapped fraction (Dobby & Finch's two-mechanism framing):

    R_T[k, j] = clip[ R_M[k, j] + Rp[k],  0, 1 ]

R_M follows King [1], chapter 8, eq. 8.53 -- clipped linear-in-log10 of a
magnetic force group M relative to a cut point M50:

    R_M = clip[ 0.5 + B * log10(M / M50),  0, 1 ]                     (8.53)

The magnetic force group is given by:

    M = (H * G / H_ref^2) * (rho*chi)^beta * (d_char / d_ref)^2.5
        / ((u / u_ref)^1.8 * Lm^0.8)

  where G smoothly approximates min(H, Hs)
  (G = H below saturation and Hs above saturation). The approximation
  uses a dimensionless smoothing width of 1e-6 relative to H_ref; it is
  slightly below the exact minimum near saturation. The susceptibility
  exponent beta is configurable; the d_char^2.5, u^1.8 and Lm^0.8
  exponents are carried over from King's simplified eq. 8.52. Treat the
  reconstructed correlation as requiring calibration.

King [1], eq. 8.53, reports M50 = 0.01269 and B = 0.348 for the machine
tested by Dobby and Finch. King describes these parameters as machine-specific.
The compatibility of King's M50 with this reconstructed, normalized force
group has not been established. The default reference scales are H_ref = 1 T,
d_ref = 1 m and u_ref = 1 m/s. The default dimensionless M50 = 1.98683e-14
is fitted to four in-range Table 3 hematite predictions using B = 0.348 and
susceptibility exponent 1.2. It is an illustrative fit, not a universal or
independently validated machine calibration or a verified conversion of
King's M50. Users should calibrate ``magnetic_cut_point`` for their machine,
correlation, susceptibility units and reference scales; changing a reference
scale alone does not establish a calibration. One can estimate the cut point
from magnetic-recovery observations::

    observations = [
        WHIMSCalibrationObservation(
            field=0.3, saturation_field=1.0, velocity=0.099, loading=0.33,
            diameter=14e-6, density=5200.0, susceptibility=1.91e-6,
            magnetic_recovery=0.611,
        ),
    ]
    separator = WHIMSSeparator(
        property_package=properties,
        magnetic_cut_point_option=MagneticCutPointOption.Calibrated,
        calibration_observations=observations,
    )

Calibration occurs at construction using the configured recovery slope and
susceptibility exponent and the default reference scales. Recalibrate M50 if
these settings change. This illustrates calibration, not an independently
validated parameter. Alternatively, call ``calibrate_magnetic_cut_point``
separately and supply its result with ``MagneticCutPointOption.Custom``.

REFERENCES:
  [1] King, R. P. "8 - Magnetic Separation." In Modeling and Simulation of
      Mineral Processing Systems. Butterworth-Heinemann, 2001.
      https://doi.org/10.1016/B978-0-08-051184-9.50012-2
  [2] Dobby, G. and J. A. Finch. "Capture of Mineral Particles in a High
      Gradient Magnetic Field." Powder Technology 17, no. 1 (1977): 73-82.
      https://doi.org/10.1016/0032-5910(77)85044-4
  [3] Met Dynamics. "WHIMS (Dobby and Finch)."
      https://wiki.metdynamics.com.au/view/WHIMS_(Dobby_and_Finch)

Author: Carolina Tristan
"""

import math
from dataclasses import dataclass
from enum import Enum

from pyomo.common.config import ConfigBlock, ConfigValue, In
from pyomo.environ import Constraint, Param, Var, log10
from pyomo.environ import units as pyunits
from pyomo.environ import value

from idaes.core import UnitModelBlockData, declare_process_block_class, useDefault
from idaes.core.initialization import InitializerBase
from idaes.core.scaling import CustomScalerBase
from idaes.core.util.config import is_physical_parameter_block
from idaes.core.util.exceptions import ConfigurationError
from idaes.core.util.math import smooth_max

from prommis.comminution.core.config_utils import _cfg_float
from prommis.comminution.core.smooth_functions import EPS_SMOOTH, smooth_clamp
from prommis.comminution.core.unit_utils import (
    MASS_FLOW_EPS,
    declare_factor_source,
    required_scaling_factor,
)

__author__ = "Carolina Tristan"
__all__ = [
    "WHIMSSeparator",
    "WHIMSCalibrationObservation",
    "MagneticCutPointOption",
    "calibrate_magnetic_cut_point",
]

# Exponents carried over from King [1], eq. 8.52.
_EXP_DP = 2.5
_EXP_U = 1.8
_EXP_LM = 0.8

_DEFAULT_MAGNETIC_CUT_POINT = 1.98683e-14
_LITERATURE_MAGNETIC_CUT_POINT = 0.01269


class MagneticCutPointOption(Enum):
    """Source of the WHIMS magnetic cut point M50."""

    Default = 0
    Literature = 1
    Custom = 2
    Calibrated = 3


# Relative floor added to M/M50 to keep R_M's equation finite as M -> 0
# (e.g. a fully non-magnetic gangue mineral, rho*chi -> 0) during
# initialization from a flat starting point. Expressed relative to M50 (not
# an absolute floor on M) so it is invariant to the reference scales used to
# non-dimensionalize M and to recalibration of M50 itself.
_EPS_LOG = 1e-12


@dataclass(frozen=True)
class WHIMSCalibrationObservation:
    """One magnetic-recovery observation, with physical inputs in SI units.

    Field and saturation field are in T; velocity in m/s; loading is
    dimensionless; diameter is in m; density in kg/m^3; susceptibility in
    m^3/kg; and magnetic recovery is a fraction excluding physical entrainment.
    """

    field: float
    saturation_field: float
    velocity: float
    loading: float
    diameter: float
    density: float
    susceptibility: float
    magnetic_recovery: float


def _magnetic_force_group(
    field,
    saturation,
    velocity,
    loading,
    diameter,
    density,
    susceptibility,
    field_ref,
    diameter_ref,
    velocity_ref,
    exponent,
):
    h = field / field_ref
    hs = saturation / field_ref
    saturated = field_ref * h * hs / smooth_max(h, hs, eps=EPS_SMOOTH)
    return (
        field
        * saturated
        / field_ref**2
        * (density * susceptibility) ** exponent
        * (diameter / diameter_ref) ** _EXP_DP
        / ((velocity / velocity_ref) ** _EXP_U * loading**_EXP_LM)
    )


def calibrate_magnetic_cut_point(
    observations,
    *,
    recovery_slope=0.348,
    susceptibility_exponent=1.2,
    field_ref=1.0,
    diameter_ref=1.0,
    velocity_ref=1.0,
):
    """Estimate dimensionless M50 from physical observations in SI units.

    Fit the *unclipped* equation ``0.5 + B*log10(M/M50)`` by minimizing the
    unweighted sum of squared relative magnetic-recovery errors. The force
    group uses the separator's smooth saturation field, but the tiny recovery
    smoothing and log floor are omitted in the fit. Observed recoveries must
    be strictly between zero and one: zero makes relative error undefined,
    and either endpoint may represent a clipped recovery. A fit predicting
    values outside (0, 1) is rejected rather than fitting an inappropriate
    unclipped model.

    The reference scales and exponents must match those used by the separator.
    Refit M50 when these settings change: changing H_ref also changes the
    smoothing width. Separate fitting data from validation data when assessing
    predictive accuracy.
    """
    slope = _cfg_float(recovery_slope, "recovery_slope", positive=True)
    exponent = _cfg_float(
        susceptibility_exponent, "susceptibility_exponent", positive=True
    )
    h_ref = _cfg_float(field_ref, "field_ref", positive=True)
    d_ref = _cfg_float(diameter_ref, "diameter_ref", positive=True)
    u_ref = _cfg_float(velocity_ref, "velocity_ref", positive=True)
    groups = []
    recoveries = []
    for i, obs in enumerate(observations):
        if not isinstance(obs, WHIMSCalibrationObservation):
            raise TypeError(f"observation {i} must be a WHIMSCalibrationObservation")
        vals = [
            _cfg_float(getattr(obs, name), f"observation {i} {name}", positive=True)
            for name in (
                "field",
                "saturation_field",
                "velocity",
                "loading",
                "diameter",
                "density",
                "susceptibility",
                "magnetic_recovery",
            )
        ]
        field, saturation, velocity, loading, diameter, density, chi, recovery = vals
        if recovery >= 1:
            raise ValueError(f"observation {i} magnetic_recovery must be < 1")
        group = value(
            _magnetic_force_group(
                field,
                saturation,
                velocity,
                loading,
                diameter,
                density,
                chi,
                h_ref,
                d_ref,
                u_ref,
                exponent,
            )
        )
        if not math.isfinite(group) or group <= 0:
            raise ValueError(
                f"observation {i} magnetic force group must be finite and positive"
            )
        groups.append(math.log10(group))
        recoveries.append(recovery)
    if not groups:
        raise ValueError("at least one calibration observation is required")
    min_recovery = min(recoveries)
    weights = [(min_recovery / recovery) ** 2 for recovery in recoveries]
    log_cut = math.fsum(
        weight * (group + (0.5 - recovery) / slope)
        for weight, group, recovery in zip(weights, groups, recoveries)
    ) / math.fsum(weights)
    if any(not 0 < 0.5 + slope * (group - log_cut) < 1 for group in groups):
        raise ValueError(
            "calibration predicts a clipped recovery; use different data or slope"
        )
    try:
        cut_point = 10.0**log_cut
    except OverflowError as exc:
        raise ValueError("calibrated M50 is not finite") from exc
    if not math.isfinite(cut_point) or cut_point <= 0:
        raise ValueError("calibrated M50 must be finite and positive")
    return cut_point


class WHIMSSeparatorScaler(CustomScalerBase):
    """Scaler for the WHIMS separator.

    Delegates variable scaling for the three attached state blocks to each
    block's own default scaler (``SolidPSDScaler``) via
    ``call_submodel_scaler_method``, then derives factors for the mass
    balance Constraints from those declared flow factors via
    ``required_scaling_factor``.
    """

    CONFIG = declare_factor_source(CustomScalerBase.CONFIG())

    RECOVERY_SCALING_FACTOR = 1.0

    def variable_scaling_routine(
        self, model, overwrite: bool = False, submodel_scalers: dict = None
    ):
        for state_name in ("feed_state", "mags_state", "nonmags_state"):
            self.call_submodel_scaler_method(
                submodel=getattr(model, state_name),
                method="variable_scaling_routine",
                submodel_scalers=submodel_scalers,
                overwrite=overwrite,
            )
        for t in model.flowsheet().time:
            for k in model.config.property_package.size_interval_set:
                for j in model.config.property_package.sized_solid_list:
                    self.set_variable_scaling_factor(
                        model.recovery[t, k, j],
                        self.RECOVERY_SCALING_FACTOR,
                        overwrite=overwrite,
                    )
                    self.set_variable_scaling_factor(
                        model.magnetic_recovery[t, k, j],
                        self.RECOVERY_SCALING_FACTOR,
                        overwrite=overwrite,
                    )

    def constraint_scaling_routine(
        self, model, overwrite: bool = False, submodel_scalers: dict | None = None
    ):
        for state_name in ("feed_state", "mags_state", "nonmags_state"):
            self.call_submodel_scaler_method(
                submodel=getattr(model, state_name),
                method="constraint_scaling_routine",
                submodel_scalers=submodel_scalers,
                overwrite=overwrite,
            )

        tset = model.flowsheet().time
        pp = model.config.property_package
        for t in tset:
            for k in pp.size_interval_set:
                for j in pp.sized_solid_list:
                    feed_var = model.feed_state[t].flow_mass_sized_comp_size[j, k]
                    sf = required_scaling_factor(self, feed_var)
                    self.set_constraint_scaling_factor(
                        model.mags_solid_balance[t, k, j], sf, overwrite=overwrite
                    )
                    self.set_constraint_scaling_factor(
                        model.nonmags_solid_balance[t, k, j], sf, overwrite=overwrite
                    )
                    self.set_constraint_scaling_factor(
                        model.magnetic_recovery_eqn[t, k, j],
                        1.0 / self.RECOVERY_SCALING_FACTOR,
                        overwrite=overwrite,
                    )
                    self.set_constraint_scaling_factor(
                        model.recovery_eqn[t, k, j],
                        1.0 / self.RECOVERY_SCALING_FACTOR,
                        overwrite=overwrite,
                    )


class WHIMSSeparatorInitializer(InitializerBase):
    """Initializer for the WHIMS separator.

    Both recovery equations depend only on fixed parameters (chi, rho, H,
    Hs, beta, u, Lm, M50, B, physical_entrapment_recovery) -- not on any flow -- so they're
    evaluated directly rather than solved iteratively:

      1. Initialize ``feed_state`` via its own default initializer.
      2. Evaluate ``M``, then ``magnetic_recovery`` (eq. 8.53), then total
         ``recovery = clip(magnetic_recovery +
         physical_entrapment_recovery, 0, 1)`` directly from current
         parameter values for every (size, mineral) cell.
      3. Propagate ``mags_state`` / ``nonmags_state`` from
         ``recovery * feed_state`` directly, then hand off to the caller's
         solve of the full square system.
    """

    CONFIG = InitializerBase.CONFIG()

    def initialization_routine(self, model):
        from pyomo.environ import value

        pp = model.config.property_package
        tset = model.flowsheet().time

        model.feed_state.default_initializer().initialize(model.feed_state)

        for t in tset:
            for k in pp.size_interval_set:
                for j in pp.sized_solid_list:
                    physical_recovery = value(
                        model.physical_entrapment_recovery[k]
                    )

                    r_m_raw = value(
                        0.5
                        + model.recovery_slope
                        * log10(
                            (model.M[t, k, j]) / model.magnetic_cut_point + _EPS_LOG
                        )
                    )
                    r_m = smooth_clamp(r_m_raw, 0.0, 1.0, eps=EPS_SMOOTH)
                    model.magnetic_recovery[t, k, j].set_value(r_m)

                    r_total = smooth_clamp(
                        r_m + physical_recovery, 0.0, 1.0, eps=EPS_SMOOTH
                    )
                    model.recovery[t, k, j].set_value(r_total)

                    feed_val = value(
                        model.feed_state[t].flow_mass_sized_comp_size[j, k]
                    )
                    model.mags_state[t].flow_mass_sized_comp_size[j, k].set_value(
                        r_total * feed_val
                    )
                    model.nonmags_state[t].flow_mass_sized_comp_size[j, k].set_value(
                        (1 - r_total) * feed_val
                    )

            sized = [(j, k) for j in pp.sized_solid_list for k in pp.size_interval_set]
            total_in = sum(
                value(model.feed_state[t].flow_mass_sized_comp_size[j, k])
                for j, k in sized
            )
            total_mags = sum(
                value(model.recovery[t, k, j])
                * value(model.feed_state[t].flow_mass_sized_comp_size[j, k])
                for j, k in sized
            )
            r_all = total_mags / (total_in + value(MASS_FLOW_EPS))
            for name in (
                "flow_mass_liquid_comp",
                "flow_mass_unsized_comp",
                "flow_mass_vapor_comp",
            ):
                feed_var = getattr(model.feed_state[t], name, None)
                if feed_var is None:
                    continue
                for i in feed_var:
                    feed_val = value(feed_var[i])
                    getattr(model.mags_state[t], name)[i].set_value(r_all * feed_val)
                    getattr(model.nonmags_state[t], name)[i].set_value(
                        (1 - r_all) * feed_val
                    )
            for st in (model.mags_state[t], model.nonmags_state[t]):
                st.temperature.set_value(value(model.feed_state[t].temperature))
                st.pressure.set_value(value(model.feed_state[t].pressure))
        return None


@declare_process_block_class("WHIMSSeparator")
class WHIMSSeparatorData(UnitModelBlockData):
    """
    Wet High-Intensity Magnetic Separator (WHIMS) unit model.

    Splits a mineral-by-size solid feed stream (a
    :class:`solid_psd_properties.SolidPSDStateBlock`) into a Magnetics
    stream and a Non-Magnetics stream, using the Dobby & Finch recovery
    correlation (magnetic capture, eq. 8.53) plus a physical-entrapment
    term ``physical_entrapment_recovery``, combined additively
    (R_T = magnetic_recovery + physical_entrapment_recovery), computed independently
    for every (size interval, sized solid component) cell of the
    ``flow_mass_sized_comp_size`` state. Liquid, unsized-solid, and vapor
    components follow the overall solid recovery; temperature and pressure
    are passed through unchanged.

    Ports:
        feed          (inlet)
        magnetics     (outlet)
        non_magnetics (outlet)

    Configuration:

        - ``property_package``: The property package to use for the solid PSD properties.
        - ``magnetic_field_strength``: The applied magnetic field strength H (T).
        - ``saturation_field_strength``: The saturation magnetic field strength Hs (T).
        - ``slurry_velocity``: The average slurry velocity through the matrix u (m/s).
        - ``matrix_loading``: The matrix loading Lm (kg/kg), which is the ratio of the mass of magnetic solids to the mass of matrix in the separation chamber.
        - ``magnetic_cut_point``: Positive dimensionless M50. The default is
          an illustrative hematite fit, not a universal machine calibration.
        - ``magnetic_cut_point_option``: Selects ``Default``, ``Literature``,
          ``Custom``, or ``Calibrated`` as the source of M50.
        - ``calibration_observations``: Observations used by ``Calibrated``.
          Calibration uses the configured slope and exponent and the default
          reference scales, and is not repeated when parameters change.
          Observations cannot be supplied for other cut point options.
        - ``recovery_slope``: The slope of the recovery curve B (dimensionless).
        - ``susceptibility_exponent``: The exponent for the susceptibility (dimensionless).
    """

    default_scaler = WHIMSSeparatorScaler
    default_initializer = WHIMSSeparatorInitializer

    # ------------------------------------------------------------------
    # CONFIG
    # ------------------------------------------------------------------
    CONFIG = UnitModelBlockData.CONFIG()

    CONFIG.get("dynamic")._domain = In([False])
    CONFIG.get("dynamic")._default = False
    CONFIG.get("has_holdup")._domain = In([False])
    CONFIG.get("has_holdup")._default = False

    CONFIG.declare(
        "property_package",
        ConfigValue(
            default=useDefault,
            domain=is_physical_parameter_block,
            description="Slurry PSD property package "
            "(solid_psd_properties.SolidPSDParameterBlock)",
            doc="Must expose `size_interval_set`, `sized_solid_list`, and "
            "`size_char[k]`, and build state blocks with a "
            "`flow_mass_sized_comp_size[j, k]` state Var.",
        ),
    )
    CONFIG.declare(
        "magnetic_field_strength",
        ConfigValue(
            default=1.0,
            domain=float,
            description="Applied magnetic field strength H (T).",
            doc="Initial value of the mutable Param `magnetic_field_strength`; it can be changed "
            "after build.",
        ),
    )
    CONFIG.declare(
        "saturation_field_strength",
        ConfigValue(
            default=2.0,
            domain=float,
            description="Saturation magnetic field strength Hs (T).",
            doc="Initial value of the mutable Param `saturation_field_strength`; it can be changed "
            "after build.",
        ),
    )
    CONFIG.declare(
        "slurry_velocity",
        ConfigValue(
            default=0.05,
            domain=float,
            description="Average slurry velocity through the matrix u (m/s).",
            doc="Initial value of the mutable Param `slurry_velocity`; it can be changed "
            "after build.",
        ),
    )
    CONFIG.declare(
        "matrix_loading",
        ConfigValue(
            default=0.05,
            domain=float,
            description="Matrix loading Lm (kg/kg).",
            doc="Initial value of the mutable Param `matrix_loading`; it can be changed "
            "after build.",
        ),
    )
    CONFIG.declare(
        "magnetic_cut_point_option",
        ConfigValue(
            default=MagneticCutPointOption.Custom,
            domain=In(MagneticCutPointOption),
            description="Source for the magnetic cut point M50.",
            doc="Default uses the illustrative fitted hematite cut point, "
            "Literature uses King's 0.01269 value, and Custom uses "
            "`magnetic_cut_point`. Calibrated fits M50 using "
            "`calibration_observations` at the default reference scales and "
            "does not use `magnetic_cut_point`.",
        ),
    )
    CONFIG.declare(
        "calibration_observations",
        ConfigValue(
            default=None,
            description="Magnetic-recovery observations for M50 calibration.",
            doc="A nonempty sequence of WHIMSCalibrationObservation objects, "
            "required only for the Calibrated cut point option.",
        ),
    )
    CONFIG.declare(
        "magnetic_cut_point",
        ConfigValue(
            default=_DEFAULT_MAGNETIC_CUT_POINT,
            domain=float,
            description="Magnetic cut point M50 (dimensionless).",
            doc="Positive M50. The default is a fit to Table 3 hematite "
            "predictions for the default reference scales and exponents; "
            "calibrate for the intended machine and operating conditions.",
        ),
    )
    CONFIG.declare(
        "recovery_slope",
        ConfigValue(
            default=0.348,
            domain=float,
            description="Recovery-curve slope B (dimensionless).",
            doc="Initial value of the mutable Param `recovery_slope`; it can be changed "
            "after build.",
        ),
    )
    CONFIG.declare(
        "susceptibility_exponent",
        ConfigValue(
            default=1.2,
            domain=float,
            description="Susceptibility exponent beta (dimensionless).",
            doc="Initial value of the mutable Param `susceptibility_exponent`; it can be changed "
            "after build.",
        ),
    )
    CONFIG.declare(
        "property_package_args",
        ConfigBlock(
            implicit=True,
            description="Arguments to use for constructing property packages",
        ),
    )

    # ------------------------------------------------------------------
    # BUILD
    # ------------------------------------------------------------------
    def build(self):
        super().build()

        cut_point_option = self.config.magnetic_cut_point_option
        observations = self.config.calibration_observations
        if (
            observations is not None
            and cut_point_option != MagneticCutPointOption.Calibrated
        ):
            raise ConfigurationError(
                f"{self.name}: calibration_observations requires "
                "magnetic_cut_point_option=MagneticCutPointOption.Calibrated"
            )
        if cut_point_option == MagneticCutPointOption.Default:
            cut_point = _DEFAULT_MAGNETIC_CUT_POINT
        elif cut_point_option == MagneticCutPointOption.Literature:
            cut_point = _LITERATURE_MAGNETIC_CUT_POINT
        elif cut_point_option == MagneticCutPointOption.Custom:
            cut_point = self.config.magnetic_cut_point
        elif cut_point_option == MagneticCutPointOption.Calibrated:
            if observations is None:
                raise ConfigurationError(
                    f"{self.name}: calibration_observations is required for "
                    "MagneticCutPointOption.Calibrated"
                )
            cut_point = calibrate_magnetic_cut_point(
                observations,
                recovery_slope=self.config.recovery_slope,
                susceptibility_exponent=self.config.susceptibility_exponent,
            )
        else:
            raise ConfigurationError(
                f"{self.name}: unrecognized magnetic_cut_point_option "
                f"{cut_point_option}"
            )

        if cut_point is None:
            raise ConfigurationError(
                f"{self.name}: magnetic_cut_point is required; supply a positive "
                "M50 calibrated for the correlation and reference scales."
            )
        cut_point = _cfg_float(cut_point, "magnetic_cut_point", positive=True)

        pp = self.config.property_package
        size_set = pp.size_interval_set
        mineral_set = pp.sized_solid_list
        tset = self.flowsheet().time

        # --------------------------------------------------------------
        # State blocks / ports.
        # --------------------------------------------------------------
        self.feed_state = pp.build_state_block(
            tset, defined_state=True, **self.config.property_package_args
        )
        self.mags_state = pp.build_state_block(
            tset, defined_state=False, **self.config.property_package_args
        )
        self.nonmags_state = pp.build_state_block(
            tset, defined_state=False, **self.config.property_package_args
        )

        self.add_port(name="feed", block=self.feed_state, doc="Feed solids")
        self.add_port(name="magnetics", block=self.mags_state, doc="Magnetics outlet")
        self.add_port(
            name="non_magnetics",
            block=self.nonmags_state,
            doc="Non-magnetics outlet",
        )

        # --------------------------------------------------------------
        # Reference scales for non-dimensionalizing M.
        # Defaulted to 1 in SI units.
        # --------------------------------------------------------------
        self.H_ref = Param(
            initialize=1.0,
            mutable=True,
            units=pyunits.T,
            doc="Reference field strength for non-dimensionalizing H.",
        )
        self.d_ref = Param(
            initialize=1.0,
            mutable=True,
            units=pyunits.m,
            doc="Reference length for non-dimensionalizing d_p.",
        )
        self.u_ref = Param(
            initialize=1.0,
            mutable=True,
            units=pyunits.m / pyunits.s,
            doc="Reference velocity for non-dimensionalizing u.",
        )

        # --------------------------------------------------------------
        # WHIMS operating parameters
        # --------------------------------------------------------------
        self.magnetic_field_strength = Param(
            initialize=self.config.magnetic_field_strength,
            mutable=True,
            units=pyunits.T,
            doc="Applied magnetic field strength, H",
        )
        self.saturation_field_strength = Param(
            initialize=self.config.saturation_field_strength,
            mutable=True,
            units=pyunits.T,
            doc="Saturation magnetic field strength, Hs",
        )
        self.slurry_velocity = Param(
            initialize=self.config.slurry_velocity,
            mutable=True,
            units=pyunits.m / pyunits.s,
            doc="Average slurry velocity through the matrix, u",
        )
        self.matrix_loading = Param(
            initialize=self.config.matrix_loading,
            mutable=True,
            units=pyunits.dimensionless,
            doc="Matrix loading Lm = ratio of mass of magnetic solids to "
            "mass of matrix in the separation chamber (kg/kg).",
        )
        self.magnetic_cut_point = Param(
            initialize=cut_point,
            mutable=True,
            units=pyunits.dimensionless,
            doc="Magnetic cut point, M50 (dimensionless) at which the recovery is 0.5.",
        )
        self.recovery_slope = Param(
            initialize=self.config.recovery_slope,
            mutable=True,
            units=pyunits.dimensionless,
            doc="Recovery-curve slope (coefficient of the log term), B. ",
        )
        self.susceptibility_exponent = Param(
            initialize=self.config.susceptibility_exponent,
            mutable=True,
            units=pyunits.dimensionless,
            doc="Susceptibility exponent. Default 1.2 "
            "carried over from King's model.",
        )

        # --------------------------------------------------------------
        # Per (size, mineral) susceptibility and density, and per-size
        # physical-entrapment recovery Rp.
        # --------------------------------------------------------------
        self.chi = Param(
            size_set,
            mineral_set,
            initialize=1e-7,
            mutable=True,
            units=pyunits.m**3 / pyunits.kg,
            doc="Mass magnetic susceptibility, chi[k, j]",
        )
        self.rho = Param(
            size_set,
            mineral_set,
            initialize=2700.0,
            mutable=True,
            units=pyunits.kg / pyunits.m**3,
            doc="Mineral density, rho[k, j] (kg/m3)",
        )
        self.physical_entrapment_recovery = Param(
            size_set,
            initialize=0.0,
            mutable=True,
            units=pyunits.dimensionless,
            doc="Fraction recovered to magnetics by physical entrapment "
            "per size interval, R_p[k].",
        )

        # --------------------------------------------------------------
        # Recovery variables: magnetic-capture-only R_M, and total R_T
        # (named `recovery`).
        # --------------------------------------------------------------
        self.magnetic_recovery = Var(
            tset,
            size_set,
            mineral_set,
            initialize=0.5,
            bounds=(0, 1),
            units=pyunits.dimensionless,
            doc="Magnetically-captured recovery fraction (eq. 8.53), "
            "per (size interval, mineral).",
        )
        self.recovery = Var(
            tset,
            size_set,
            mineral_set,
            initialize=0.5,
            bounds=(0, 1),
            units=pyunits.dimensionless,
            doc="Total recovery to magnetics, clip(magnetic_recovery + "
            "physical_entrapment_recovery, 0, 1), "
            "per (size interval, mineral).",
        )

        @self.Expression(
            tset,
            size_set,
            mineral_set,
            doc="Magnetic force group M",
        )
        def G(b, t, k, j):
            h = b.magnetic_field_strength / b.H_ref
            hs = b.saturation_field_strength / b.H_ref
            return b.H_ref * h * hs / smooth_max(h, hs, eps=EPS_SMOOTH)

        @self.Expression(
            tset,
            size_set,
            mineral_set,
            doc="Magnetic force group M",
        )
        def M(b, t, k, j):
            H_star = b.magnetic_field_strength / b.H_ref
            d_star = pp.size_char[k] / b.d_ref
            u_star = b.slurry_velocity / b.u_ref
            rhochi = b.rho[k, j] * b.chi[k, j]  # dimensionless: kg/m3 * m3/kg
            return (
                H_star
                * (b.G[t, k, j] / b.H_ref)
                * rhochi**b.susceptibility_exponent
                * d_star**_EXP_DP
                / (u_star**_EXP_U * b.matrix_loading**_EXP_LM)
            )

        # --------------------------------------------------------------
        # Magnetic-capture recovery R_M = f(M)
        # R_M, eq. 8.53 -- clipped linear-in-log10.
        # --------------------------------------------------------------
        @self.Constraint(
            tset,
            size_set,
            mineral_set,
            doc="Magnetic-capture recovery, eq. 8.53",
        )
        def magnetic_recovery_eqn(b, t, k, j):
            r_raw = 0.5 + b.recovery_slope * log10(
                b.M[t, k, j] / b.magnetic_cut_point + _EPS_LOG
            )
            return b.magnetic_recovery[t, k, j] == smooth_clamp(
                r_raw, 0.0, 1.0, eps=EPS_SMOOTH
            )

        # --------------------------------------------------------------
        # R_T = clip(magnetic_recovery + physical_entrapment_recovery, 0, 1)
        # --------------------------------------------------------------
        @self.Constraint(
            tset,
            size_set,
            mineral_set,
            doc="Total recovery R_T = clip(magnetic_recovery + "
            "physical_entrapment_recovery, 0, 1)",
        )
        def recovery_eqn(b, t, k, j):
            return b.recovery[t, k, j] == smooth_clamp(
                b.magnetic_recovery[t, k, j]
                + b.physical_entrapment_recovery[k],
                0.0,
                1.0,
                eps=EPS_SMOOTH,
            )

        # --------------------------------------------------------------
        # Mass balances on the single joint state variable.
        # --------------------------------------------------------------
        @self.Constraint(
            tset,
            size_set,
            mineral_set,
            doc="Magnetics solid mass flow per (size, mineral)",
        )
        def mags_solid_balance(b, t, k, j):
            return b.mags_state[t].flow_mass_sized_comp_size[j, k] == (
                b.recovery[t, k, j] * b.feed_state[t].flow_mass_sized_comp_size[j, k]
            )

        @self.Constraint(
            tset,
            size_set,
            mineral_set,
            doc="Non-magnetics solid mass flow per (size, mineral)",
        )
        def nonmags_solid_balance(b, t, k, j):
            return (
                b.nonmags_state[t].flow_mass_sized_comp_size[j, k]
                == (1 - b.recovery[t, k, j])
                * b.feed_state[t].flow_mass_sized_comp_size[j, k]
            )

        # --------------------------------------------------------------
        # Convenience: overall (mass-weighted) recovery.
        # --------------------------------------------------------------
        @self.Expression(tset, doc="Overall (mass-weighted) total recovery")
        def overall_recovery(b, t):
            total_in = sum(
                b.feed_state[t].flow_mass_sized_comp_size[j, k]
                for k in size_set
                for j in mineral_set
            )
            total_mags = sum(
                b.recovery[t, k, j] * b.feed_state[t].flow_mass_sized_comp_size[j, k]
                for k in size_set
                for j in mineral_set
            )
            return total_mags / (total_in + MASS_FLOW_EPS)

        # --------------------------------------------------------------
        # Non-PSD streams: liquids, unsized solids, and vapors follow the
        # overall solid recovery; T and P pass through.
        # --------------------------------------------------------------
        def _follows_solids(name, index_set, doc):
            def rule(b, t, i):
                return b.mags_state[t].component(name)[i] == (
                    b.overall_recovery[t] * b.feed_state[t].component(name)[i]
                )

            def rule_nm(b, t, i):
                return b.nonmags_state[t].component(name)[i] == (
                    (1 - b.overall_recovery[t]) * b.feed_state[t].component(name)[i]
                )

            self.add_component(
                f"mags_{name}_balance", Constraint(tset, index_set, rule=rule, doc=doc)
            )
            self.add_component(
                f"nonmags_{name}_balance",
                Constraint(tset, index_set, rule=rule_nm, doc=doc),
            )

        _follows_solids(
            "flow_mass_liquid_comp", pp.liquid_list, "Liquid split with solids"
        )
        if pp.unsized_solid_list:
            _follows_solids(
                "flow_mass_unsized_comp",
                pp.unsized_solid_list,
                "Unsized solid split with solids",
            )
        if pp.vapor_list:
            _follows_solids(
                "flow_mass_vapor_comp", pp.vapor_list, "Vapor split with solids"
            )

        @self.Constraint(tset, ["mags", "nonmags"], doc="Outlet temperature")
        def temperature_eqn(b, t, s):
            return (
                getattr(b, f"{s}_state")[t].temperature == b.feed_state[t].temperature
            )

        @self.Constraint(tset, ["mags", "nonmags"], doc="Outlet pressure")
        def pressure_eqn(b, t, s):
            return getattr(b, f"{s}_state")[t].pressure == b.feed_state[t].pressure
