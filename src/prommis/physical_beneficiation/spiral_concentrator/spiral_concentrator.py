#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""
Spiral Concentrator
========================

Spiral concentrator unit model based on the partition model of King et al. (1992).

The model applies to fine coal (0-1.18 mm) on a coal spiral. A particle reaches the outer
product (clean coal) by one of two paths:

* Suspension path: it stays suspended in the water and goes wherever the water goes.
* Bed path: it settles into the bed and stratifies by density; light particles move outward.

Configuration options
---------------------

property_package        Property parameter block, chosen when the flowsheet is built: passed
                        to the unit (``property_package=m.fs.psd``) or, if not passed, the
                        flowsheet's default package (``m.fs.config.default_property_package``).
                        Any package that meets the requirements below can be used, e.g.
                        CoalPSDParameterBlock for coal, or SolidPSDParameterBlock for other
                        solids (with coal_wash=False).
property_package_args   Extra arguments for building the state blocks. **default** - {}.
coal_wash               True or False. **default** - True.
                          True: coal. The property package must carry coal quality, e.g.
                             CoalPSDParameterBlock (see "Coal quality" below); build()
                             raises a ConfigurationError if it does not.
                          False: any solids described by density and size classes, e.g.
                             SolidPSDParameterBlock. No coal quality is required.
number_of_splitters     1 or 2. **default** - 1.
                          1: outer product (outside the splitter) and inner product (inside).
                          2: outer product (outside the outer splitter), middlings (between
                             the splitters) and inner product (inside the inner splitter).
                        For coal, outer = clean coal and inner = refuse (see "Splitters and
                        ports").
partition_curve         "lynch" or "tromp", used for both P_s and P_2. **default** - "lynch".
                          "lynch": Lynch function, as fitted by King et al. (1992).
                          "tromp": logistic Tromp curve with cut point and Ep.
                        Both curves are in prommis.physical_beneficiation.util.partition_curve.
settling_velocity       "concha_almendra" or "stokes", the terminal settling velocity V_T used
                        for P_s. **default** - "concha_almendra".
                          "concha_almendra": Concha & Almendra (1979) correlation for a single
                             sphere, valid from the Stokes range into the intermediate range;
                             the method in King's MODSIM spiral model (MSPIR, which calls
                             SETVEL in GENLMODS.FOR).
                          "stokes": Stokes' law, valid for particle Reynolds number below about
                             1; overestimates V_T for coarse particles (about 2x at 460 um,
                             RD 1.8).
                        King et al. (1992) do not say which method they used.
cut_point               "modsim" or "paper", the cut point vs splitter position, Eq. (8).
                        **default** - "modsim".
                          "modsim": the form in King's MODSIM (CUTPT in GRAVMODS.FOR), where
                             the coefficient grows with particle size (and, above 880 um, the
                             power too), with a floor of RD 1.2 above 880 um. It fits the
                             measured partition curves of King et al. (1992), Figs. 3-12,
                             better than the paper's Eq. 13, mainly for fine particles at
                             splitters far from the column (190-205 mm).
                          "paper": King et al. (1992) Eq. 13, a fixed 0.604 * p_r**5.4.

Property package requirements
-----------------------------

The unit model does not depend on one specific property package. It needs a package that
describes the solids as particle classes with a size and a density:

Parameter block
    size_interval_set               size classes k
    size_char[k]                    geometric-mean size of each size class
    sized_solid_list                particle (density) classes rho
    dens_mass_solid_comp[rho]       density of each particle class (mass / volume)
    liquid_list                     liquid components; must include "H2O"
    dens_mass_liquid_comp["H2O"]    water density (mass / volume)
State block
    flow_mass_sized_comp_size[rho, k]   mass flow of particle class rho in size class k
    flow_mass_liquid_comp[j]            mass flow of liquid j
    temperature, pressure               optional; passed from feed to products if present
With coal_wash=True, also
    parameter block: proximate_set, proximate_mass_frac_comp_size, gcv_comp_size
    state block:     proximate_mass_frac, gcv, energy_flow

Solids without a size (unsized solids) and a vapor phase are not supported. ``build()``
checks these names and raises a ConfigurationError listing anything missing. The PrOMMiS
SolidPSDParameterBlock (with coal_wash=False) and CoalPSDParameterBlock meet these
requirements when each density class is declared as a sized solid component:

    sized_solid_component_list = ["rho1", "rho2"]
    solid_density = {"rho1": 1305, "rho2": 1347}          # kg/m3

Relative density is the solid density divided by the package's water density.

Coal quality: ash, analyses and heating value
---------------------------------------------

Coal quality belongs to the streams, not to the unit. With CoalPSDParameterBlock
(prommis.physical_beneficiation.util.coal_psd_properties) as the property package, each particle
class (rho, k) carries its proximate analysis, ultimate analysis and dry gross calorific
value (gcv, MJ/kg; measured or from a surrogate model chosen with the package's
``gcv_method``). Every state block of the unit (feed and products) then reports the quality
of its own solids from its own flows, for example

    sp.stream("outer")[t].proximate_mass_frac["ash"]     ash, dry basis (clean coal)
    sp.stream("outer")[t].ultimate_mass_frac["S"]        total sulphur, dry basis
    sp.stream("outer")[t].gcv                            dry gcv, MJ/kg
    sp.stream("outer")[t].energy_flow                    MW

The spiral separates particles by size and density only and never changes the quality of a
particle class, so these product values are exact: each is the flow-weighted average of the
classes the product receives. As King et al. (1992) note, product ash can be calculated
"provided that the distribution of these properties across the distribution of washability
fractions in the feed material is known." Because the quality is a property of the stream, it
passes through the ports: a downstream unit (multi-gravity separator, filter, mixer, ...)
receives it with the flows and needs no input of its own.

Heating values are on a dry basis, as the gcv surrogate models are. The spiral does not
predict the moisture of its products after dewatering, so it reports no as-received heating
value.

With coal_wash=False the unit splits solids and water the same way and needs no coal quality,
so it can also be used for minerals other than coal, e.g. on SolidPSDParameterBlock. A
CoalPSD package still reports its coal quality on every stream with coal_wash=False.

Splitters and ports
-------------------

Splitter positions are indexed by ``s`` in ``splitter_set``: ``"outer"`` for one splitter, and
``"outer"`` and ``"inner"`` for two. The outer splitter is further from the inner column, so
p_r["inner"] < p_r["outer"]. ``p_r`` is a fixed Var; unfix it to let the solver choose it.
``set_splitter_position(s, distance_mm)`` fixes p_r from a distance and the trough width.

The products are named by where they leave the trough, not by what they are, so the names
stay the same whatever the solids and whether or not coal_wash is set. ``stream(p)`` returns
the state block of stream p, with p one of the names in the first column.

=========  =====================  ======================================  ==================
Port       State block            Stream                                  For coal
=========  =====================  ======================================  ==================
inlet      properties_in          Feed ("feed" in stream_set)             feed
outer      properties_outer       Outside the outer splitter: the light,  clean coal
                                  fine and suspended particles
middlings  properties_middlings   Between the splitters (2 splitters      middlings
                                  only)
inner      properties_inner       Inside the (inner) splitter: the        refuse
                                  heavy particles
=========  =====================  ======================================  ==================

For heavy-mineral separation the inner product is the concentrate; note that the fitted
constants are for coal (see "Model range").

Model range
-----------

King et al. (1992) fitted the model to one 7-turn spiral with a 240 mm wide trough, treating
Landau Colliery fines (screened at 2 mm; size and washability in their Tables I and II).
Splitters were placed between 70 and 205 mm from the inner column, so the constants in
Eqs. (4), (6) and (8) were fitted over p_r = 70/240 to 205/240 (0.29 to 0.85).

* p_r bounds: R_f in Eq. (4) reaches zero at p_r = 0.9925 and is negative beyond it, so the
  model has no physical meaning near p_r = 1. ``p_r`` therefore has hard bounds (0, 0.99).
  Values between 0.29 and 0.85 are inside the fitted range; values outside it are allowed
  but are an extrapolation. When optimizing the splitter position, tighten the bounds to the
  fitted range, e.g. ``sp.p_r["outer"].setlb(70/240); sp.p_r["outer"].setub(205/240)``.
* Trough width: the equations use only the relative position p_r, so ``trough_width`` can be
  set to another value and the model runs. Using the fitted constants for a different trough
  assumes the spiral behaves like King's spiral at the same relative position; this holds at
  best for a geometrically similar trough profile. For a different spiral, recalibrate the
  constants in Eqs. (4), (6)-(8) and V_50, I_cv against plant or test data.

Symbols
-------

==============  ========================================================  =================
Symbol          Meaning                                                   Value / units
==============  ========================================================  =================
rho             Particle (density) class
k               Size class
s               Splitter: "outer", or "outer" and "inner"
d_p[k]          Geometric-mean size per size class                        um
rho_s[rho]      Particle relative density (solid / water density)         dimensionless
rho_w           Water density (from the property package)                 kg/m**3
mu              Water viscosity at about 20 °C                            0.001 Pa.s
g               Gravitational acceleration                                9.81 m/s**2
V_50            Settling velocity with a 50% chance of staying suspended  1.86 mm/s
I_cv            Imperfection of the suspension partition curve            0.01
W               Trough width                                              240 mm
p_r[s]          Relative splitter position: distance from the inner       0.29-0.85
                column divided by the trough width                        (fitted range)
R_f[s]          Fraction of water reporting outside splitter s            0.64-0.97
V_T[rho,k]      Terminal settling velocity (Concha & Almendra or Stokes)  mm/s
P_s[rho,k]      Probability that the particle stays suspended             0-1
P_1[s,rho,k]    Recovery outside splitter s through the suspension path   0-1
I_c[s,k]        Imperfection of the bed partition curve                   computed
rho_50i[k]      Limiting cut-point density as the splitter approaches     relative density
                the inner column; depends only on particle size
rho_50[s,k]     Cut-point density at splitter s                           relative density
Ep_v            Ecart probable of the suspension curve (Tromp only)       mm/s
Ep_c[s,k]       Ecart probable of the bed curve (Tromp only)              relative density
P_2[s,rho,k]    Probability that a particle in the bed reports outside    0-1
                splitter s
Rec[s,rho,k]    Recovery outside splitter s                               0-1
F, O, M, I      Feed, outer, middlings and inner streams                  kg/s
Y[p]            Solids yield of stream p (solids in p / feed solids)      0-1
W[p]            Recovery of water to stream p (stream water / feed water) 0-1
==============  ========================================================  =================

Equations
---------

The King et al. (1992) equation number is given in brackets for reference.

(1)  Partition curves (prommis.physical_beneficiation.util.partition_curve):

     lynch_curve and tromp_curve return the HEAVY-SIDE fraction, the fraction reporting to
     the heavy (sink, fast-settling) side. The spiral's outer product (clean coal) is the
     light product, collected OUTSIDE the splitter, so the model uses the LIGHT-SIDE fraction:

         light-side fraction = 1 - heavy-side fraction

     P_s (Eq. 3, stays suspended) and P_2 (Eq. 9, bed particle reports outside the splitter)
     are both light-side fractions.
     "lynch": 1 - lynch_curve is King et al.'s complementary Lynch function, LyC
                                                                         [King Eqs. 2-4]
     "tromp": Ep = I * cut value, so both curves share the cut point and 25-75% spread.

Suspension path:

(2)  Terminal settling velocity, d_p in m, rho_p = rho_s * rho_w     [not given in the paper]
     "concha_almendra" (Concha & Almendra, 1979):
         d_star**3 = (4/3) * (rho_p - rho_w) * g * rho_w * d_p**3 / mu**2
         v_star    = 20.52 / d_star * (sqrt(1 + 0.0921 * d_star**1.5) - 1)**2
         V_T       = v_star * ((4/3) * (rho_p - rho_w) * g * mu / rho_w**2)**(1/3)
     "stokes":
         V_T       = g * d_p**2 * (rho_p - rho_w) / (18 * mu)
     For d_star below about 1 (e.g. below 60 um at RD 1.3) Concha & Almendra is within
     about 4% of Stokes' law (its small-particle limit is 4.4% above Stokes). For coarser
     particles it falls below Stokes: 0.91 x Stokes at 100 um and 0.47 x at 460 um (RD 1.8).
(3)  P_s[rho,k]    = 1 - heavy-side fraction(V_T[rho,k], V_50, I_cv)       [King Eq. 9]
                     ("tromp": Ep_v = I_cv * V_50)
     With I_cv = 0.01, P_s switches from 1 to 0 over a narrow range of V_T, so the
     partition curve of one size class has a near-vertical step at the density where
     V_T = V_50. Each class is evaluated at its geometric-mean size only. A real sieve
     class holds a range of sizes whose steps fall at different densities, which is why
     measured curves (and the lines of King et al., 1992, Fig. 15) rise smoothly instead.
(4)  R_f[s]        = 0.972 - 1.026 * p_r[s]**7.173                            [King Eq. 10]
(5)  P_1[s,rho,k]  = P_s[rho,k] * R_f[s]                         [first term of King Eq. 7]

Bed path (d_p in um):

(6)  I_c[s,k]      = 0.01 + 2.29 * d_p[k]**(-0.66) + 0.5 * p_r[s]**11         [King Eq. 11]
(7)  rho_50i[k]    = 1.197 * (log10 d_p[k])**2 - 5.219 * log10 d_p[k] + 7.248
                                                                 for d_p[k] <= 880 um
     rho_50i[k]    = 2.260                                       for d_p[k] >  880 um
                                                                              [King Eq. 12]
(8)  "paper":                                                              [King Eq. 13]
     rho_50[s,k]   = rho_50i[k] * (1 - 0.604 * p_r[s]**5.4)
     "modsim" (King's MODSIM, CUTPT in GRAVMODS.FOR; not in the paper):
     rho_50[s,k]   = rho_50i[k] * (1 - (0.45 + 0.0005 * d_p[k]) * p_r[s]**5.4)
                                                                 for d_p[k] <= 880 um
     rho_50[s,k]   = max(2.260 * (1 - (0.5 + 0.000455 * d_p[k])
                          * p_r[s]**(5.4 + 0.0083 * (d_p[k] - 880))), 1.2)
                                                                 for d_p[k] >  880 um
     The MODSIM coefficient equals the paper's 0.604 at d_p = 308 um; it is smaller for
     finer particles (0.51 at 115 um) and larger for coarser ones (0.68 at 461 um), so the
     cut point falls less with splitter position for fine particles and more for coarse
     ones. The max(..., 1.2) is written with smooth_max (eps = 1e-6).
(9)  P_2[s,rho,k]  = 1 - heavy-side fraction(rho_s[rho], rho_50[s,k], I_c[s,k])
                                                                              [King Eq. 8]
                     ("tromp": Ep_c[s,k] = I_c[s,k] * rho_50[s,k])

Recovery outside each splitter:

(10) Rec[s,rho,k]  = P_1[s,rho,k] + (1 - P_s[rho,k]) * P_2[s,rho,k]           [King Eq. 7]

Stream equations (mass balance; not in the paper), at each time t:

(11) O.solid[rho,k] = Rec[outer,rho,k] * F.solid[rho,k]
(12) M.solid[rho,k] = max(Rec[inner,rho,k] - Rec[outer,rho,k], 0) * F.solid[rho,k]
                                                                             (2 splitters)
     As in King et al. (1992), middlings are the difference between the recoveries at the
     two splitter positions. Because I_c rises steeply near the outer wall (Eq. 6), the
     model can give a very heavy particle a slightly HIGHER recovery at the outer splitter
     than at the inner one (up to about 0.1% for RD 2.2-2.7 with the outer splitter at
     190-205 mm), which would make middlings negative. Eq. (12) therefore takes
     max(..., 0), written with smooth_max (eps = 1e-6) so it stays differentiable when
     p_r is optimized; those particles then go entirely to the outer or inner product.
(13) I.solid[rho,k] = F.solid[rho,k] - O.solid[rho,k] - M.solid[rho,k]
     The inner product has no split fraction of its own: it is whatever the outer product
     (and middlings) do not take, written as the mass balance F = O + M + I.
(14) O.liquid[j]    = R_f[outer] * F.liquid[j]
(15) M.liquid[j]    = (R_f[inner] - R_f[outer]) * F.liquid[j]                  (2 splitters)
(16) I.liquid[j]    = F.liquid[j] - O.liquid[j] - M.liquid[j]
(17) Temperature and pressure of every product equal those of the feed (if the package has
     them).
(18) Y[p]  = sum(p.solid[rho,k]) / sum(F.solid[rho,k])
(19) W[p]  = p.liquid["H2O"] / F.liquid["H2O"]
     W[outer] = R_f[outer], the water recovery of King et al. (1992), Fig. 13.

References
----------

King, R. P., Juckes, A. H., & Stirling, P. A. (1992). A quantitative model for the prediction
    of fine coal cleaning in a spiral concentrator. Coal Preparation, 11, 51-66.
Concha, F., & Almendra, E. R. (1979). Settling velocities of particulate systems, 1.
    Settling velocities of individual spherical particles. International Journal of
    Mineral Processing, 5(4), 349-367. https://doi.org/10.1016/0301-7516(79)90044-2
King, R. P. MODSIM, Modular Simulator for Ore Dressing Plants: spiral model MSPIR and
    cut point CUTPT (GRAVMODS.FOR), settling velocity SETVEL (GENLMODS.FOR).
    https://github.com/schneiderclaudio/ModSIm
Stokes, G. G. (1851). On the effect of the internal friction of fluids on the motion of
    pendulums. Transactions of the Cambridge Philosophical Society, 9(Part II), 8-106.
Wills, B. A., & Finch, J. A. (2016). Wills' Mineral Processing Technology (8th ed.).
    Butterworth-Heinemann, Oxford. ISBN 978-0-08-097053-0.
    (Ch. 9 Classification: Stokes' law.)

References for the Lynch and Tromp curves are in the partition_curve module.
"""

__author__ = "Lingyan Deng"

import math

import pyomo.environ as pyo
from pyomo.common.config import Bool, ConfigDict, ConfigValue, In
from pyomo.environ import units as pyunits
from pyomo.environ import value

from idaes.core import UnitModelBlockData, declare_process_block_class, useDefault
from idaes.core.util.config import is_physical_parameter_block
from idaes.core.util.exceptions import ConfigurationError
from idaes.core.util.math import smooth_max

import numpy as np

from prommis.physical_beneficiation.util.partition_curve import lynch_curve, tromp_curve

# Names the unit model needs from the property package
_REQUIRED_PARAMETERS = (
    "size_interval_set",
    "size_char",
    "sized_solid_list",
    "dens_mass_solid_comp",
    "liquid_list",
    "dens_mass_liquid_comp",
)
_REQUIRED_STATE_VARS = ("flow_mass_sized_comp_size", "flow_mass_liquid_comp")
# Names a coal property package (CoalPSDParameterBlock) adds, needed when coal_wash=True
_COAL_PARAMETERS = ("proximate_set", "proximate_mass_frac_comp_size", "gcv_comp_size")
_COAL_STATE_PROPERTIES = ("proximate_mass_frac", "gcv", "energy_flow")


@declare_process_block_class("SpiralConcentrator")
class SpiralConcentratorData(UnitModelBlockData):
    """Spiral concentrator, King et al. (1992)."""

    CONFIG = UnitModelBlockData.CONFIG()
    CONFIG.declare(
        "property_package",
        ConfigValue(
            default=useDefault,
            domain=is_physical_parameter_block,
            description="Property package to use for the spiral streams",
            doc="""Property parameter object used to define property calculations,
**default** - useDefault.
**Valid values:** {
**useDefault** - use default package from parent model or flowsheet,
**PropertyParameterObject** - a PropertyParameterBlock object that meets the
requirements in the module docstring, e.g. SolidPSDParameterBlock.}""",
        ),
    )
    CONFIG.declare(
        "property_package_args",
        ConfigDict(
            implicit=True,
            description="Arguments to use for constructing property packages",
            doc="""A ConfigBlock with arguments to be passed to the property blocks
and used when constructing these, **default** - None.
**Valid values:** {see property package for documentation.}""",
        ),
    )
    CONFIG.declare(
        "coal_wash",
        ConfigValue(
            default=True,
            domain=Bool,
            description="Coal washing flag. **default** - True.",
            doc=(
                "True: the property package must carry coal quality (e.g. "
                "CoalPSDParameterBlock), so every stream reports its ash, analyses and gcv. "
                "False: any density- and size-classed solids (e.g. SolidPSDParameterBlock)."
            ),
        ),
    )
    CONFIG.declare(
        "number_of_splitters",
        ConfigValue(
            default=1,
            domain=In([1, 2]),
            description="Number of splitters at the foot of the spiral. **default** - 1.",
            doc="1: outer and inner products. 2: outer, middlings and inner products.",
        ),
    )
    CONFIG.declare(
        "cut_point",
        ConfigValue(
            default="modsim",
            domain=In(["modsim", "paper"]),
            description="Cut point vs splitter position, Eq. (8). **default** - 'modsim'.",
            doc=(
                "'modsim': size-dependent coefficient of King's MODSIM (CUTPT). "
                "'paper': King et al. (1992) Eq. 13."
            ),
        ),
    )
    CONFIG.declare(
        "settling_velocity",
        ConfigValue(
            default="concha_almendra",
            domain=In(["concha_almendra", "stokes"]),
            description="Terminal settling velocity model for P_s. "
            "**default** - 'concha_almendra'.",
            doc=(
                "'concha_almendra': Concha & Almendra (1979), as in King's MODSIM. "
                "'stokes': Stokes' law (particle Reynolds number below about 1)."
            ),
        ),
    )
    CONFIG.declare(
        "partition_curve",
        ConfigValue(
            default="lynch",
            domain=In(["lynch", "tromp"]),
            description="Partition curve model for P_s and P_2. **default** - 'lynch'.",
            doc=(
                "'lynch': Lynch function (King et al., 1992). "
                "'tromp': logistic Tromp curve, with Ep = imperfection * cut point. "
                "Both give the heavy-side fraction; the model uses 1 - curve."
            ),
        ),
    )

    def build(self):
        super().build()

        # ---------------------------------------------------------------------------------
        # Property package: the one passed in, or else the flowsheet's default package.
        # ---------------------------------------------------------------------------------
        self._get_property_package()
        pp = self.config.property_package
        _check_property_package(pp)
        if self.config.coal_wash:
            _check_coal_package(pp)

        time = self.flowsheet().time
        density_set = pp.sized_solid_list  # particle (density) classes rho
        size_set = pp.size_interval_set  # size classes k
        two_splitters = self.config.number_of_splitters == 2
        use_tromp = self.config.partition_curve == "tromp"
        settling_velocity = {
            "concha_almendra": concha_almendra_settling_velocity,
            "stokes": stokes_settling_velocity,
        }[self.config.settling_velocity]

        # ---------------------------------------------------------------------------------
        # State blocks and ports: one feed, two or three products
        # ---------------------------------------------------------------------------------
        args = self.config.property_package_args
        self.properties_in = pp.build_state_block(
            time, defined_state=True, doc="Feed", **args
        )
        self.properties_outer = pp.build_state_block(
            time,
            defined_state=False,
            doc="Outer product (outside the outer splitter; clean coal)",
            **args,
        )
        if two_splitters:
            self.properties_middlings = pp.build_state_block(
                time,
                defined_state=False,
                doc="Middlings (between the splitters)",
                **args,
            )
        self.properties_inner = pp.build_state_block(
            time,
            defined_state=False,
            doc="Inner product (inside the inner splitter; refuse)",
            **args,
        )
        _check_state_block(self.properties_in[time.first()])
        if self.config.coal_wash:
            _check_coal_state_block(self.properties_in[time.first()])

        self.add_port("inlet", self.properties_in)
        self.add_port("outer", self.properties_outer)
        if two_splitters:
            self.add_port("middlings", self.properties_middlings)
        self.add_port("inner", self.properties_inner)

        # Products that get a split equation; the inner product is found by mass balance
        split_products = {"outer": self.properties_outer}
        if two_splitters:
            split_products["middlings"] = self.properties_middlings
        all_products = list(split_products.values()) + [self.properties_inner]

        # ---------------------------------------------------------------------------------
        # Particle size and density from the property package
        # ---------------------------------------------------------------------------------
        @self.Expression(size_set, doc="Geometric-mean size per size class k, um")
        def d_p(blk, k):
            return pyunits.convert(pp.size_char[k], to_units=pyunits.um)

        @self.Expression(doc="Water density, kg/m3")
        def rho_w(blk):
            return pyunits.convert(
                pp.dens_mass_liquid_comp["H2O"], to_units=pyunits.kg / pyunits.m**3
            )

        @self.Expression(density_set, doc="Particle density, kg/m3")
        def rho_p(blk, rho):
            return pyunits.convert(
                pp.dens_mass_solid_comp[rho], to_units=pyunits.kg / pyunits.m**3
            )

        @self.Expression(density_set, doc="Particle relative density")
        def rho_s(blk, rho):
            return blk.rho_p[rho] / blk.rho_w

        # ---------------------------------------------------------------------------------
        # Splitters
        # ---------------------------------------------------------------------------------
        self.splitter_set = pyo.Set(
            initialize=["outer", "inner"] if two_splitters else ["outer"],
            ordered=True,
            doc="Splitters: outer and, with two splitters, inner",
        )
        self.trough_width = pyo.Param(
            initialize=240.0,
            mutable=True,
            units=pyunits.mm,
            doc="Trough width (240 mm on the spiral of King et al., 1992)",
        )
        default_p_r = {"outer": 160.0 / 240.0, "inner": 120.0 / 240.0}
        self.p_r = pyo.Var(
            self.splitter_set,
            initialize={s: default_p_r[s] for s in self.splitter_set},
            bounds=(0.0, 0.99),  # R_f < 0 above 0.9925; fitted range is 0.29-0.85
            units=pyunits.dimensionless,
            doc="Relative splitter position (distance from inner column / trough width)",
        )
        self.p_r.fix()

        @self.Expression(
            self.splitter_set, doc="Splitter distance from the inner column, mm"
        )
        def splitter_position(blk, s):
            return blk.p_r[s] * blk.trough_width

        # ---------------------------------------------------------------------------------
        # Model parameters
        # ---------------------------------------------------------------------------------
        self.mu = pyo.Param(
            initialize=1.0e-3,
            mutable=True,
            units=pyunits.Pa * pyunits.s,
            doc="Water viscosity",
        )
        self.g = pyo.Param(
            initialize=9.81,
            units=pyunits.m / pyunits.s**2,
            doc="Gravitational acceleration",
        )
        self.V_50 = pyo.Param(
            initialize=1.86,
            mutable=True,
            units=pyunits.mm / pyunits.s,
            doc="Settling velocity with a 50% chance of staying suspended",
        )
        self.I_cv = pyo.Param(
            initialize=0.01,
            mutable=True,
            units=pyunits.dimensionless,
            doc="Imperfection of the suspension partition curve",
        )

        # ---------------------------------------------------------------------------------
        # Suspension path: Eqs. (2)-(5)
        # ---------------------------------------------------------------------------------
        # Eq. (2)
        if self.config.settling_velocity == "concha_almendra":
            _check_heavier_than_water(pp, density_set)

        @self.Expression(
            density_set,
            size_set,
            doc=f"Terminal settling velocity ({self.config.settling_velocity}), "
            "mm/s",
        )
        def V_T(blk, rho, k):
            return settling_velocity(
                d_p=blk.d_p[k],
                rho_p=blk.rho_p[rho],
                rho_w=blk.rho_w,
                mu=blk.mu,
                g=blk.g,
            )

        # Eq. (3)
        if use_tromp:

            @self.Expression(doc="Ecart probable of the suspension curve, mm/s")
            def Ep_v(blk):
                return blk.I_cv * blk.V_50

            @self.Expression(
                density_set,
                size_set,
                doc="Probability that the particle stays suspended",
            )
            def P_s(blk, rho, k):
                # light-side fraction = 1 - heavy-side fraction (heavy side = settles)
                return 1 - tromp_curve(
                    value=blk.V_T[rho, k], cut_value=blk.V_50, Ep=blk.Ep_v
                )

        else:

            @self.Expression(
                density_set,
                size_set,
                doc="Probability that the particle stays suspended",
            )
            def P_s(blk, rho, k):
                # light-side fraction = 1 - heavy-side fraction (heavy side = settles)
                return 1 - lynch_curve(
                    value=blk.V_T[rho, k], cut_value=blk.V_50, imperfection=blk.I_cv
                )

        # Eq. (4)
        @self.Expression(
            self.splitter_set, doc="Fraction of water reporting outside each splitter"
        )
        def R_f(blk, s):
            return 0.972 - 1.026 * blk.p_r[s] ** 7.173

        # Eq. (5)
        @self.Expression(
            self.splitter_set,
            density_set,
            size_set,
            doc="Recovery outside each splitter through the suspension path",
        )
        def P_1(blk, s, rho, k):
            return blk.P_s[rho, k] * blk.R_f[s]

        # ---------------------------------------------------------------------------------
        # Bed path: Eqs. (6)-(9)
        # The fits use d_p in micrometers, so d_p / um turns it into a plain number.
        # ---------------------------------------------------------------------------------
        # Eq. (6)
        @self.Expression(
            self.splitter_set, size_set, doc="Imperfection of the bed partition curve"
        )
        def I_c(blk, s, k):
            return bed_imperfection(blk.d_p[k] / pyunits.um, blk.p_r[s])

        # Eq. (7)
        @self.Expression(size_set, doc="Limiting cut-point density (relative density)")
        def rho_50i(blk, k):
            return limiting_cut_point(blk.d_p[k] / pyunits.um)

        # Eq. (8)
        @self.Expression(
            self.splitter_set, size_set, doc="Cut-point density at each splitter"
        )
        def rho_50(blk, s, k):
            return cut_point(blk.d_p[k] / pyunits.um, blk.p_r[s], self.config.cut_point)

        # Eq. (9)
        if use_tromp:

            @self.Expression(
                self.splitter_set,
                size_set,
                doc="Ecart probable of the bed curve (relative density)",
            )
            def Ep_c(blk, s, k):
                return blk.I_c[s, k] * blk.rho_50[s, k]

            @self.Expression(
                self.splitter_set,
                density_set,
                size_set,
                doc="Probability that a particle in the bed reports outside",
            )
            def P_2(blk, s, rho, k):
                # light-side fraction = 1 - heavy-side fraction (heavy side = inside)
                return 1 - tromp_curve(
                    value=blk.rho_s[rho], cut_value=blk.rho_50[s, k], Ep=blk.Ep_c[s, k]
                )

        else:

            @self.Expression(
                self.splitter_set,
                density_set,
                size_set,
                doc="Probability that a particle in the bed reports outside",
            )
            def P_2(blk, s, rho, k):
                # light-side fraction = 1 - heavy-side fraction (heavy side = inside)
                return 1 - lynch_curve(
                    value=blk.rho_s[rho],
                    cut_value=blk.rho_50[s, k],
                    imperfection=blk.I_c[s, k],
                )

        # ---------------------------------------------------------------------------------
        # Recovery outside each splitter: Eq. (10)
        # ---------------------------------------------------------------------------------
        @self.Expression(
            self.splitter_set,
            density_set,
            size_set,
            doc="Recovery outside each splitter",
        )
        def recovery(blk, s, rho, k):
            return blk.P_1[s, rho, k] + (1 - blk.P_s[rho, k]) * blk.P_2[s, rho, k]

        # ---------------------------------------------------------------------------------
        # Stream equations: Eqs. (11)-(17)
        # Split fractions are written for the outer product and middlings only. The inner
        # product needs no split fraction: the mass balance, Eq. (13), sets it to
        # feed - outer - middlings.
        # ---------------------------------------------------------------------------------
        @self.Expression(
            list(split_products),
            density_set,
            size_set,
            doc="Fraction of each feed solids cell sent to each product",
        )
        def solids_split(blk, product, rho, k):
            if product == "outer":  # Eq. (11)
                return blk.recovery["outer", rho, k]
            # Eq. (12): never negative (see the docstring note on Eq. 12)
            return smooth_max(
                blk.recovery["inner", rho, k] - blk.recovery["outer", rho, k], 0.0, 1e-6
            )

        @self.Expression(
            list(split_products), doc="Fraction of the feed water sent to each product"
        )
        def water_split(blk, product):
            if product == "outer":  # Eq. (14)
                return blk.R_f["outer"]
            return blk.R_f["inner"] - blk.R_f["outer"]  # Eq. (15)

        # Eqs. (11)-(12)
        @self.Constraint(
            time,
            list(split_products),
            density_set,
            size_set,
            doc="Solids to the outer product and middlings",
        )
        def solids_split_eqn(blk, t, product, rho, k):
            return (
                split_products[product][t].flow_mass_sized_comp_size[rho, k]
                == blk.solids_split[product, rho, k]
                * blk.properties_in[t].flow_mass_sized_comp_size[rho, k]
            )

        # Eq. (13)
        @self.Constraint(time, density_set, size_set, doc="Solids mass balance")
        def solids_balance_eqn(blk, t, rho, k):
            return blk.properties_in[t].flow_mass_sized_comp_size[rho, k] == sum(
                p[t].flow_mass_sized_comp_size[rho, k] for p in all_products
            )

        # Eqs. (14)-(15): every liquid component follows the water
        @self.Constraint(
            time,
            list(split_products),
            pp.liquid_list,
            doc="Liquid to the outer product and middlings",
        )
        def liquid_split_eqn(blk, t, product, j):
            return (
                split_products[product][t].flow_mass_liquid_comp[j]
                == blk.water_split[product]
                * blk.properties_in[t].flow_mass_liquid_comp[j]
            )

        # Eq. (16)
        @self.Constraint(time, pp.liquid_list, doc="Liquid mass balance")
        def liquid_balance_eqn(blk, t, j):
            return blk.properties_in[t].flow_mass_liquid_comp[j] == sum(
                p[t].flow_mass_liquid_comp[j] for p in all_products
            )

        # Eq. (17), only if the property package has temperature and pressure
        product_index = range(len(all_products))
        feed0 = self.properties_in[time.first()]
        if hasattr(feed0, "temperature"):

            @self.Constraint(time, product_index, doc="Product temperature equals feed")
            def temperature_eqn(blk, t, i):
                return (
                    all_products[i][t].temperature == blk.properties_in[t].temperature
                )

        if hasattr(feed0, "pressure"):

            @self.Constraint(time, product_index, doc="Product pressure equals feed")
            def pressure_eqn(blk, t, i):
                return all_products[i][t].pressure == blk.properties_in[t].pressure

        # ---------------------------------------------------------------------------------
        # Reporting: yield and water recovery, Eqs. (18)-(19). Coal quality (ash, analyses,
        # gcv) is reported by each state block when the package is CoalPSDParameterBlock.
        # ---------------------------------------------------------------------------------
        streams = {"feed": self.properties_in, "outer": self.properties_outer}
        if two_splitters:
            streams["middlings"] = self.properties_middlings
        streams["inner"] = self.properties_inner
        self.stream_set = pyo.Set(
            initialize=list(streams), ordered=True, doc="Feed and product streams"
        )

        def solids(sb, t):
            return sum(
                sb[t].flow_mass_sized_comp_size[rho, k]
                for rho in density_set
                for k in size_set
            )

        # Eq. (18)
        @self.Expression(
            time, self.stream_set, doc="Solids yield: stream solids / feed solids"
        )
        def solids_yield(blk, t, p):
            return solids(streams[p], t) / solids(blk.properties_in, t)

        # Eq. (19)
        @self.Expression(
            time,
            self.stream_set,
            doc="Recovery of water to each stream: stream water / feed water",
        )
        def water_recovery(blk, t, p):
            return (
                streams[p][t].flow_mass_liquid_comp["H2O"]
                / blk.properties_in[t].flow_mass_liquid_comp["H2O"]
            )

    def stream(self, p):
        """State block (indexed by time) of stream p: "feed", "outer", "middlings" or
        "inner"; e.g. ``sp.stream("outer")[t].gcv``."""
        names = {
            "feed": "properties_in",
            "outer": "properties_outer",
            "middlings": "properties_middlings",
            "inner": "properties_inner",
        }
        if p not in self.stream_set:
            raise KeyError(
                f"{self.name} has no stream {p!r}; streams: {list(self.stream_set)}"
            )
        return getattr(self, names[p])

    def set_splitter_position(self, s, distance_mm):
        """Fix p_r[s] from a splitter distance from the inner column (mm)."""
        self.p_r[s].fix(
            distance_mm / value(pyunits.convert(self.trough_width, to_units=pyunits.mm))
        )


def _check_property_package(pp):
    """Raise ConfigurationError if the parameter block lacks what the spiral needs."""
    missing = [name for name in _REQUIRED_PARAMETERS if not hasattr(pp, name)]
    if missing:
        raise ConfigurationError(
            f"SpiralConcentrator: property package {pp.name} is missing {missing}. "
            "See 'Property package requirements' in the spiral_concentrator docstring."
        )
    if list(getattr(pp, "unsized_solid_list", ())):
        raise ConfigurationError(
            "SpiralConcentrator does not support unsized solids; declare every "
            "particle class with a size distribution."
        )
    if list(getattr(pp, "vapor_list", ())):
        raise ConfigurationError("SpiralConcentrator does not support a vapor phase.")
    if "H2O" not in pp.liquid_list:
        raise ConfigurationError("SpiralConcentrator needs 'H2O' in the liquid list.")


def _check_coal_package(pp):
    """Raise ConfigurationError if coal_wash=True and the package carries no coal quality."""
    missing = [name for name in _COAL_PARAMETERS if not hasattr(pp, name)]
    if missing:
        raise ConfigurationError(
            f"SpiralConcentrator: coal_wash=True needs a property package with coal quality, "
            f"such as CoalPSDParameterBlock "
            f"(prommis.physical_beneficiation.util.coal_psd_properties); {pp.name} is missing "
            f"{missing}. For solids other than coal, set coal_wash=False."
        )


def _check_coal_state_block(sb):
    """Raise ConfigurationError if coal_wash=True and the state block reports no coal
    quality."""
    missing = [name for name in _COAL_STATE_PROPERTIES if not hasattr(sb, name)]
    if missing:
        raise ConfigurationError(
            f"SpiralConcentrator: coal_wash=True needs state blocks that report coal quality; "
            f"the state block is missing {missing}. See 'Coal quality' in the "
            "spiral_concentrator docstring."
        )


def _check_state_block(sb):
    """Raise ConfigurationError if the state block lacks the flow variables needed."""
    missing = [name for name in _REQUIRED_STATE_VARS if not hasattr(sb, name)]
    if missing:
        raise ConfigurationError(
            f"SpiralConcentrator: state block is missing {missing}. "
            "See 'Property package requirements' in the spiral_concentrator docstring."
        )


def _check_heavier_than_water(pp, density_set):
    """Raise ConfigurationError if a particle class is not heavier than water.

    The Concha & Almendra correlation takes cube roots of (rho_p - rho_w), so it needs
    rho_p > rho_w. Coal and minerals always meet this.
    """
    rho_w = value(
        pyunits.convert(
            pp.dens_mass_liquid_comp["H2O"], to_units=pyunits.kg / pyunits.m**3
        )
    )
    light = [
        rho
        for rho in density_set
        if value(
            pyunits.convert(
                pp.dens_mass_solid_comp[rho], to_units=pyunits.kg / pyunits.m**3
            )
        )
        <= rho_w
    ]
    if light:
        raise ConfigurationError(
            f"SpiralConcentrator: particle classes {light} are not heavier than water; "
            "settling_velocity='concha_almendra' needs particle density > water density."
        )


def concha_almendra_settling_velocity(
    d_p, rho_p, rho_w, mu, g, out_units=pyunits.mm / pyunits.s
):
    """Terminal settling velocity of a single sphere, Concha & Almendra (1979), Eq. (2).

        d_star**3 = (4/3) * (rho_p - rho_w) * g * rho_w * d_p**3 / mu**2
        v_star    = 20.52 / d_star * (sqrt(1 + 0.0921 * d_star**1.5) - 1)**2
        V_T       = v_star * ((4/3) * (rho_p - rho_w) * g * mu / rho_w**2)**(1/3)

    d_star and v_star are the dimensionless size and velocity. For small particles
    (d_star below about 1) the correlation is within about 4% of Stokes' law; for larger ones
    it bends below Stokes as inertial drag grows, so it holds from the Stokes range into the
    intermediate range. This is the method of
    King's MODSIM (SETVEL in GENLMODS.FOR), which implements the King et al. (1992) spiral
    model. Needs rho_p > rho_w. The result is returned in mm/s to match V_50.

    Args:
        d_p: particle size (any length units)
        rho_p: particle density (mass / volume)
        rho_w: water density (mass / volume)
        mu: water viscosity
        g: gravitational acceleration
        out_units: units of the result (default mm/s)

    References: Concha & Almendra (1979); King, MODSIM. See the module docstring.
    """
    d = pyunits.convert(d_p, to_units=pyunits.m)
    w = 4.0 / 3.0 * (rho_p - rho_w) * g  # buoyant weight per volume
    d_star3 = w * rho_w * d**3 / mu**2  # dimensionless
    d_star = d_star3 ** (1.0 / 3.0)
    v_star = 20.52 / d_star * (pyo.sqrt(1.0 + 0.0921 * pyo.sqrt(d_star3)) - 1.0) ** 2
    v = v_star * (w * mu / rho_w**2) ** (1.0 / 3.0)  # m/s
    return pyunits.convert(v, to_units=out_units)


def stokes_settling_velocity(
    d_p, rho_p, rho_w, mu, g, out_units=pyunits.mm / pyunits.s
):
    """Terminal settling velocity of a small sphere in still water, Eq. (2) (Stokes' law).

    V_T = g * d**2 * (rho_p - rho_w) / (18 * mu)

    d_p is converted to m before squaring, and the result is returned in mm/s to match V_50.
    Valid for particle Reynolds number below about 1.

    Args:
        d_p: particle size (any length units)
        rho_p: particle density (mass / volume)
        rho_w: water density (mass / volume)
        mu: water viscosity
        g: gravitational acceleration
        out_units: units of the result (default mm/s)

    References: Stokes (1851); Wills & Finch (2016), Ch. 9. See the module docstring.
    """
    d = pyunits.convert(d_p, to_units=pyunits.m)
    v = g * d**2 * (rho_p - rho_w) / (18 * mu)
    return pyunits.convert(v, to_units=out_units)


def bed_imperfection(d_um, p_r):
    """Imperfection of the bed partition curve, Eq. (6) (King et al., 1992, Eq. 11).

    Args:
        d_um: particle size in um, as a plain number or dimensionless expression
        p_r: relative splitter position
    """
    return 0.01 + 2.29 * d_um ** (-0.66) + 0.5 * p_r**11.0


def limiting_cut_point(d_um):
    """Limiting cut-point density rho_50i, Eq. (7) (King et al., 1992, Eq. 12).

    Args:
        d_um: particle size in um, as a plain number or dimensionless expression
    """
    log_d = pyo.log10(d_um)
    return pyo.Expr_if(
        IF=d_um <= 880, THEN=1.197 * log_d**2 - 5.219 * log_d + 7.248, ELSE=2.260
    )


def cut_point(d_um, p_r, form="modsim"):
    """Cut-point density rho_50 at relative splitter position p_r, Eq. (8).

    Args:
        d_um: particle size in um; a parameter (its value picks the MODSIM size branch
            when the model is built)
        p_r: relative splitter position
        form: "modsim" (King's MODSIM, CUTPT) or "paper" (King et al., 1992, Eq. 13)
    """
    if form == "paper":
        return limiting_cut_point(d_um) * (1 - 0.604 * p_r**5.4)
    if value(d_um) <= 880:
        return limiting_cut_point(d_um) * (1 - (0.45 + 0.0005 * d_um) * p_r**5.4)
    cut = 2.260 * (1 - (0.5 + 0.000455 * d_um) * p_r ** (5.4 + 0.0083 * (d_um - 880)))
    return smooth_max(cut, 1.2, 1e-6)
