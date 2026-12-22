#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""
Coal PSD property package
=========================

``CoalPSDParameterBlock`` is the PrOMMiS ``SolidPSDParameterBlock`` (slurry with sized solids)
plus coal quality: the proximate analysis, ultimate analysis and gross calorific value of every
particle class. Each state block (every feed, product, inlet and outlet on the flowsheet)
reports the coal quality of its own solids, calculated from its own flows. Ports carry the
flows, so every unit downstream sees the quality of the stream that reaches it, with no extra
input.

Particle classes
----------------

As in SolidPSDParameterBlock, the solids are sized solid components s, each with a size
distribution over the size intervals k. For coal, each component is usually a density
(washability) class, so a particle class (s, k) is one density class in one size interval.
Coal quality is given per component, or per component and size interval.

Configuration (in addition to SolidPSDParameterBlock's options)
--------------------------------------------------------------

The coal quality comes in two configs, matching the two standard lab reports. Give either or
both. Each is a dict of dicts, in either form (the two configs may use different forms):

    {component: {key: value, ...}}             same for every size k
    {(component, k): {key: value, ...}}        one entry per size k

Values are mass fractions 0-1 on a DRY basis (gcv: MJ/kg, dry basis). Within a config every
entry must have the same keys.

proximate_analysis
                **default** None. Proximate analysis (ASTM D3172) of each sized solid
                component. Give at least two of ash, volatile_matter and fixed_carbon; the
                third is found by difference (ash + volatile_matter + fixed_carbon = 1). If
                all three are given, their sum is checked (tolerance 0.005).

                ===============  ===========================================
                Key              Meaning
                ===============  ===========================================
                ash              Ash
                volatile_matter  Volatile matter
                fixed_carbon     Fixed carbon
                gcv              Optional: measured gross calorific value,
                                 MJ/kg (usually reported with the proximate
                                 analysis)
                ===============  ===========================================

ultimate_analysis
                **default** None. Ultimate analysis (ASTM D3176) of each sized solid
                component. Give at least five of C, H, N, S, O and ash; the sixth is found
                by difference (C + H + N + S + O + ash = 1). If all six are given, their sum
                is checked (tolerance 0.005). Ash may be left out here when
                proximate_analysis is given: its ash then counts as one of the five. Ash
                given in both configs must agree (tolerance 0.005).

Refuse form. Refuse, tailings and pond slurry analyses often report only ash, total sulphur
and heating value. For these, proximate_analysis may give ash only (plus gcv, if measured)
together with ultimate_analysis giving S only; nothing is found by difference, and the
methods are "measured" (if gcv is given) and "parr". Any other combination must meet the
two-of-three and five-of-six rules above.

At least one of the two configs is required. Every value, given or found by difference, must
be in 0-1.

gcv_method      How the gross calorific value of each class is obtained. **default** "auto".
                The surrogate models are imported from
                prommis.physical_beneficiation.util.coal_heating_value, which documents their
                fitting data, accuracy and limits; the equations are Eq. (7) below. A method
                can be used when the analyses given contain its inputs:

                =====================  ===================================  ==================
                gcv_method             Needs                                Use it for
                =====================  ===================================  ==================
                "measured"             gcv in proximate_analysis            measured data
                                                                            (always best)
                "igt"                  ultimate_analysis                    coal <= 30% ash
                "mesroghli"            ultimate_analysis                    as-received coal
                                       (+ correlation_moisture)             <= 33% ash
                "mesroghli_proximate"  proximate_analysis                   proximate data
                                       (+ correlation_moisture)             only
                "parr"                 ultimate_analysis, or the refuse     high-ash refuse,
                                       form (ash and S only)                tailings, slurry
                                       + heating_value_mmf
                =====================  ===================================  ==================

                "auto" takes the first that can be used of "measured", "igt",
                "mesroghli_proximate" and "parr", and logs its choice and the other methods
                that could be used. A method that cannot be used raises an error listing the
                methods that can, and what each needs. With a surrogate, gcv must not also be
                given in proximate_analysis. A warning is logged when "igt", "mesroghli" or
                "mesroghli_proximate" is used for a class with more than 33% ash, beyond the
                data those surrogates were fitted to.
correlation_moisture
                Used only by "mesroghli" and "mesroghli_proximate"; ignored (with a warning
                if set) by the other methods. **default** 0 (dry basis). Mesroghli et al.
                fitted their equations to as-received analyses, with moisture as one of the
                inputs. This is the moisture at which the equation is evaluated: the coal's
                own as-received (inherent) moisture, as on its lab report, NOT the water in
                the slurry. The result is converted back to a dry basis, so it only shifts
                the dry gcv slightly. It does not set or change the moisture of any stream;
                stream moisture comes from the water flow, Eq. (6).
heating_value_mmf
                Gross calorific value of the coal's mineral-matter-free substance, MJ/kg.
                Required by "parr"; no default, as it depends on the coal (fit it to
                measured analyses of the material, or estimate it from the coal's rank;
                see coal_heating_value).

Why a dry basis
---------------

The package already tracks water as the liquid component "H2O", and the solids flows
``flow_mass_sized_comp_size`` are taken as dry solids. Giving the analyses on a dry basis
keeps every kilogram of water in one place, so a dewatering unit (e.g. a vacuum belt filter)
changes the moisture without changing the coal quality. Air-dried (ad) data convert as
X_dry = X_ad / (1 - M_ad), with M_ad the air-dried (inherent) moisture; ``to_dry_basis`` does
this. The stream moisture is reported separately, Eq. (6).

Parameters (on the parameter block)
-----------------------------------

proximate_set                           "ash", "volatile_matter", "fixed_carbon" if
                                        proximate_analysis was given in full; else "ash"
                                        only (refuse form, or ash from ultimate_analysis)
element_set                             "C", "H", "N", "S", "O" if ultimate_analysis was
                                        given in full; "S" only in the refuse form; else empty
proximate_mass_frac_comp_size[s, k, i]  proximate analysis i of class (s, k), dry basis
ultimate_mass_frac_comp_size[s, k, e]   ultimate analysis e of class (s, k), dry basis
gcv_comp_size[s, k]                     gross calorific value of class (s, k), MJ/kg dry: a
                                        mutable Param for "measured", otherwise an
                                        Expression of the analysis Params (Eq. 7), so it
                                        follows any change made to them
gcv_method                              the method used, after "auto" is resolved
gcv_source                              the reference of that method
gcv_methods_applicable                   the methods the analyses given allow
correlation_moisture, heating_value_mmf mutable Params, built only for the methods that use
                                        them

State-block properties
----------------------

The sums run over all sized solid components s and size intervals k; F[s, k] is
flow_mass_sized_comp_size[s, k] and F_tot = flow_mass_sized = sum F(s, k] (total dry sized solids).

======================================  ======  ===============================================
Property                                Units   Equation
======================================  ======  ===============================================
flow_mass_proximate[i]                  kg/s    (1) sum F[s,k] * proximate[s,k,i]
proximate_mass_frac[i]                  -       (2) flow_mass_proximate[i] / F_tot
flow_mass_element[e]                    kg/s    (3) sum F[s,k] * ultimate[s,k,e]
ultimate_mass_frac[e]                   -       (4) flow_mass_element[e] / F_tot
gcv                                     MJ/kg   (5) sum F[s,k] * gcv[s,k] / F_tot
energy_flow                             MW      (5) sum F[s,k] * gcv[s,k]
moisture_mass_frac                      -       (6) H2O / (H2O + all dry solids): total moisture,
                                                    i.e. moisture (slurry water included) / total
                                                    weight of the stream
======================================  ======  ===============================================

Eq. (7), gcv of each class from a surrogate (inputs: the dry analysis of that class, passed
as wt.%, i.e. 100 x the mass fractions stored in the package):

    gcv[s,k] = max(HV(analysis[s,k]), 0)        MJ/kg, dry basis

with HV in MJ/kg from igt_heating_value, mesroghli_heating_value,
mesroghli_proximate_heating_value or parr_heating_value. Oxygen is
taken by difference inside these functions, as in the papers. Values below zero (nearly pure
mineral matter) are substituted with smooth_max.

Assumptions
-----------

* Each particle class keeps its analysis wherever it goes. This holds for units that only
  split streams (spirals, screens, cyclones, filters). A unit that breaks particles moves mass
  between size intervals; the moved mass then takes the analysis of its new interval. That is
  exact when the analysis depends on the component only ({component: {...}}), and an
  approximation otherwise.
* Coal quality covers the sized solids. Unsized solids, if any, have no analysis; they are
  excluded from Eqs. (1)-(5) but included as solids in Eq. (6).
* Mixing in a unit is a flow-weighted average, which these mass-based properties follow
  exactly. Calorific value and moisture are not changed by reactions or drying in this
  package; a unit that dries or burns coal must change the flows itself.

References
----------

ASTM D3172-13(2021), Standard Practice for Proximate Analysis of Coal and Coke; ASTM
    D3176-15, Standard Practice for Ultimate Analysis of Coal and Coke; ASTM D3180-15,
    Standard Practice for Calculating Coal and Coke Analyses from As-Determined to Different
    Bases. ASTM International.
Surrogate gcv models: see prommis.physical_beneficiation.util.coal_heating_value (Mason &
    Gandhi, 1983; Mesroghli et al., 2009; ASTM D388-05).
"""

__author__ = "Lingyan Deng"

from pyomo.common.config import ConfigValue, In
from pyomo.environ import ConcreteModel, Expression, Param, Set, units, value
from pyomo.util.check_units import assert_units_consistent

import idaes.logger as idaeslog
from idaes.core import FlowsheetBlock, declare_process_block_class
from idaes.core.util.exceptions import ConfigurationError
from idaes.core.util.math import smooth_max

from prommis.comminution.core.unit_utils import MASS_FLOW_EPS
from prommis.comminution.properties.solid_psd_properties import (
    SolidPSDParameterData,
    SolidPSDStateBlockData,
    _SolidPSDStateBlock,
)
from prommis.physical_beneficiation.util.coal_heating_value import (
    HEATING_VALUE_METHODS,
    igt_heating_value,
    mesroghli_heating_value,
    mesroghli_proximate_heating_value,
    parr_heating_value,
)

_log = idaeslog.getLogger(__name__)

PROXIMATE = ("ash", "volatile_matter", "fixed_carbon")
ELEMENTS = ("C", "H", "N", "S", "O")
SUM_TOLERANCE = 0.005
MJ_PER_KG = units.MJ / units.kg

GCV_METHODS = ("auto",) + HEATING_VALUE_METHODS
GCV_SOURCES = {
    "measured": "input",
    "igt": "Mason & Gandhi (1983), IGT formula",
    "mesroghli": "Mesroghli et al. (2009), Eq. 6",
    "mesroghli_proximate": "Mesroghli et al. (2009), Eq. 4",
    "parr": "Parr formula, ASTM D388-05",
}
# what each gcv method needs, for messages
GCV_NEEDS = {
    "measured": "gcv in proximate_analysis",
    "igt": "ultimate_analysis",
    "mesroghli": "ultimate_analysis (+ correlation_moisture, default 0 = dry)",
    "mesroghli_proximate": "proximate_analysis (+ correlation_moisture, default 0 = dry)",
    "parr": "ash and S (ultimate_analysis, or the refuse form: proximate_analysis "
    "{'ash'} with ultimate_analysis {'S'}) + heating_value_mmf",
}
AUTO_ORDER = ("measured", "igt", "mesroghli_proximate", "parr")
MESROGHLI_METHODS = ("mesroghli", "mesroghli_proximate")
# surrogates fitted only to coals with up to ~33% ash
LOW_ASH_METHODS = ("igt", "mesroghli", "mesroghli_proximate")
LOW_ASH_LIMIT = 0.33


@declare_process_block_class("CoalPSDParameterBlock")
class CoalPSDParameterData(SolidPSDParameterData):
    """SolidPSDParameterBlock plus proximate, ultimate and calorific value of each class."""

    CONFIG = SolidPSDParameterData.CONFIG()
    CONFIG.declare(
        "proximate_analysis",
        ConfigValue(
            default=None,
            domain=dict,
            description="Dry-basis proximate analysis of each sized solid component: "
            "{component: {key: value}} or {(component, k): {key: value}}; at least two of "
            "ash, volatile_matter, fixed_carbon (mass fractions; the third by difference) "
            "and optionally a measured gcv (MJ/kg).",
        ),
    )
    CONFIG.declare(
        "ultimate_analysis",
        ConfigValue(
            default=None,
            domain=dict,
            description="Dry-basis ultimate analysis of each sized solid component: "
            "{component: {key: value}} or {(component, k): {key: value}}; at least five "
            "of C, H, N, S, O and ash (mass fractions; the sixth by difference, and ash may "
            "come from proximate_analysis).",
        ),
    )
    CONFIG.declare(
        "gcv_method",
        ConfigValue(
            default="auto",
            domain=In(GCV_METHODS),
            description="Gross calorific value of each class: 'auto', 'measured', or a "
            "surrogate of prommis.physical_beneficiation.util.coal_heating_value ('igt', "
            "'mesroghli', 'mesroghli_proximate', 'parr').",
        ),
    )
    CONFIG.declare(
        "correlation_moisture",
        ConfigValue(
            default=0.0,
            domain=float,
            description="Used only by the Mesroghli surrogates: the coal's as-received "
            "(inherent) moisture, mass fraction, at which their as-received equations are "
            "evaluated (0 = dry basis).",
        ),
    )
    CONFIG.declare(
        "heating_value_mmf",
        ConfigValue(
            default=None,
            domain=float,
            description="Mineral-matter-free gross calorific value of the coal, MJ/kg; "
            "required by gcv_method='parr'.",
        ),
    )

    def build(self):
        """Build the SolidPSD parameters, then the coal-quality parameters."""
        super().build()
        sized = self.sized_solid_list  # the components s
        sizes = list(self.size_interval_set)  # the size intervals k
        data, prox_keys, elements = _complete_analysis(
            self.config.proximate_analysis, self.config.ultimate_analysis, sized, sizes
        )
        given = set(
            data[sized[0], sizes[0]]
        )  # property names (e.g. ash, C, gcv); same for all class
        applicable = _applicable_gcv_methods(given)
        self.gcv_methods_applicable = applicable
        method = _resolve_gcv_method(
            self.config.gcv_method, given, applicable, self.name
        )
        self.gcv_method = method
        self.gcv_source = GCV_SOURCES.get(method)

        self.proximate_set = Set(
            initialize=prox_keys, ordered=True, doc="Proximate analyses given"
        )
        self.element_set = Set(
            initialize=elements,
            ordered=True,
            doc="Elements of the ultimate analysis given",
        )

        self.proximate_mass_frac_comp_size = Param(
            sized,
            self.size_interval_set,
            self.proximate_set,
            initialize={
                (s, k, i): data[s, k][i]
                for s in sized
                for k in sizes
                for i in prox_keys
            },
            mutable=True,
            units=units.dimensionless,
            doc="Proximate analysis of each particle class, dry basis (mass fraction).",
        )
        self.ultimate_mass_frac_comp_size = Param(
            sized,
            self.size_interval_set,
            self.element_set,
            initialize={
                (s, k, e): data[s, k][e] for s in sized for k in sizes for e in elements
            },
            mutable=True,
            units=units.dimensionless,
            doc="Ultimate analysis of each particle class, dry basis (mass fraction).",
        )
        if method == "measured":
            self.gcv_comp_size = Param(
                sized,
                self.size_interval_set,
                initialize={(s, k): data[s, k]["gcv"] for s in sized for k in sizes},
                mutable=True,
                units=MJ_PER_KG,
                doc="Gross calorific value of each particle class, dry basis (MJ/kg).",
            )
        else:
            self._build_gcv_surrogate(method, data)
        self._state_block_class = CoalPSDStateBlock

    def _build_gcv_surrogate(self, method, data):
        """gcv_comp_size as an Expression of the analysis Params, Eq. (7)."""
        cfg = self.config
        if method in MESROGHLI_METHODS:
            if not 0.0 <= cfg.correlation_moisture < 1.0:
                raise ConfigurationError(
                    "correlation_moisture must be a mass fraction 0-1"
                )
            self.correlation_moisture = Param(
                initialize=cfg.correlation_moisture,
                mutable=True,
                units=units.dimensionless,
                doc="Moisture at which Mesroghli's as-received equation is evaluated.",
            )
        elif cfg.correlation_moisture != 0.0:  # any other method, AND the user set it
            _log.warning(
                f"{self.name}: correlation_moisture is used only by "
                f"{list(MESROGHLI_METHODS)}; it is ignored with gcv_method={method!r} and "
                "does not change the moisture of any stream."
            )
        if method == "parr":
            if cfg.heating_value_mmf is None or cfg.heating_value_mmf <= 0:
                raise ConfigurationError(
                    f"gcv_method='parr' needs a positive heating_value_mmf (got "
                    f"{cfg.heating_value_mmf}), the coal's mineral-matter-free gross calorific "
                    "value in MJ/kg, fitted to measured analyses of the material or estimated "
                    "from the coal's rank."
                )
            self.heating_value_mmf = Param(
                initialize=cfg.heating_value_mmf,
                mutable=True,
                units=MJ_PER_KG,
                doc="Mineral-matter-free gross calorific value of the coal (MJ/kg).",
            )

        if method in LOW_ASH_METHODS:
            high = sorted({s for (s, k), d in data.items() if d["ash"] > LOW_ASH_LIMIT})
            if high:
                _log.warning(
                    f"{self.name}: gcv_method={method!r} was fitted to coals with <= "
                    f"{LOW_ASH_LIMIT:.0%} ash, but {high} have more; consider 'parr' for "
                    "high-ash material."
                )

        prox = self.proximate_mass_frac_comp_size
        ult = self.ultimate_mass_frac_comp_size

        def mj_per_kg(s, k):
            """Surrogate value of class (s, k) in MJ/kg, dimensionless. The analyses are
            mass fractions here; the surrogate functions take wt.%, hence the 100."""
            ash = 100 * prox[s, k, "ash"]
            if method in MESROGHLI_METHODS:
                moisture = 100 * self.correlation_moisture
            if method == "mesroghli_proximate":
                return mesroghli_proximate_heating_value(
                    100 * prox[s, k, "volatile_matter"], ash, moisture
                )
            if method == "parr":
                return parr_heating_value(
                    ash, 100 * ult[s, k, "S"], self.heating_value_mmf / MJ_PER_KG
                )
            chns = tuple(100 * ult[s, k, e] for e in ("C", "H", "N", "S")) + (ash,)
            if method == "igt":
                return igt_heating_value(*chns)
            return mesroghli_heating_value(*chns, moisture)

        def gcv_rule(b, s, k):
            """Heating value of class (s, k), MJ/kg dry; negative values set to 0."""
            hv = mj_per_kg(s, k)  # surrogate value, MJ/kg (no units)
            return smooth_max(hv, 0.0, 1e-6) * MJ_PER_KG

        self.gcv_comp_size = Expression(
            self.sized_solid_list,  # each component s
            self.size_interval_set,  # each size interval k
            rule=gcv_rule,
            doc=f"Gross calorific value of each particle class, dry basis (MJ/kg), from "
            f"{GCV_SOURCES[method]}.",
        )

    @classmethod
    def define_metadata(cls, obj):
        """Register the SolidPSD properties and the coal-quality properties."""
        super().define_metadata(obj)  # everything SolidPSD declares
        obj.define_custom_properties(  # add coal specific properties, ultimate, proximate, etc.
            {
                "flow_mass_proximate": {"method": None, "units": units.kg / units.s},
                "proximate_mass_frac": {"method": None, "units": units.dimensionless},
                "flow_mass_element": {"method": None, "units": units.kg / units.s},
                "ultimate_mass_frac": {"method": None, "units": units.dimensionless},
                "gcv": {"method": None, "units": MJ_PER_KG},
                "energy_flow": {"method": None, "units": units.MW},
                "moisture_mass_frac": {"method": None, "units": units.dimensionless},
            }
        )


class _CoalPSDStateBlock(_SolidPSDStateBlock):
    """Indexed state block for the coal PSD package (same methods as SolidPSD)."""


@declare_process_block_class("CoalPSDStateBlock", block_class=_CoalPSDStateBlock)
class CoalPSDStateBlockData(SolidPSDStateBlockData):
    """SolidPSD state block that also reports the coal quality of its solids."""

    def build(self):
        super().build()
        p = self.params
        cells = [(s, k) for s in p.sized_solid_list for k in p.size_interval_set]

        # Eq. (1)
        @self.Expression(
            p.proximate_set, doc="Mass flow of each proximate fraction (kg/s)."
        )
        def flow_mass_proximate(b, i):
            return sum(
                b.flow_mass_sized_comp_size[s, k]
                * p.proximate_mass_frac_comp_size[s, k, i]
                for s, k in cells
            )

        # Eq. (2)
        @self.Expression(p.proximate_set, doc="Proximate analysis, dry basis.")
        def proximate_mass_frac(b, i):
            return b.flow_mass_proximate[i] / (b.flow_mass_sized + MASS_FLOW_EPS)

        if len(p.element_set):
            # Eq. (3)
            @self.Expression(p.element_set, doc="Mass flow of each element (kg/s).")
            def flow_mass_element(b, e):
                return sum(
                    b.flow_mass_sized_comp_size[s, k]
                    * p.ultimate_mass_frac_comp_size[s, k, e]
                    for s, k in cells
                )

            # Eq. (4)
            @self.Expression(p.element_set, doc="Ultimate analysis, dry basis.")
            def ultimate_mass_frac(b, e):
                return b.flow_mass_element[e] / (b.flow_mass_sized + MASS_FLOW_EPS)

        if hasattr(p, "gcv_comp_size"):
            # Eq. (5)
            @self.Expression(doc="Energy flow of the dry sized solids (MW).")
            def energy_flow(b):
                return units.convert(
                    sum(
                        b.flow_mass_sized_comp_size[s, k] * p.gcv_comp_size[s, k]
                        for s, k in cells
                    ),
                    to_units=units.MW,
                )

            @self.Expression(doc="Gross calorific value, dry basis (MJ/kg).")
            def gcv(b):
                return units.convert(
                    b.energy_flow / (b.flow_mass_sized + MASS_FLOW_EPS),
                    to_units=MJ_PER_KG,
                )

        # Eq. (6)
        if "H2O" in p.liquid_list:

            @self.Expression(
                doc="Total moisture: water / (water + solids), mass fraction."
            )
            def moisture_mass_frac(b):
                water = b.flow_mass_liquid_comp["H2O"]
                return water / (water + b.flow_mass_phase["Sol"] + MASS_FLOW_EPS)


def to_dry_basis(analysis, moisture):
    """Convert an air-dried (or as-received) analysis to a dry basis.

    ``analysis`` is a dict of mass fractions (and optionally gcv in MJ/kg) on the basis that
    contains ``moisture`` (mass fraction); moisture itself is dropped. Each value is divided
    by (1 - moisture), as in ASTM D3180.
    """
    factor = 1.0 / (1.0 - moisture)
    return {key: val * factor for key, val in analysis.items() if key != "moisture"}


def _applicable_gcv_methods(given):
    """The gcv methods whose inputs are in the completed analyses (keys ``given``)."""
    has_ultimate = "C" in given
    usable = {
        "measured": "gcv" in given,
        "igt": has_ultimate,
        "mesroghli": has_ultimate,
        "mesroghli_proximate": "volatile_matter" in given,
        "parr": "S" in given,
    }
    return [m for m in HEATING_VALUE_METHODS if usable[m]]


def _methods_message(applicable):
    """What each gcv method needs, and which ones the analyses given make applicable."""
    lines = ["gcv methods and what they need:"]
    for method in HEATING_VALUE_METHODS:
        name = repr(method).ljust(23)  # method name in quotes, padded to 23 characters
        line = f"  {name}needs {GCV_NEEDS[method]}"
        if method in applicable:
            line += "   (applicable: its inputs are given)"
        lines.append(line)
    return "\n".join(lines)


def _resolve_gcv_method(method, given, applicable, name):
    """Return the gcv method to use; check that its inputs are given.
    Args:
        method: gcv_method from the config, e.g. "auto" or "igt"
        given: set of property names in the completed analyses, e.g. {"ash", "C", "gcv"}
        applicable: methods whose inputs are in ``given``, from _applicable_gcv_methods
        name: name of the parameter block, used to label log messages (e.g. "fs.coal")
    """
    if method == "auto":
        method = next(m for m in AUTO_ORDER if m in applicable)
        others = [m for m in applicable if m != method]
        _log.info(
            f"{name}: gcv_method='auto' chose {method!r}"
            + (f"; also applicable: {others}" if others else "")
        )
        return method
    if method not in applicable:
        raise ConfigurationError(
            f"gcv_method={method!r} needs {GCV_NEEDS[method]}, which was not given. With the "
            f"analyses given, the applicable methods are {applicable}.\n"
            + _methods_message(applicable)
        )
    if method != "measured" and "gcv" in given:
        raise ConfigurationError(
            f"proximate_analysis gives gcv, but gcv_method={method!r} would replace it; use "
            "gcv_method='measured' (or 'auto'), or remove gcv."
        )
    return method


def _expand(raw, config, keys, components, sizes):
    """Expand one analysis config to {(component, k): {key: value}} and return it with the
    set of keys given (the same for every entry).

    Args:
        raw: the config as the user gave it (proximate_analysis or ultimate_analysis), in
            either form: {component: {key: value}} or {(component, k): {key: value}}
        config: name of that config, used in error messages, e.g. "proximate_analysis"
        keys: property names allowed in this config, e.g. ("ash", "volatile_matter",
            "fixed_carbon", "gcv")
        components: sized solid component names, e.g. ["light", "heavy"]
        sizes: size interval indices, e.g. [0, 1]
    """
    per_size = all(isinstance(key, tuple) for key in raw)
    data, keysets = {}, set()
    for s in components:
        for k in sizes:
            entry = raw.get((s, k)) if per_size else raw.get(s)
            if entry is None:
                raise ConfigurationError(f"{config} has no entry for {(s, k)!r}")
            entry = {key: float(v) for key, v in entry.items()}
            unknown = set(entry) - set(keys)
            if unknown:
                raise ConfigurationError(
                    f"{config} {(s, k)!r}: unknown keys {sorted(unknown)}; allowed keys are "
                    f"{list(keys)}"
                )
            data[s, k] = entry
            keysets.add(frozenset(entry))
    if len(keysets) > 1:
        raise ConfigurationError(f"{config}: every component must have the same keys")
    return data, set(next(iter(keysets)))


def _close(d, keys, where, label):
    """Fill the one missing key of ``keys`` by difference, or check that they sum to 1.
    Args:
        d: the analysis of one particle class, e.g. {"ash": 0.05, "volatile_matter": 0.36};
            the function finds the missing value and adds it to this dictionary
        keys: the keys that must add up to 1, e.g. ("ash", "volatile_matter",
            "fixed_carbon") or ("C", "H", "N", "S", "O", "ash")
        where: which config and class, used in the error message, e.g.
            "proximate_analysis ('light', 0)"
        label: name of the sum, used in the error message, e.g. "ash + VM + FC"
    """
    missing = [key for key in keys if key not in d]
    if missing:
        d[missing[0]] = 1.0 - sum(d[key] for key in keys if key in d)
    else:
        total = sum(d[key] for key in keys)
        if abs(total - 1.0) > SUM_TOLERANCE:
            raise ConfigurationError(f"{where}: {label} = {total:.4f}, not 1")


def _complete_analysis(proximate, ultimate, components, sizes):
    """Expand both analyses to every (component, k), fill the value found by difference in
    each, merge them and check them.

    Args:
        proximate: the proximate_analysis config as the user gave it, or None if not given
        ultimate: the ultimate_analysis config as the user gave it, or None if not given
        components: sized solid component names, e.g. ["light", "heavy"]
        sizes: size interval indices, e.g. [0, 1]

    Returns the completed data {(component, k): {key: value}}, the proximate keys and the
    elements.
    """
    if proximate is None and ultimate is None:
        raise ConfigurationError(
            "CoalPSDParameterBlock requires proximate_analysis, ultimate_analysis or both, "
            "e.g. proximate_analysis={component: {'ash': 0.10, 'volatile_matter': 0.30}} on a "
            "dry basis."
        )
    data = {(s, k): {} for s in components for k in sizes}
    prox_keys, elements = ["ash"], []
    prox = ult = None
    if proximate is not None:
        prox, prox_given = _expand(
            proximate, "proximate_analysis", PROXIMATE + ("gcv",), components, sizes
        )
    if ultimate is not None:
        ult, ult_given = _expand(
            ultimate, "ultimate_analysis", ELEMENTS + ("ash",), components, sizes
        )

    # Refuse data: ash and total sulphur only (often with a measured gcv), enough for "parr"
    if (
        prox is not None
        and ult is not None
        and prox_given & set(PROXIMATE) == {"ash"}
        and ult_given == {"S"}
    ):
        for cell in data:
            data[cell].update(prox[cell])
            data[cell].update(ult[cell])
        _check_fractions(data)
        return data, ["ash"], ["S"]

    if prox is not None:
        given = prox_given
        if len(given & set(PROXIMATE)) < 2:
            raise ConfigurationError(
                f"proximate_analysis needs at least two of {list(PROXIMATE)} (the third is "
                f"found by difference); got {sorted(given & set(PROXIMATE))}. For refuse "
                "data with ash only, give ultimate_analysis with S only (for 'parr')."
            )
        for cell, d in prox.items():
            _close(d, PROXIMATE, f"proximate_analysis {cell!r}", "ash + VM + FC")
            data[cell].update(d)
        prox_keys = list(PROXIMATE)

    if ult is not None:
        given = ult_given
        counted = given | ({"ash"} if proximate is not None else set())
        if len(counted) < 5:
            raise ConfigurationError(
                f"ultimate_analysis needs at least five of {list(ELEMENTS) + ['ash']} (the "
                "sixth is found by difference; ash may come from proximate_analysis); got "
                f"{sorted(given)}"
                + (" plus ash from proximate_analysis" if proximate is not None else "")
                + ". S alone is accepted only with proximate_analysis giving ash only "
                "(refuse data, for 'parr')."
            )
        for cell, d in ult.items():
            where = f"ultimate_analysis {cell!r}"
            if "ash" in data[cell]:
                if "ash" in d and abs(d["ash"] - data[cell]["ash"]) > SUM_TOLERANCE:
                    raise ConfigurationError(
                        f"{where}: ash {d['ash']:.4f} differs from proximate_analysis ash "
                        f"{data[cell]['ash']:.4f}"
                    )
                d["ash"] = data[cell]["ash"]
            _close(d, ELEMENTS + ("ash",), where, "C + H + N + S + O + ash")
            data[cell].update(d)
        elements = list(ELEMENTS)

    _check_fractions(data)
    return data, prox_keys, elements


def _check_fractions(data):
    """Every value, given or found by difference, must be a mass fraction 0-1."""
    for cell, d in data.items():
        for key, v in d.items():
            if key != "gcv" and not 0.0 <= v <= 1.0:
                raise ConfigurationError(
                    f"analysis of {cell!r}: {key} = {v:.4f} is not a mass fraction 0-1 "
                    "(negative values come from differences)"
                )
