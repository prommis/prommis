#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""
Tests for the spiral concentrator unit model (King et al., 1992).

* Helper functions: Concha & Almendra (1979) and Stokes' law settling velocities. The Lynch
  and Tromp partition curves are tested in
  prommis/physical_beneficiation/util/tests/test_partition_curve.py.
* Cut point, Eq. (8): MODSIM form (default) and the paper's Eq. 13.
* Reporting on the unit: yield and water recovery, Eqs. (18)-(19).
* Coal quality on the streams: with CoalPSDParameterBlock, the feed and every product state
  block report their own ash, volatile matter, ultimate analysis, gcv (MJ/kg, dry) and
  energy flow; with SolidPSDParameterBlock they report none. The gcv methods are tested in
  prommis/physical_beneficiation/util/tests/test_coal_psd_properties.py.
* Configuration and build: default options, choice of property package, invalid options,
  property packages the unit must reject, ports, splitters, particle size and density.
* Solved cases, each with build counts, structural and numerical diagnostics, initialization,
  solve, solution values and conservation checks:
    TestOneSplitterLynch        2 density x 2 size classes, one splitter, Lynch curve,
                                default options: Concha & Almendra settling velocity,
                                MODSIM cut point; CoalPSDParameterBlock
    TestOneSplitterLynchPaper   the same case with the equations as written in the paper:
                                settling_velocity="stokes", cut_point="paper"
    TestTwoSplittersTromp       the same feed, two splitters, Tromp curve, cut_point="paper";
                                CoalPSDParameterBlock
    TestNegativeMiddlingsGuard  heavy particles with the outer splitter at 205 mm, where the
                                middlings split (Eq. 12) must not go negative;
                                SolidPSDParameterBlock

Expected values come from an independent hand calculation of the model equations (the
examples at the bottom of spiral_concentrator.py).
"""

import math

from pyomo.environ import (
    ConcreteModel,
    Constraint,
    Expression,
    Param,
    Set,
    Var,
    assert_optimal_termination,
)
from pyomo.environ import units as pyunits
from pyomo.environ import value
from pyomo.network import Port
from pyomo.util.check_units import assert_units_consistent

from idaes.core import FlowsheetBlock
from idaes.core.initialization import (
    BlockTriangularizationInitializer,
    InitializationStatus,
)
from idaes.core.solvers import get_solver
from idaes.core.util.exceptions import ConfigurationError
from idaes.core.util.model_diagnostics import DiagnosticsToolbox
from idaes.core.util.model_statistics import (
    degrees_of_freedom,
    number_total_constraints,
    number_unused_variables,
    number_variables,
)
from idaes.models.properties.modular_properties.base.generic_property import (
    GenericParameterBlock,
)
from idaes.models.properties.modular_properties.examples.BT_ideal import (
    configuration as bt_configuration,
)

import pytest

from prommis.comminution.properties.solid_psd_properties import SolidPSDParameterBlock
from prommis.physical_beneficiation.spiral_concentrator.spiral_concentrator import (
    SpiralConcentrator,
    concha_almendra_settling_velocity,
    cut_point,
    stokes_settling_velocity,
)
from prommis.physical_beneficiation.util.coal_psd_properties import (
    CoalPSDParameterBlock,
)

# -----------------------------------------------------------------------------
# Get default solver for testing
solver = get_solver()

# Test feed: 2 density classes x 2 size classes (63-90 um and 90-106 um), 1 kg/s solids
DENSITIES = {"rho1": 1.305, "rho2": 1.347}  # relative density
EDGES_UM = [63.0, 90.0, 106.0]
FEED = {("rho1", 0): 0.20, ("rho1", 1): 0.22, ("rho2", 0): 0.30, ("rho2", 1): 0.28}
WATER = 3.0  # kg/s
CELLS = list(FEED)
# Coal quality of each density class (dry basis), for CoalPSDParameterBlock; gcv measured
PROXIMATE = {
    "rho1": {"ash": 0.0238, "volatile_matter": 0.36, "gcv": 31.90},
    "rho2": {"ash": 0.0396, "volatile_matter": 0.35, "gcv": 31.35},
}
ULTIMATE = {
    "rho1": {"C": 0.80, "H": 0.053, "N": 0.016, "S": 0.006},
    "rho2": {"C": 0.79, "H": 0.052, "N": 0.016, "S": 0.008},
}
ASH = {cell: PROXIMATE[cell[0]]["ash"] for cell in CELLS}
GCV = {cell: PROXIMATE[cell[0]]["gcv"] for cell in CELLS}  # MJ/kg, dry
SULFUR = {cell: ULTIMATE[cell[0]]["S"] for cell in CELLS}


def _build_model(
    densities=DENSITIES,
    edges_um=EDGES_UM,
    use_default_package=False,
    coal=False,
    **unit_kwargs,
):
    """Spiral on a SolidPSD package (coal=False, coal_wash=False) or on a CoalPSD package
    (coal=True, coal_wash=True), unless coal_wash is given."""
    unit_kwargs.setdefault("coal_wash", coal)
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    package_args = dict(
        size_edges=[e * 1e-6 for e in edges_um],
        sized_solid_component_list=list(densities),
        solid_density={rho: rd * 1000.0 for rho, rd in densities.items()},
        liquid_density={"H2O": 1000.0},
    )
    if coal:
        m.fs.psd = CoalPSDParameterBlock(
            proximate_analysis=PROXIMATE, ultimate_analysis=ULTIMATE, **package_args
        )
    else:
        m.fs.psd = SolidPSDParameterBlock(**package_args)
    if use_default_package:
        m.fs.config.default_property_package = m.fs.psd
        m.fs.unit = SpiralConcentrator(**unit_kwargs)
    else:
        m.fs.unit = SpiralConcentrator(property_package=m.fs.psd, **unit_kwargs)
    return m


def _set_feed(unit, feed=FEED, water=WATER):
    sb = unit.properties_in[0]
    for cell, flow in feed.items():
        sb.flow_mass_sized_comp_size[cell].fix(flow)
    sb.flow_mass_liquid_comp["H2O"].fix(water)
    sb.temperature.fix(298.15)
    sb.pressure.fix(101325.0)


def _weighted(flows, prop):
    """Flow-weighted average of a per-cell property, by hand."""
    return sum(f * prop[c] for c, f in flows.items()) / sum(flows.values())


def _check_quality_balances(unit, products):
    """Coal quality read from the state blocks balances across the unit."""
    feed = unit.properties_in[0]
    # feed values, by hand from the feed flows
    assert value(feed.proximate_mass_frac["ash"]) == pytest.approx(
        _weighted(FEED, ASH), rel=1e-8
    )
    assert value(feed.gcv) == pytest.approx(_weighted(FEED, GCV), rel=1e-8)
    # yield-weighted product ash and gcv equal the feed's; energy flows add up
    for prop in (
        lambda sb: sb.proximate_mass_frac["ash"],
        lambda sb: sb.ultimate_mass_frac["S"],
        lambda sb: sb.gcv,
    ):
        assert value(prop(feed)) == pytest.approx(
            sum(
                value(unit.solids_yield[0, p]) * value(prop(unit.stream(p)[0]))
                for p in products
            ),
            rel=1e-8,
        )
    assert value(feed.energy_flow) == pytest.approx(
        sum(value(unit.stream(p)[0].energy_flow) for p in products), rel=1e-8
    )


# -----------------------------------------------------------------------------
# Helper functions: settling velocity
def _settling_params(d_um, rho_p):
    m = ConcreteModel()
    m.d = Param(initialize=d_um, units=pyunits.um)
    m.rho_p = Param(initialize=rho_p, units=pyunits.kg / pyunits.m**3)
    m.rho_w = Param(initialize=1000.0, units=pyunits.kg / pyunits.m**3)
    m.mu = Param(initialize=1e-3, units=pyunits.Pa * pyunits.s)
    m.g = Param(initialize=9.81, units=pyunits.m / pyunits.s**2)
    return m


@pytest.mark.unit
@pytest.mark.parametrize(
    "d_um, expected, stokes",
    [
        # d* = 0.875: close to Stokes' law (0.6976 mm/s)
        (40.0, 0.7023152, 0.6976000),
        # d* = 10.06: about half of Stokes' law (92.26 mm/s)
        (460.0, 43.260196, 92.257600),
    ],
)
def test_concha_almendra_settling_velocity(d_um, expected, stokes):
    m = _settling_params(d_um, 1800.0)
    v_t = concha_almendra_settling_velocity(m.d, m.rho_p, m.rho_w, m.mu, m.g)
    assert str(pyunits.get_units(v_t)) == str(pyunits.mm / pyunits.s)
    assert_units_consistent(v_t)
    # d*^3 = (4/3) (rho_p - rho_w) g rho_w d^3 / mu^2
    # v* = 20.52 / d* (sqrt(1 + 0.0921 d*^1.5) - 1)^2;  V_T = v* ((4/3) (rho_p - rho_w) g mu
    # / rho_w^2)^(1/3)
    assert value(v_t) == pytest.approx(expected, rel=1e-6)
    v_s = stokes_settling_velocity(m.d, m.rho_p, m.rho_w, m.mu, m.g)
    assert value(v_s) == pytest.approx(stokes, rel=1e-6)


@pytest.mark.unit
def test_stokes_settling_velocity():
    m = ConcreteModel()
    m.d = Param(initialize=40.0, units=pyunits.um)
    m.rho_p = Param(initialize=1800.0, units=pyunits.kg / pyunits.m**3)
    m.rho_w = Param(initialize=1000.0, units=pyunits.kg / pyunits.m**3)
    m.mu = Param(initialize=1e-3, units=pyunits.Pa * pyunits.s)
    m.g = Param(initialize=9.81, units=pyunits.m / pyunits.s**2)
    v_t = stokes_settling_velocity(m.d, m.rho_p, m.rho_w, m.mu, m.g)
    assert str(pyunits.get_units(v_t)) == str(pyunits.mm / pyunits.s)
    # g d^2 (rho_p - rho_w) / (18 mu) = 9.81 * (40e-6)^2 * 800 / 0.018 m/s = 0.6976 mm/s
    assert value(v_t) == pytest.approx(0.697600, rel=1e-6)


# -----------------------------------------------------------------------------
# Configuration
@pytest.mark.unit
def test_config():
    m = _build_model()
    unit = m.fs.unit

    assert not unit.config.dynamic
    assert not unit.config.has_holdup
    assert unit.config.property_package is m.fs.psd
    assert unit.config.number_of_splitters == 1
    assert unit.config.partition_curve == "lynch"
    assert unit.config.settling_velocity == "concha_almendra"
    assert unit.config.cut_point == "modsim"
    # coal quality is not a unit option or property: it belongs to the streams
    assert "heating_value" not in unit.config
    for name in ("ash", "ash_content", "heating_value", "heating_value_content"):
        assert not hasattr(unit, name)


@pytest.mark.unit
def test_coal_wash_default():
    # coal_wash defaults to True: the unit is built for coal
    m = _build_model(coal=True)
    del m.fs.unit
    m.fs.unit = SpiralConcentrator(property_package=m.fs.psd)
    assert m.fs.unit.config.coal_wash is True


@pytest.mark.unit
def test_coal_wash_needs_coal_package():
    # coal_wash=True with a plain SolidPSD package: no coal quality to report
    with pytest.raises(
        ConfigurationError, match="needs a property package with coal quality"
    ):
        _build_model(coal=False, coal_wash=True)


@pytest.mark.unit
def test_coal_package_with_coal_wash_false():
    # coal_wash=False accepts a CoalPSD package too: the streams still report coal quality
    m = _build_model(coal=True, coal_wash=False)
    assert hasattr(m.fs.unit.stream("outer")[0], "gcv")


@pytest.mark.unit
@pytest.mark.parametrize("coal", [False, True])
def test_coal_quality_on_streams(coal):
    # CoalPSDParameterBlock: every state block reports coal quality; SolidPSD: none
    m = _build_model(number_of_splitters=2, coal=coal)
    unit = m.fs.unit
    for p in unit.stream_set:
        sb = unit.stream(p)[0]
        for name in ("proximate_mass_frac", "ultimate_mass_frac", "gcv", "energy_flow"):
            assert hasattr(sb, name) is coal


@pytest.mark.unit
def test_stream():
    m = _build_model(number_of_splitters=1)
    unit = m.fs.unit
    assert unit.stream("feed") is unit.properties_in
    assert unit.stream("outer") is unit.properties_outer
    assert unit.stream("inner") is unit.properties_inner
    with pytest.raises(KeyError, match="has no stream 'middlings'"):
        unit.stream("middlings")


@pytest.mark.unit
def test_default_property_package():
    m = _build_model(use_default_package=True)
    assert m.fs.unit.config.property_package is m.fs.psd


@pytest.mark.unit
def test_no_property_package():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    with pytest.raises(ConfigurationError, match="no property package provided"):
        m.fs.unit = SpiralConcentrator()


@pytest.mark.unit
@pytest.mark.parametrize(
    "option, bad_value",
    [
        ("number_of_splitters", 3),
        ("partition_curve", "whiten"),
        ("settling_velocity", "newton"),
        ("cut_point", "king2001"),
    ],
)
def test_invalid_config_value(option, bad_value):
    with pytest.raises(ValueError, match=f"invalid value for configuration '{option}'"):
        _build_model(**{option: bad_value})


@pytest.mark.unit
def test_package_without_psd_names():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.bt = GenericParameterBlock(**bt_configuration)
    with pytest.raises(ConfigurationError, match="is missing"):
        m.fs.unit = SpiralConcentrator(property_package=m.fs.bt)


@pytest.mark.unit
def test_package_with_unsized_solids():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.psd = SolidPSDParameterBlock(
        size_edges=[63e-6, 90e-6],
        sized_solid_component_list=["rho1"],
        unsized_solid_component_list=["clay"],
        solid_density={"rho1": 1305.0, "clay": 2600.0},
    )
    with pytest.raises(ConfigurationError, match="unsized solids"):
        m.fs.unit = SpiralConcentrator(property_package=m.fs.psd)


@pytest.mark.unit
def test_package_without_water():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.psd = SolidPSDParameterBlock(
        size_edges=[63e-6, 90e-6],
        sized_solid_component_list=["rho1"],
        solid_density={"rho1": 1305.0},
        liquid_component_list=["oil"],
        liquid_density={"oil": 850.0},
    )
    with pytest.raises(ConfigurationError, match="H2O"):
        m.fs.unit = SpiralConcentrator(property_package=m.fs.psd)


@pytest.mark.unit
def test_particle_lighter_than_water():
    # Concha & Almendra needs rho_p > rho_w; Stokes' law gives a negative V_T instead
    light = {"oil_drop": 0.9, "rho1": 1.305}
    with pytest.raises(ConfigurationError, match="not heavier than water"):
        _build_model(densities=light)
    m = _build_model(densities=light, settling_velocity="stokes")
    assert value(m.fs.unit.V_T["oil_drop", 0]) < 0


@pytest.mark.unit
@pytest.mark.parametrize(
    "n_splitters, ports, splitters",
    [
        (1, ["inlet", "outer", "inner"], ["outer"]),
        (2, ["inlet", "outer", "middlings", "inner"], ["outer", "inner"]),
    ],
)
def test_ports_and_splitters(n_splitters, ports, splitters):
    m = _build_model(number_of_splitters=n_splitters)
    unit = m.fs.unit
    for name in ports:
        assert isinstance(getattr(unit, name), Port)
    assert hasattr(unit, "properties_middlings") is (n_splitters == 2)
    assert list(unit.splitter_set) == splitters
    assert all(unit.p_r[s].fixed for s in splitters)


@pytest.mark.unit
@pytest.mark.parametrize("curve, has_ep", [("lynch", False), ("tromp", True)])
def test_partition_curve_components(curve, has_ep):
    m = _build_model(partition_curve=curve)
    assert hasattr(m.fs.unit, "Ep_v") is has_ep
    assert hasattr(m.fs.unit, "Ep_c") is has_ep


@pytest.mark.unit
def test_set_splitter_position():
    m = _build_model(number_of_splitters=2)
    unit = m.fs.unit
    unit.set_splitter_position("outer", 190.0)
    unit.set_splitter_position("inner", 120.0)
    assert value(unit.p_r["outer"]) == pytest.approx(190.0 / 240.0, rel=1e-12)
    assert value(unit.p_r["inner"]) == pytest.approx(0.5, rel=1e-12)
    assert value(unit.splitter_position["outer"]) == pytest.approx(190.0, rel=1e-12)

    unit.trough_width.set_value(300.0)
    unit.set_splitter_position("outer", 200.0)
    assert value(unit.p_r["outer"]) == pytest.approx(200.0 / 300.0, rel=1e-12)


@pytest.mark.unit
@pytest.mark.parametrize(
    "p_r, expected_fine, expected_coarse",
    [
        # fine: 106-125 um (d_p = 115.1 um), coarse: 1000-1180 um (d_p = 1086.3 um)
        (0.5, 1.5571865, 2.2437576),
        (0.8, 1.3363809, 1.8004080),
        (0.95, 0.9696995, 1.2),  # coarse class held at the 1.2 floor
    ],
)
def test_cut_point_modsim(p_r, expected_fine, expected_coarse):
    # rho_50 = rho_50i (1 - (0.45 + 0.0005 d) p_r^5.4)                     d <= 880 um
    # rho_50 = max(2.26 (1 - (0.5 + 0.000455 d) p_r^(5.4 + 0.0083 (d - 880))), 1.2)
    m = _build_model(edges_um=[106.0, 125.0, 1000.0, 1180.0], cut_point="modsim")
    unit = m.fs.unit
    unit.p_r["outer"].fix(p_r)
    assert value(unit.rho_50["outer", 0]) == pytest.approx(expected_fine, rel=1e-6)
    assert value(unit.rho_50["outer", 2]) == pytest.approx(expected_coarse, rel=1e-6)


@pytest.mark.unit
def test_cut_point_function():
    # the function used by the unit, with plain numbers
    assert value(cut_point(115.1, 0.5)) == pytest.approx(
        value(cut_point(115.1, 0.5, "modsim")), rel=1e-12
    )
    # paper, Eq. 13: rho_50i (1 - 0.604 p_r^5.4); rho_50i(115.1 um) = 1.57614
    assert value(cut_point(115.1, 0.8, "paper")) == pytest.approx(
        1.5761416 * (1 - 0.604 * 0.8**5.4), rel=1e-6
    )


@pytest.mark.unit
def test_cut_point_paper_vs_modsim():
    # the MODSIM coefficient equals the paper's 0.604 at d_p = 308 um
    d = 308.0
    edges = [d / 1.01, d * 1.01]  # geometric mean = 308 um
    rho_50 = {}
    for form in ("paper", "modsim"):
        m = _build_model(edges_um=edges, cut_point=form)
        m.fs.unit.p_r["outer"].fix(0.8)
        rho_50[form] = value(m.fs.unit.rho_50["outer", 0])
    assert rho_50["modsim"] == pytest.approx(rho_50["paper"], rel=1e-9)


@pytest.mark.unit
def test_particle_size_and_density():
    m = _build_model()
    unit = m.fs.unit
    # geometric mean of the interval edges, in um
    assert value(unit.d_p[0]) == pytest.approx(math.sqrt(63.0 * 90.0), rel=1e-10)
    assert value(unit.d_p[1]) == pytest.approx(math.sqrt(90.0 * 106.0), rel=1e-10)
    assert value(unit.rho_s["rho1"]) == pytest.approx(1.305, rel=1e-12)
    assert value(unit.rho_s["rho2"]) == pytest.approx(1.347, rel=1e-12)


# -----------------------------------------------------------------------------
class _OneSplitterLynchCase(object):
    """One splitter at 160 mm of a 240 mm trough, Lynch curve.

    Subclasses set OPTIONS (unit options) and EXPECTED (solution values).
    """

    OPTIONS = {}
    EXPECTED = None

    @pytest.fixture(scope="class")
    def model(self):
        # CoalPSDParameterBlock adds coal quality to the streams; it does not change the split
        m = _build_model(
            number_of_splitters=1, partition_curve="lynch", coal=True, **self.OPTIONS
        )
        m.fs.unit.set_splitter_position("outer", 160.0)
        _set_feed(m.fs.unit)
        return m

    @pytest.mark.build
    @pytest.mark.unit
    def test_build(self, model):
        unit = model.fs.unit
        assert isinstance(unit.p_r, Var)
        assert isinstance(unit.splitter_set, Set)
        for name in [
            "d_p",
            "rho_s",
            "V_T",
            "P_s",
            "R_f",
            "P_1",
            "I_c",
            "rho_50i",
            "rho_50",
            "P_2",
            "recovery",
            "solids_split",
            "water_split",
            "solids_yield",
            "water_recovery",
        ]:
            assert isinstance(getattr(unit, name), Expression)
        for name in [
            "solids_split_eqn",
            "solids_balance_eqn",
            "liquid_split_eqn",
            "liquid_balance_eqn",
            "temperature_eqn",
            "pressure_eqn",
        ]:
            assert isinstance(getattr(unit, name), Constraint)

        # 3 state blocks x (4 solids + 1 water + T + P) + p_r; coal quality adds no Vars
        assert number_variables(unit) == 22
        assert number_total_constraints(unit) == 14
        assert number_unused_variables(unit) == 0

    @pytest.mark.component
    def test_structural_issues(self, model):
        assert_units_consistent(model.fs.unit)
        assert degrees_of_freedom(model.fs.unit) == 0

        dt = DiagnosticsToolbox(model=model)
        dt.assert_no_structural_warnings()

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_initialize(self, model):
        initializer = BlockTriangularizationInitializer()
        initializer.initialize(model.fs.unit)
        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solve(self, model):
        results = solver.solve(model)
        assert_optimal_termination(results)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_numerical_issues(self, model):
        dt = DiagnosticsToolbox(model=model)
        dt.assert_no_numerical_warnings()

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solution(self, model):
        unit = model.fs.unit
        outer = unit.properties_outer[0]
        inner = unit.properties_inner[0]
        exp = self.EXPECTED

        for cell, flow in exp["outer"].items():
            assert value(outer.flow_mass_sized_comp_size[cell]) == pytest.approx(
                flow, rel=1e-5
            )
        assert value(outer.flow_mass_liquid_comp["H2O"]) == pytest.approx(
            2.7480554, rel=1e-5
        )
        assert value(unit.R_f["outer"]) == pytest.approx(0.9160185, rel=1e-5)
        assert value(unit.V_T["rho2", 1]) == pytest.approx(exp["V_T"], rel=1e-5)
        assert value(unit.P_s["rho2", 1]) == pytest.approx(exp["P_s"], rel=1e-5)
        assert value(unit.rho_50["outer", 1]) == pytest.approx(exp["rho_50"], rel=1e-6)
        assert value(unit.recovery["outer", "rho2", 1]) == pytest.approx(
            exp["recovery"], rel=1e-5
        )
        assert value(unit.solids_yield[0, "outer"]) == pytest.approx(
            exp["yield"], rel=1e-5
        )
        # coal quality of the products, from their state blocks
        assert value(outer.proximate_mass_frac["ash"]) == pytest.approx(
            exp["ash_outer"], rel=1e-5
        )
        assert value(inner.proximate_mass_frac["ash"]) == pytest.approx(
            exp["ash_inner"], rel=1e-5
        )
        # flow-weighted by hand from the outer (clean coal) flows
        assert value(outer.gcv) == pytest.approx(_weighted(exp["outer"], GCV), rel=1e-6)
        assert value(outer.ultimate_mass_frac["S"]) == pytest.approx(
            _weighted(exp["outer"], SULFUR), rel=1e-6
        )
        assert value(outer.energy_flow) == pytest.approx(
            sum(f * GCV[c] for c, f in exp["outer"].items()), rel=1e-5
        )  # MW = kg/s*MJ/kg
        # Eq. (19): water recovery to the outer product (clean coal) is R_f
        assert value(unit.water_recovery[0, "outer"]) == pytest.approx(
            0.9160185, rel=1e-5
        )
        assert value(unit.water_recovery[0, "inner"]) == pytest.approx(
            1 - 0.9160185, rel=1e-5
        )
        assert value(unit.water_recovery[0, "feed"]) == pytest.approx(1.0, rel=1e-12)
        assert value(inner.temperature) == pytest.approx(298.15, rel=1e-8)
        assert value(inner.pressure) == pytest.approx(101325.0, rel=1e-8)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_conservation(self, model):
        unit = model.fs.unit
        feed = unit.properties_in[0]
        products = [unit.properties_outer[0], unit.properties_inner[0]]
        for cell in CELLS:
            assert value(feed.flow_mass_sized_comp_size[cell]) == pytest.approx(
                sum(value(p.flow_mass_sized_comp_size[cell]) for p in products),
                rel=1e-8,
            )
        assert value(feed.flow_mass_liquid_comp["H2O"]) == pytest.approx(
            sum(value(p.flow_mass_liquid_comp["H2O"]) for p in products), rel=1e-8
        )
        _check_quality_balances(unit, ["outer", "inner"])


class TestOneSplitterLynch(_OneSplitterLynchCase):
    """Default options: Concha & Almendra (1979) V_T, MODSIM cut point, one size per class."""

    OPTIONS = {}
    EXPECTED = {
        "outer": {
            ("rho1", 0): 0.1832037,
            ("rho1", 1): 0.2015241,
            ("rho2", 0): 0.2748055,
            ("rho2", 1): 0.2564671,
        },
        "V_T": 1.7244123,
        "P_s": 0.9996684,
        "rho_50": 1.5130224,
        "recovery": 0.9159538,
        "yield": 0.9160004,
        "ash_outer": 0.0329639,
        "ash_inner": 0.0329654,
    }


class TestOneSplitterLynchPaper(_OneSplitterLynchCase):
    """The equations as written in the paper: Stokes' law and Eq. 13. V_T of the coarser,
    heavier cell is close to V_50, so part of it settles."""

    OPTIONS = {"settling_velocity": "stokes", "cut_point": "paper"}
    EXPECTED = {
        "outer": {
            ("rho1", 0): 0.1832037,
            ("rho1", 1): 0.2015241,
            ("rho2", 0): 0.2748055,
            ("rho2", 1): 0.2543421,
        },
        "V_T": 1.8041571,
        "P_s": 0.9644128,
        "rho_50": 1.4941520,
        "recovery": 0.9083645,
        "yield": 0.9138754,
        "ash_outer": 0.0329484,
        "ash_inner": 0.0331291,
    }


# -----------------------------------------------------------------------------
class TestTwoSplittersTromp(object):
    """Two splitters at 120 mm (inner) and 160 mm (outer), Tromp curve, the paper's Eq. 13."""

    @pytest.fixture(scope="class")
    def model(self):
        m = _build_model(
            number_of_splitters=2, partition_curve="tromp", cut_point="paper", coal=True
        )
        m.fs.unit.set_splitter_position("outer", 160.0)
        m.fs.unit.set_splitter_position("inner", 120.0)
        _set_feed(m.fs.unit)
        return m

    @pytest.mark.build
    @pytest.mark.unit
    def test_build(self, model):
        unit = model.fs.unit
        assert isinstance(unit.middlings, Port)
        assert isinstance(unit.Ep_v, Expression)
        assert isinstance(unit.Ep_c, Expression)

        # 4 state blocks x 7 + p_r[outer, inner]
        assert number_variables(unit) == 30
        assert number_total_constraints(unit) == 21
        assert number_unused_variables(unit) == 0

    @pytest.mark.component
    def test_structural_issues(self, model):
        assert_units_consistent(model.fs.unit)
        assert degrees_of_freedom(model.fs.unit) == 0

        dt = DiagnosticsToolbox(model=model)
        dt.assert_no_structural_warnings()

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_initialize(self, model):
        initializer = BlockTriangularizationInitializer()
        initializer.initialize(model.fs.unit)
        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solve(self, model):
        results = solver.solve(model)
        assert_optimal_termination(results)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_numerical_issues(self, model):
        dt = DiagnosticsToolbox(model=model)
        dt.assert_no_numerical_warnings()

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solution(self, model):
        unit = model.fs.unit
        expected = {
            "outer": {
                ("rho1", 0): 0.1832037,
                ("rho1", 1): 0.2015241,
                ("rho2", 0): 0.2748055,
                ("rho2", 1): 0.2564651,
            },
            "middlings": {
                ("rho1", 0): 0.0097743,
                ("rho1", 1): 0.0107518,
                ("rho2", 0): 0.0146615,
                ("rho2", 1): 0.0136879,
            },
            "inner": {
                ("rho1", 0): 0.0070220,
                ("rho1", 1): 0.0077242,
                ("rho2", 0): 0.0105329,
                ("rho2", 1): 0.0098469,
            },
        }
        blocks = {
            "outer": unit.properties_outer,
            "middlings": unit.properties_middlings,
            "inner": unit.properties_inner,
        }
        for product, flows in expected.items():
            for cell, flow in flows.items():
                assert value(blocks[product][0].flow_mass_sized_comp_size[cell]) == (
                    pytest.approx(flow, rel=1e-4)
                )
        water = {"outer": 2.7480554, "middlings": 0.1466151, "inner": 0.1053295}
        for product, flow in water.items():
            assert value(blocks[product][0].flow_mass_liquid_comp["H2O"]) == (
                pytest.approx(flow, rel=1e-5)
            )
        assert value(unit.P_s["rho2", 1]) == pytest.approx(0.9996675, rel=1e-5)
        assert value(unit.solids_yield[0, "middlings"]) == pytest.approx(
            0.0488755, rel=1e-5
        )
        middlings = unit.properties_middlings[0]
        assert value(middlings.proximate_mass_frac["ash"]) == pytest.approx(
            0.0329645, rel=1e-5
        )
        assert value(middlings.gcv) == pytest.approx(
            _weighted(expected["middlings"], GCV), rel=1e-4
        )
        # volatile matter given, fixed carbon by difference in the package
        assert value(middlings.proximate_mass_frac["fixed_carbon"]) == pytest.approx(
            1
            - value(middlings.proximate_mass_frac["ash"])
            - value(middlings.proximate_mass_frac["volatile_matter"]),
            rel=1e-8,
        )
        for product in ("outer", "middlings", "inner"):
            assert value(unit.water_recovery[0, product]) == pytest.approx(
                water[product] / WATER, rel=1e-5
            )

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_conservation(self, model):
        unit = model.fs.unit
        feed = unit.properties_in[0]
        products = [
            unit.properties_outer[0],
            unit.properties_middlings[0],
            unit.properties_inner[0],
        ]
        for cell in CELLS:
            assert value(feed.flow_mass_sized_comp_size[cell]) == pytest.approx(
                sum(value(p.flow_mass_sized_comp_size[cell]) for p in products),
                rel=1e-8,
            )
        assert value(feed.flow_mass_liquid_comp["H2O"]) == pytest.approx(
            sum(value(p.flow_mass_liquid_comp["H2O"]) for p in products), rel=1e-8
        )
        _check_quality_balances(unit, ["outer", "middlings", "inner"])
        assert sum(
            value(unit.water_recovery[0, p]) for p in ["outer", "middlings", "inner"]
        ) == pytest.approx(1.0, rel=1e-8)


# -----------------------------------------------------------------------------
class TestNegativeMiddlingsGuard(object):
    """Heavy particles with the outer splitter at 205 mm.

    For these cells Eq. (10) gives a slightly higher recovery at the outer splitter than at
    the inner one; Eq. (12) must keep the middlings non-negative so the model stays feasible.
    """

    @pytest.fixture(scope="class")
    def model(self):
        m = _build_model(
            densities={"rd2232": 2.232, "rd2670": 2.670},
            edges_um=[212.0, 250.0, 300.0],
            number_of_splitters=2,
        )
        m.fs.unit.set_splitter_position("outer", 205.0)
        m.fs.unit.set_splitter_position("inner", 120.0)
        feed = {
            ("rd2232", 0): 0.25,
            ("rd2232", 1): 0.25,
            ("rd2670", 0): 0.25,
            ("rd2670", 1): 0.25,
        }
        _set_feed(m.fs.unit, feed=feed)
        return m

    @pytest.mark.unit
    def test_recovery_inversion(self, model):
        unit = model.fs.unit
        assert value(unit.recovery["outer", "rd2232", 0]) > value(
            unit.recovery["inner", "rd2232", 0]
        )

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solve(self, model):
        results = solver.solve(model)
        assert_optimal_termination(results)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solution(self, model):
        unit = model.fs.unit
        for cell in model.fs.unit.properties_in[0].flow_mass_sized_comp_size:
            mid = value(unit.properties_middlings[0].flow_mass_sized_comp_size[cell])
            assert mid >= 0.0
            split = value(unit.solids_split["middlings", cell[0], cell[1]])
            diff = value(
                unit.recovery[("inner", *cell)] - unit.recovery[("outer", *cell)]
            )
            # smooth_max(diff, 0, 1e-6): equals max(diff, 0) to within 1e-6
            assert split == pytest.approx(max(diff, 0.0), abs=1e-6)
