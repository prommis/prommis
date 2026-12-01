#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
import re
import pytest

from pyomo.environ import (
    SolverFactory,
    ConcreteModel,
    Constraint,
    Objective,
    Param,
    Set,
    TransformationFactory,
    Var,
    assert_optimal_termination,
    value,
    units,
)
from pyomo.network import Arc
from pyomo.util.check_units import assert_units_consistent

from idaes.core import (
    FlowsheetBlock,
    MaterialBalanceType,
    MomentumBalanceType,
)
from prommis.nanofiltration.membrane_cascade_flowsheet.multistart_solve import MultistartSolve
from idaes.core.util.model_diagnostics import DiagnosticsToolbox
from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.models.unit_models import (
    EnergySplittingType,
    Mixer,
    MixingType,
    MomentumMixingType,
    Separator as Splitter,
)

from prommis.nanofiltration.membrane_cascade_flowsheet.diafiltration_flowsheet_model import (
    DiafiltrationModel,
)
from prommis.nanofiltration.membrane_cascade_flowsheet.precipitator import Precipitator
from prommis.nanofiltration.membrane_cascade_flowsheet.solute_property import (
    SoluteParameters,
)

# -----------------------------------------------------------------------------
# Test settings

# Get default solver for testing (replace with SolverFactory("gams:conopt") if required)
solver = SolverFactory("gams:conopt")

# model size and superstructure configuration
num_s = 3
num_t = 10
mix_style = "stage"

# solutes
solutes = ["Li", "Co", "Fe"]

# membrane performance
flux = 0.1  # m^3 / m^2 / hr
sieving_coefficient_c1 = {"Li": 0.7, "Co": 0.3, "Fe": 0.03}  # NF90
sieving_coefficient_c2 = {"Li": 0.81, "Co": 0.15, "Fe": 0.17}  # NF270

# inlet conditions
feed = {
    "solvent": 100,  # m^3/hr of water
    "Li": 0.8 * 100,  # kg/hr
    "Co": 6.5 * 100,  # kg/hr
    "Fe": 0.5 * 100,  # kg/hr
}
diaf = {
    "solvent": 30,  # m^3/hr of water
    "Li": 0.1 * 30,  # kg/hr
    "Co": 0.2 * 30,  # kg/hr
    "Fe": 0.2 * 30,  # kg/hr
}

# precipitators
use_precipitators = False
cascade_precipitate_yield = {
    "permeate": {"Li": 0.81, "Co": 0.01, "Fe": 0.5},
    "retentate": {"Li": 0.20, "Co": 0.89, "Fe": 0.5},
}
precipitator_yields = {
    "Li": {"Li": 0.81, "Co": 0.99, "Fe": 0.99},
    "Co": {"Li": 0.20, "Co": 0.89, "Fe": 0.09},
    "Fe": {"Li": 0.01, "Co": 0.25, "Fe": 0.99},
}


@pytest.fixture(scope="module")
def model():
    """Construct the multicascade flowsheet once for the entire test module."""
    df = DiafiltrationModel(
        NS=num_s,
        NT=num_t,
        solutes=solutes,
        flux=flux,
        sieving_coefficient=sieving_coefficient_c1,
        feed=feed,
        diafiltrate=diaf,
        precipitate=use_precipitators,
        precipitate_yield=cascade_precipitate_yield,
    )

    # cascade 1
    cascade1 = df.build_cascade_block(mix_style, LiLB=0.5, CoLB=0.5, periods=1)

    # initialize cascade 2 with permeate outlet of cascade 1
    cascade2_feed = {
        "solvent": cascade1.period[1]
        .fs.mix_product_permeate.mixed_state[0]
        .flow_vol.value,
        "Li": cascade1.period[1]
        .fs.mix_product_permeate.mixed_state[0]
        .flow_mass_solute["Li"]
        .value,
        "Co": cascade1.period[1]
        .fs.mix_product_permeate.mixed_state[0]
        .flow_mass_solute["Co"]
        .value,
        "Fe": cascade1.period[1]
        .fs.mix_product_permeate.mixed_state[0]
        .flow_mass_solute["Fe"]
        .value,
    }
    df.feed = cascade2_feed
    df.sieving_coefficient = sieving_coefficient_c2
    cascade2 = df.build_cascade_block(mix_style, LiLB=0.5, CoLB=0.5, periods=1)

    # assemble combined flowsheet
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.properties = SoluteParameters(solutes=solutes)
    m.fs.solutes = Set(initialize=solutes)
    m.fs.c1 = cascade1
    m.fs.c2 = cascade2

    # connect cascade 1 to splitter to cascade 2
    m.fs.split_c1 = Splitter(
        outlet_list=["recycle", "forward"],
        property_package=m.fs.properties,
        material_balance_type=MaterialBalanceType.componentTotal,
        momentum_balance_type=MomentumBalanceType.none,
        energy_split_basis=EnergySplittingType.none,
    )
    m.fs.cascade1_to_split_c1 = Arc(
        source=m.fs.c1.period[1].fs.mix_product_permeate.outlet,
        destination=m.fs.split_c1.inlet,
    )
    m.fs.split_c1_to_cascade2 = Arc(
        source=m.fs.split_c1.forward,
        destination=m.fs.c2.period[1].fs.split_feed.inlet,
    )
    m.fs.c2.period[1].fs.split_feed.inlet.unfix()
    TransformationFactory("network.expand_arcs").apply_to(m)

    # add 3 precipitators, one for each solute
    m.fs.precipitator = Precipitator(
        solutes,
        outlet_list=["solid", "downstream", "recycle"],
        yields=precipitator_yields,
        property_package=m.fs.properties,
        material_balance_type=MaterialBalanceType.componentTotal,
        momentum_balance_type=MomentumBalanceType.none,
        energy_split_basis=EnergySplittingType.none,
    )
    m.fs.add_component(
        "connect_precipitator_Fe_inlet",
        Arc(
            source=m.fs.c1.period[1].fs.mix_product_retentate.outlet,
            destination=m.fs.precipitator["Fe"].inlet,
        ),
    )
    m.fs.add_component(
        "connect_precipitator_Co_inlet",
        Arc(
            source=m.fs.c2.period[1].fs.mix_product_retentate.outlet,
            destination=m.fs.precipitator["Co"].inlet,
        ),
    )
    m.fs.add_component(
        "connect_precipitator_Li_inlet",
        Arc(
            source=m.fs.c2.period[1].fs.mix_product_permeate.outlet,
            destination=m.fs.precipitator["Li"].inlet,
        ),
    )

    # connect recycle mixers into each cascade diafiltrate inlet
    m.fs.prec_recycle_mixers = Mixer(
        [1, 2],
        inlet_list=["retentate", "permeate"],
        property_package=m.fs.properties,
        material_balance_type=MaterialBalanceType.componentTotal,
        energy_mixing_type=MixingType.none,
        momentum_mixing_type=MomentumMixingType.none,
    )
    m.fs.add_component(
        "connect_precipitator_Fe_to_rec_mixer",
        Arc(
            source=m.fs.precipitator["Fe"].recycle,
            destination=m.fs.prec_recycle_mixers[1].retentate,
        ),
    )
    m.fs.add_component(
        "connect_c1_permeate_to_rec_mixer",
        Arc(
            source=m.fs.split_c1.recycle,
            destination=m.fs.prec_recycle_mixers[1].permeate,
        ),
    )
    m.fs.add_component(
        "connect_precipitator_Co_to_rec_mixer",
        Arc(
            source=m.fs.precipitator["Co"].recycle,
            destination=m.fs.prec_recycle_mixers[2].retentate,
        ),
    )
    m.fs.add_component(
        "connect_precipitator_Li_to_rec_mixer",
        Arc(
            source=m.fs.precipitator["Li"].recycle,
            destination=m.fs.prec_recycle_mixers[2].permeate,
        ),
    )
    for i in [1, 2]:
        m.fs.add_component(
            f"connect_prec_inlet_mixer_{i}",
            Arc(
                source=m.fs.prec_recycle_mixers[i].outlet,
                destination=getattr(m.fs, f"c{i}").period[1].fs.split_diafiltrate.inlet,
            ),
        )
    TransformationFactory("network.expand_arcs").apply_to(m)

    # configure degrees of freedom
    m.fs.c1.period[1].fs.split_diafiltrate.inlet.unfix()
    m.fs.c2.period[1].fs.split_diafiltrate.inlet.unfix()
    for prod in solutes:
        m.fs.precipitator[prod].volume.unfix()
        m.fs.precipitator[prod].split_inlet["bypass"].unfix()
        m.fs.precipitator[prod].ro_tubes.fix(6)
        for sol in solutes:
            m.fs.precipitator[prod].yields[sol, "recycle"].fix(0.005)

    # recovery lower bounds
    m.fs.li_recovery = Param(initialize=0.7, mutable=True)
    m.fs.co_recovery = Param(initialize=0.7, mutable=True)
    m.fs.fe_recovery = Param(initialize=0.7, mutable=True)
    m.fs.li_rec_lb = Constraint(
        expr=m.fs.precipitator["Li"].solid.flow_mass_solute[0, "Li"]
        >= m.fs.li_recovery * feed["Li"] * units.kg / units.hour
    )
    m.fs.co_rec_lb = Constraint(
        expr=m.fs.precipitator["Co"].solid.flow_mass_solute[0, "Co"]
        >= m.fs.co_recovery * feed["Co"] * units.kg / units.hour
    )
    m.fs.fe_rec_lb = Constraint(
        expr=m.fs.precipitator["Fe"].solid.flow_mass_solute[0, "Fe"]
        >= m.fs.fe_recovery * feed["Fe"] * units.kg / units.hour
    )

    # overall objective
    m.overall_cost_objective = Objective(
        expr=m.fs.c1.cost_objective.expr + m.fs.c2.cost_objective.expr
    )

    return m


@pytest.fixture(scope="module")
def solved_model(model):
    """Solve the shared model once and return the model and solver results."""
    results = solver.solve(model)
    return model, results


# -----------------------------------------------------------------------------
class TestMultiCascadeFlowsheet(object):
    @pytest.mark.build
    @pytest.mark.unit
    def test_build(self, model):
        # sets
        assert len(model.fs.solutes) == len(solutes)

        # check both cascades are constructed and indexed correctly
        for cascade in [model.fs.c1, model.fs.c2]:
            assert len(cascade.period) == 1
            p = cascade.period[1]
            assert len(p.fs.stages) == num_s
            assert len(p.fs.tubes) == num_t
            assert len(p.fs.split_feed) == 1
            assert len(p.fs.split_diafiltrate) == 1
            assert len(p.fs.stage) == num_s
            for i in p.fs.stages:
                assert len(p.fs.stage[i].elements) == num_t
            assert len(p.fs.split_retentate) == num_s
            assert len(p.fs.split_permeate) == num_s
            assert len(p.fs.inlet_mixers) == num_s
            assert len(p.fs.splitters) == num_s
            assert len(p.fs.mix_product_retentate) == 1
            assert len(p.fs.mix_product_permeate) == 1

        # inter-cascade splitter, precipitators, and recycle mixers
        assert len(model.fs.split_c1) == 1
        assert len(model.fs.precipitator) == len(solutes)
        assert len(model.fs.prec_recycle_mixers) == 2

        # recovery lower bounds
        assert hasattr(model.fs, "li_recovery")
        assert hasattr(model.fs, "co_recovery")
        assert hasattr(model.fs, "fe_recovery")
        assert hasattr(model.fs, "li_rec_lb")
        assert hasattr(model.fs, "co_rec_lb")
        assert hasattr(model.fs, "fe_rec_lb")

        # objective
        assert (
            len([obj for obj in model.component_data_objects(Objective, active=True)])
            == 1
        )
        assert hasattr(model, "overall_cost_objective")

    @pytest.mark.component
    def test_units(self, model):
        assert_units_consistent(model)

    @pytest.mark.unit
    def test_dof(self, model):
        assert degrees_of_freedom(model) == 83

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_initialize(self, model):
        # check internal membrane cascade recycles converged during build_cascade_block
        for cascade in [model.fs.c1, model.fs.c2]:
            p = cascade.period[1]
            for i in p.fs.stages:
                if i != num_s:
                    assert value(
                        p.fs.inlet_mixers[i].recycle_state[0].flow_vol
                    ) == pytest.approx(
                        value(p.fs.split_retentate[i + 1].recycle_state[0].flow_vol),
                        rel=1e-6,
                        abs=1e-6,
                    )
                    for sol in solutes:
                        assert value(
                            p.fs.inlet_mixers[i].recycle_state[0].flow_mass_solute[sol]
                        ) == pytest.approx(
                            value(
                                p.fs.split_retentate[i + 1]
                                .recycle_state[0]
                                .flow_mass_solute[sol]
                            ),
                            rel=1e-6,
                            abs=1e-6,
                        )

        # check cascade 2 feed was initialized from cascade 1 permeate outlet
        c1_perm = model.fs.c1.period[1].fs.mix_product_permeate.mixed_state[0]
        c2_feed = model.fs.c2.period[1].fs.split_feed.mixed_state[0]
        assert value(c2_feed.flow_vol) == pytest.approx(
            value(c1_perm.flow_vol), rel=1e-6, abs=1e-6
        )
        for sol in solutes:
            assert value(c2_feed.flow_mass_solute[sol]) == pytest.approx(
                value(c1_perm.flow_mass_solute[sol]), rel=1e-6, abs=1e-6
            )

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solve(self, solved_model):
        _, results = solved_model
        assert_optimal_termination(results)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_numerical_issues(self, solved_model):
        m, _ = solved_model
        dt = DiagnosticsToolbox(model=m)
        with pytest.raises(AssertionError, match=re.escape("Numerical issues found (2).")):
            dt.assert_no_numerical_warnings()

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solution(self, solved_model):
        m, _ = solved_model

        # precipitator solid outlets
        assert pytest.approx(0.0, abs=1e-6) == value(
            m.fs.precipitator["Li"].solid.flow_vol[0]
        )  # TODO: fill in expected value
        assert pytest.approx(56.0, abs=1e-3) == value(
            m.fs.precipitator["Li"].solid.flow_mass_solute[0, "Li"]
        )  # TODO: fill in expected value
        assert pytest.approx(65.011, abs=1e-3) == value(
            m.fs.precipitator["Li"].solid.flow_mass_solute[0, "Co"]
        )  # TODO: fill in expected value
        assert pytest.approx(2.077, abs=1e-3) == value(
            m.fs.precipitator["Li"].solid.flow_mass_solute[0, "Fe"]
        )  # TODO: fill in expected value

        assert pytest.approx(0.0, abs=1e-6) == value(
            m.fs.precipitator["Co"].solid.flow_vol[0]
        )  # TODO: fill in expected value
        assert pytest.approx(1.594, abs=1e-3) == value(
            m.fs.precipitator["Co"].solid.flow_mass_solute[0, "Li"]
        )  # TODO: fill in expected value
        assert pytest.approx(454.999, abs=1e-3) == value(
            m.fs.precipitator["Co"].solid.flow_mass_solute[0, "Co"]
        )  # TODO: fill in expected value
        assert pytest.approx(1.152, abs=1e-3) == value(
            m.fs.precipitator["Co"].solid.flow_mass_solute[0, "Fe"]
        )  # TODO: fill in expected value

        assert pytest.approx(0.0, abs=1e-6) == value(
            m.fs.precipitator["Fe"].solid.flow_vol[0]
        )  # TODO: fill in expected value
        assert pytest.approx(0.033, abs=1e-3) == value(
            m.fs.precipitator["Fe"].solid.flow_mass_solute[0, "Li"]
        )  # TODO: fill in expected value
        assert pytest.approx(19.091, abs=1e-3) == value(
            m.fs.precipitator["Fe"].solid.flow_mass_solute[0, "Co"]
        )  # TODO: fill in expected value
        assert pytest.approx(35.0, abs=1e-3) == value(
            m.fs.precipitator["Fe"].solid.flow_mass_solute[0, "Fe"]
        )  # TODO: fill in expected value

        # recovery lower bounds satisfied
        assert (
            value(m.fs.precipitator["Li"].solid.flow_mass_solute[0, "Li"])
            >= value(m.fs.li_recovery) * feed["Li"] - 1e-6
        )
        assert (
            value(m.fs.precipitator["Co"].solid.flow_mass_solute[0, "Co"])
            >= value(m.fs.co_recovery) * feed["Co"] - 1e-6
        )
        assert (
            value(m.fs.precipitator["Fe"].solid.flow_mass_solute[0, "Fe"])
            >= value(m.fs.fe_recovery) * feed["Fe"] - 1e-6
        )

        # membrane lengths
        assert pytest.approx(329.320, abs=1e-3) == value(
            m.fs.c1.period[1].fs.stage[1].length
        )  # TODO: fill in expected value
        assert pytest.approx(877.489, abs=1e-3) == value(
            m.fs.c2.period[1].fs.stage[1].length
        )  # TODO: fill in expected value

        # overall objective
        assert pytest.approx(427065.182, abs=1e-3) == value(
            m.overall_cost_objective
        )  # TODO: fill in expected value

        # flows all greater than or equal to 0
        for i in m.component_data_objects(Var):
            if "flow_vol" in i.name or "flow_mass_solute" in i.name:
                assert value(i) >= 0

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_conservation(self, solved_model):
        m, _ = solved_model

        # overall solvent mass balance (feed into cascade 1 vs. all precipitator exits)
        assert value(
            m.fs.c1.period[1].fs.split_feed.mixed_state[0].flow_vol
            * m.fs.properties.dens_H2O
        ) == pytest.approx(
            value(
                sum(
                    m.fs.precipitator[prod].solid_state[0].flow_vol
                    + m.fs.precipitator[prod].downstream_state[0].flow_vol
                    for prod in solutes
                )
                * m.fs.properties.dens_H2O
            ),
            rel=1e-6,
            abs=1e-6,
        )

        # overall solute mass balances
        for sol in solutes:
            assert value(
                m.fs.c1.period[1]
                .fs.split_feed.mixed_state[0]
                .flow_mass_solute[sol]
            ) == pytest.approx(
                value(
                    sum(
                        m.fs.precipitator[prod].solid_state[0].flow_mass_solute[sol]
                        + m.fs.precipitator[prod]
                        .downstream_state[0]
                        .flow_mass_solute[sol]
                        for prod in solutes
                    )
                ),
                rel=1e-6,
                abs=1e-6,
            )
