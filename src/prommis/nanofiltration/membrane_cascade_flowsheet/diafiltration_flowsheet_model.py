#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Class for building the full IDAES diafiltration flowsheet."""

import logging

from pyomo.core.base.param import ScalarParam
from pyomo.core.expr import identify_components

# Pyomo imports
from pyomo.environ import (
    Block,
    ConcreteModel,
    Constraint,
    Expression,
    Objective,
    Param,
    RangeSet,
    Set,
    SolverFactory,
    Suffix,
    TransformationFactory,
    Var,
    assert_optimal_termination,
    maximize,
    minimize,
)
from pyomo.environ import units
from pyomo.environ import units as pyunits
from pyomo.environ import value
from pyomo.network import Arc

import idaes.logger as idaeslog
from idaes.core import (
    FlowsheetBlock,
    MaterialBalanceType,
    MomentumBalanceType,
    UnitModelBlock,
    UnitModelCostingBlock,
)
from idaes.core.util.initialization import propagate_state

# other imports
from idaes.core.util.model_statistics import report_statistics

# IDAES imports
from idaes.core.util.scaling import constraint_autoscale_large_jac, set_scaling_factor
from idaes.models.unit_models import (
    EnergySplittingType,
    Mixer,
    MixerInitializer,
    MixingType,
    MomentumMixingType,
    MSContactorInitializer,
)
from idaes.models.unit_models import Separator as Splitter
from idaes.models.unit_models import SeparatorInitializer

import numpy as np

from prommis.nanofiltration.costing.diafiltration_cost_model import (
    DiafiltrationCosting,
    DiafiltrationCostingData,
)
from prommis.nanofiltration.membrane_cascade_flowsheet import utils
from prommis.nanofiltration.membrane_cascade_flowsheet.membrane import Membrane
from prommis.nanofiltration.membrane_cascade_flowsheet.multistart_solve import (
    MultistartSolve,
)
from prommis.nanofiltration.membrane_cascade_flowsheet.precipitator import Precipitator

# Custom imports
from prommis.nanofiltration.membrane_cascade_flowsheet.solute_property import (
    SoluteParameters,
)

# QGESS costing
from prommis.uky.costing.ree_plant_capcost import QGESSCosting


class DiafiltrationModel:
    """
    Multi-stage diafiltration model, built using custom IDAES units.

    Model specifications:
    NS Number of Stages
    NT Number of Tubes

    Parameters:
    solutes
    flux
    sieving coefficient
    feed
    diafiltrate

    Example input:
    solutes=["Li", "Co"],
    flux=0.1,
    sieving_coefficient={"Li": 1.3, "Co": 0.5},
    feed={
        "solvent": 100,  # m^3/hr of water
        "Li": 1.7 * 100,  # kg/hr
        "Co": 17 * 100,  # kg/hr
    },
    diafiltrate={
        "solvent": 30,  # m^3/hr of water
        "Li": 0.1 * 30,  # kg/hr
        "Co": 0.2 * 30,  # kg/hr
    },
    precipitate_yield={
        "permeate": {"Li": 0.81, "Co": 0.05},
        "retentate": {"Li": 0.05, "Co": 0.99},
    },
    precipitate=True,
    solute_obj='Co' (or 'Li')

    """

    def __init__(
        self,
        NS,
        NT,
        solutes,
        flux,
        sieving_coefficient,
        feed,
        diafiltrate,
        precipitate_yield,
        precipitate=True,
        solute_obj="Co",
    ):
        """Store model parameters."""
        self.ns = NS
        self.nt = NT
        self.solutes = solutes
        self.flux = flux
        self.sieving_coefficient = sieving_coefficient
        self.feed = feed
        self.diaf = diafiltrate
        self.precipitate = precipitate
        self.perc_precipitate = precipitate_yield
        self.solute_obj = solute_obj

    def build_flowsheet(self, mixing="tube"):
        """Build the multi-stage diafiltration flowsheet."""
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.properties = SoluteParameters(solutes=self.solutes)
        m.fs.stages = RangeSet(self.ns)
        m.fs.tubes = RangeSet(self.nt)
        m.fs.solutes = Set(initialize=self.solutes)
        self.add_stages(m)
        self.add_mixers(m, mixing=mixing)
        self.add_recycles(m, mixing=mixing)
        self.add_feed(m)
        self.add_diafiltrate(m)
        self.add_isotropic_stage_length(m)
        self.add_objectives(m)
        self.mix_products(m)

        if self.precipitate:
            self.add_precipitators(m)
            self.connect_diafiltrate(m)
            self.precipitate_objectives(m)

        # set LB of all units outside of membranes to 0
        #        for i in m.component_data_objects(Var):
        #            # if i.lb == 1e-8 and "stage" not in i.name:
        #            #     i.setlb(0)
        #            if "LN" not in i.name:
        #                i.setlb(0)
        #            # if 'fraction' in i.name:
        #            #     i.setub(1)

        # # set bounds
        for i in m.component_data_objects(Var, active=True):
            if (
                "flow_vol" in i.name
                or "mass_solute" in i.name
                or "material_transfer_term" in i.name
            ):
                i.setlb(0)
                i.setub(3.5e8)

        # for i in m.fs.component_data_objects(Var):
        #     if "split_fraction" in i.name:
        #         i.setub(1)

        return m

    def build_full_flowsheet(self, mixing, LiLB, CoLB, periods):
        """Build the full flowsheet with costing and multiperiod setup."""
        # m = self.build_flowsheet(mixing=mixing)
        # self.initialize(m, mixing=mixing, precipitate=True)
        # self.unfix_dof(m, mixing=mixing, precipitate=True)
        # m.fs.precipitator['retentate'].volume.unfix()
        # m.fs.precipitator['permeate'].volume.unfix()
        # m.fs.precipitator['retentate'].yields['solvent', 'recycle'].unfix()
        # m.fs.precipitator['permeate'].yields['solvent', 'recycle'].unfix()
        # m.fs.precipitator['retentate'].split_inlet['bypass'].unfix()
        # m.fs.precipitator['permeate'].split_inlet['bypass'].unfix()
        # m.fs.split_diafiltrate.inlet.flow_vol.setub(2000)

        # model initialization
        m = self.build_flowsheet(mixing=mixing)
        self.initialize(m, mixing=mixing, precipitate=self.precipitate)

        self.unfix_dof(m, mixing=mixing, precipitate=self.precipitate)
        m.fs.split_diafiltrate.inlet.flow_vol.setub(3000)
        m.fs.split_diafiltrate.inlet.flow_vol.setlb(1e-6)
        report_statistics(m)

        # import pdb; pdb.set_trace()

        # create single period for initialization
        m_single = self.create_multiperiod(m, 1)
        m_single.R = LiLB
        m_single.Rco = CoLB
        report_statistics(m_single)

        # create multiperiod costing
        m = self.create_multiperiod(m, periods)
        m.R = LiLB
        m.Rco = CoLB
        #        for t in m.period:
        #            for var in m.period[t].fs.costing.component_data_objects(Var):
        #                var.setlb(0)
        report_statistics(m)

        # initialize
        # solve with only one period first
        solver = SolverFactory("multistart_solve")
        solver.mix = mixing
        solver.multiperiod = True
        # solver.max_sense = True
        solver.dsolver = "gams:conopt"

        result = solver.solve(m_single, tee=False)
        # result = solver.solve(m_single, tee=True)
        assert_optimal_termination(result)

        # dt = DiagnosticsToolbox(m)
        # some flows are at their bounds of zero
        # dt.report_numerical_issues()

        # Verify the feed pump operating pressure workaround is valid
        # assume this additional cost is less than half a cent
        if (
            value(m_single.period[1].fs.feed_pump.costing.variable_operating_cost)
            >= 0.005
        ):
            raise ValueError(
                "The variable  operating cost of the feed pump as calculated in the feed"
                "pump costing block is not negligible. This operating cost is already"
                "accounted for via the membrane's pressure drop specific energy consumption."
            )

        # NOTE These percent recoveries are for precipitators
        if self.precipitate:
            m_single.period[1].prec_perc_co.display()
            m_single.period[1].prec_perc_li.display()

        # m.fs.costing.total_annualized_cost.display()

        # Print all relevant flow information
        vals = utils.report_values(m_single.period[1], prec=self.precipitate)
        # utils.visualize_flows(
        #     num_boxes=self.ns, num_sub_boxes=self.ns, conf=mixing, model=vals
        # )

        # copy single period solution
        for var in m_single.component_data_objects(Var):
            m.find_component(var.name).set_value(value(var))

        # for t in m.period:
        #     # assuming that ordering in each model/block is the same...
        #     for var1 in m_single.period[1].component_data_objects(Var):
        #         for var2 in m.period[t].component_data_objects(Var):
        #             var2.set_value(value(var1))

        return m

    def build_cascade_block(self, mixing, LiLB, CoLB, periods):
        """Build the full cascade as a block for use in larger flowsheets."""
        # create full membrane cascade flowsheet
        m = self.build_full_flowsheet(mixing, LiLB, CoLB, periods)

        # move all values to a block
        temp_m = m.clone()
        block = Block()
        block.transfer_attributes_from(temp_m)

        # deactivate objectives
        for obj in block.component_data_objects(Objective):
            obj.deactivate()

        return block

    def add_stages(self, m):
        """Add membrane stages."""
        # add membrane stages
        m.fs.stage = Membrane(
            RangeSet(self.ns),
            number_of_finite_elements=self.nt,
            flux=self.flux,
            sieving_coefficient=self.sieving_coefficient,
            streams={
                "retentate": {
                    "property_package": m.fs.properties,
                    "side_streams": RangeSet(self.nt),
                    "has_energy_balance": False,
                    "has_pressure_balance": False,
                },
                "permeate": {
                    "property_package": m.fs.properties,
                    "has_feed": False,
                    "has_energy_balance": False,
                    "has_pressure_balance": False,
                },
            },
        )

        # fix inlet of first stage to its LB 1e-8 (unused)
        m.fs.stage[1].retentate_inlet_state[0].flow_vol.fix(1e-8)
        for sol in self.solutes:
            m.fs.stage[1].retentate_inlet_state[0].flow_mass_solute[sol].fix(1e-8)

        # add retentate and permeate splitters for each stage
        m.fs.split_retentate = Splitter(
            RangeSet(self.ns),
            outlet_list=["product", "recycle"],
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentTotal,
            momentum_balance_type=MomentumBalanceType.none,
            energy_split_basis=EnergySplittingType.none,
        )

        m.fs.split_permeate = Splitter(
            RangeSet(self.ns),
            outlet_list=["product", "forward"],
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentTotal,
            momentum_balance_type=MomentumBalanceType.none,
            energy_split_basis=EnergySplittingType.none,
        )

        # set up stage connections
        for i in RangeSet(self.ns):
            # connect splitters to each stage
            m.fs.add_component(
                f"connect_retentate_split_{i}",
                Arc(
                    source=m.fs.stage[i].retentate_outlet,
                    destination=m.fs.split_retentate[i].inlet,
                ),
            )
            m.fs.add_component(
                f"connect_permeate_split_{i}",
                Arc(
                    source=m.fs.stage[i].permeate_outlet,
                    destination=m.fs.split_permeate[i].inlet,
                ),
            )

            # connect subsequent stages
            if i != 1:
                m.fs.add_component(
                    f"connect_stages_{i-1}_and_{i}",
                    Arc(
                        source=m.fs.split_permeate[i - 1].forward,
                        destination=m.fs.stage[i].retentate_inlet,
                    ),
                )

        TransformationFactory("network.expand_arcs").apply_to(m)

    def add_mixers(self, m, mixing="tube"):
        """Add side stream mixers."""
        if mixing == "tube":
            m.fs.inlet_mixers = Mixer(
                RangeSet(self.ns),
                RangeSet(self.nt),
                inlet_list=["feed", "diafiltrate", "recycle"],
                property_package=m.fs.properties,
                material_balance_type=MaterialBalanceType.componentTotal,
                energy_mixing_type=MixingType.none,
                momentum_mixing_type=MomentumMixingType.none,
            )

            # connect each mixer to a stage side stream
            for i in RangeSet(self.ns):
                for j in RangeSet(self.nt):
                    m.fs.add_component(
                        f"connect_stage_{i}_inlet_side_stream_{j}",
                        Arc(
                            source=m.fs.inlet_mixers[i, j].outlet,
                            destination=getattr(
                                m.fs.stage[i], f"retentate_side_stream_{j}"
                            ),
                        ),
                    )

                    # fix recycle inlet of last stage mixers to LB (unused)
                    if i == self.ns:
                        m.fs.inlet_mixers[i, j].recycle.flow_vol[0].fix(1e-8)
                        for sol in self.solutes:
                            m.fs.inlet_mixers[i, j].recycle.flow_mass_solute[
                                0, sol
                            ].fix(1e-8)

        elif mixing == "stage":
            m.fs.inlet_mixers = Mixer(
                RangeSet(self.ns),
                inlet_list=["feed", "diafiltrate", "recycle"],
                property_package=m.fs.properties,
                material_balance_type=MaterialBalanceType.componentTotal,
                energy_mixing_type=MixingType.none,
                momentum_mixing_type=MomentumMixingType.none,
            )

            # split the stage mixer into each stage side stream with splitter
            m.fs.splitters = Splitter(
                RangeSet(self.ns),
                num_outlets=self.nt,
                property_package=m.fs.properties,
                material_balance_type=MaterialBalanceType.componentTotal,
                momentum_balance_type=MomentumBalanceType.none,
                energy_split_basis=EnergySplittingType.none,
            )

            # connect each split stream to a stage side stream
            for i in RangeSet(self.ns):
                m.fs.add_component(
                    f"connect_inlet_splitter_{i}",
                    Arc(
                        source=m.fs.inlet_mixers[i].outlet,
                        destination=m.fs.splitters[i].inlet,
                    ),
                )
                # fix recycle inlet of last stage mixers to LB (unused)
                if i == self.ns:
                    m.fs.inlet_mixers[i].recycle.flow_vol[0].fix(1e-8)
                    for sol in self.solutes:
                        m.fs.inlet_mixers[i].recycle.flow_mass_solute[0, sol].fix(1e-8)

                for j in RangeSet(self.nt):
                    m.fs.add_component(
                        f"connect_stage_{i}_inlet_side_stream_{j}",
                        Arc(
                            source=getattr(m.fs.splitters[i], f"outlet_{j}"),
                            destination=getattr(
                                m.fs.stage[i], f"retentate_side_stream_{j}"
                            ),
                        ),
                    )
        else:
            raise NotImplementedError(
                "Diafiltration flowsheet only supports 'stage' and 'tube' "
                "mixing superstructures."
            )

        TransformationFactory("network.expand_arcs").apply_to(m)

    def add_recycles(self, m, mixing="tube"):
        """Add recycle streams."""
        if self.ns > 1:
            if mixing == "tube":
                m.fs.recycle_splitters = Splitter(
                    RangeSet(2, self.ns),
                    num_outlets=self.nt,
                    property_package=m.fs.properties,
                    material_balance_type=MaterialBalanceType.componentTotal,
                    momentum_balance_type=MomentumBalanceType.none,
                    energy_split_basis=EnergySplittingType.none,
                )

                # connect each recycle stream to the previous stage
                for i in RangeSet(2, self.ns):
                    m.fs.add_component(
                        f"connect_recycle_splitter_{i}",
                        Arc(
                            source=m.fs.split_retentate[i].recycle,
                            destination=m.fs.recycle_splitters[i].inlet,
                        ),
                    )
                    for j in RangeSet(self.nt):
                        m.fs.add_component(
                            f"connect_recycle_{i}_split_{j}",
                            Arc(
                                source=getattr(
                                    m.fs.recycle_splitters[i], f"outlet_{j}"
                                ),
                                destination=m.fs.inlet_mixers[i - 1, j].recycle,
                            ),
                        )

            elif mixing == "stage":
                # connect recycle stream directly to previous stage mixer
                for i in RangeSet(2, self.ns):
                    m.fs.add_component(
                        f"connect_recycle_{i}",
                        Arc(
                            source=m.fs.split_retentate[i].recycle,
                            destination=m.fs.inlet_mixers[i - 1].recycle,
                        ),
                    )
            else:
                raise NotImplementedError(
                    "Diafiltration flowsheet only supports 'stage' and 'tube' "
                    "mixing superstructures."
                )

            TransformationFactory("network.expand_arcs").apply_to(m)

    def add_feed(self, m):
        """Add feed streams."""
        m.fs.split_feed = Splitter(
            num_outlets=len(m.fs.inlet_mixers),
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentTotal,
            momentum_balance_type=MomentumBalanceType.none,
            energy_split_basis=EnergySplittingType.none,
        )

        # set feed values
        m.fs.split_feed.inlet.flow_vol[0].fix(self.feed["solvent"])
        for sol in self.solutes:
            m.fs.split_feed.inlet.flow_mass_solute[0, sol].fix(self.feed[sol])

        # connect feeds to inlet mixers
        for i in m.fs.inlet_mixers:
            if type(i) is tuple:
                num = (i[0] - 1) * self.nt + i[1]
            else:
                num = i
            m.fs.add_component(
                f"connect_feed_{num}",
                Arc(
                    source=getattr(m.fs.split_feed, f"outlet_{num}"),
                    destination=m.fs.inlet_mixers[i].feed,
                ),
            )

        TransformationFactory("network.expand_arcs").apply_to(m)

    def add_diafiltrate(self, m):
        """Add diafiltrate streams."""
        m.fs.split_diafiltrate = Splitter(
            num_outlets=len(m.fs.inlet_mixers),
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentTotal,
            momentum_balance_type=MomentumBalanceType.none,
            energy_split_basis=EnergySplittingType.none,
        )

        # set diafiltrate values
        m.fs.split_diafiltrate.inlet.flow_vol[0].fix(self.diaf["solvent"])
        for sol in self.solutes:
            m.fs.split_diafiltrate.inlet.flow_mass_solute[0, sol].fix(self.diaf[sol])

        # connect diafiltrates to inlet mixers
        for i in m.fs.inlet_mixers:
            if type(i) is tuple:
                num = (i[0] - 1) * self.nt + i[1]
            else:
                num = i
            m.fs.add_component(
                f"connect_diafiltrate_{num}",
                Arc(
                    source=getattr(m.fs.split_diafiltrate, f"outlet_{num}"),
                    destination=m.fs.inlet_mixers[i].diafiltrate,
                ),
            )

        TransformationFactory("network.expand_arcs").apply_to(m)

    def add_isotropic_stage_length(self, m):
        """Add isotropic stage length rule."""

        @m.fs.Constraint(RangeSet(2, self.ns))
        def isotropic_rule(b, i):
            return b.stage[1].length == b.stage[i].length

    def add_objectives(self, m):
        """Add recovery objectives."""

        # mass recovery of solutes
        @m.Expression()
        def rec_mass_co(b):
            return sum(
                m.fs.split_retentate[i].product.flow_mass_solute[0, "Co"]
                for i in RangeSet(self.ns)
            )

        @m.Expression()
        def rec_mass_li(b):
            return sum(
                m.fs.split_permeate[i].product.flow_mass_solute[0, "Li"]
                for i in RangeSet(self.ns)
            )

        # percent recovery of solutes
        @m.Expression()
        def rec_perc_co(b):
            return b.rec_mass_co / (
                m.fs.split_feed.mixed_state[0].flow_mass_solute["Co"]
                + m.fs.split_diafiltrate.mixed_state[0].flow_mass_solute["Co"]
            )

        @m.Expression()
        def rec_perc_li(b):
            return b.rec_mass_li / (
                m.fs.split_feed.mixed_state[0].flow_mass_solute["Li"]
                + m.fs.split_diafiltrate.mixed_state[0].flow_mass_solute["Li"]
            )

        # mass recovery objectives
        m.co_obj = Objective(expr=m.rec_mass_co, sense=maximize)

        m.li_obj = Objective(expr=m.rec_mass_li, sense=maximize)

        # select specified objective
        if self.solute_obj == "Co":
            m.li_obj.deactivate()
        if self.solute_obj == "Li":
            m.co_obj.deactivate()

        # percent recovery lower bound constraints
        m.recovery_li = Param(initialize=0.95, mutable=True)
        m.recovery_co = Param(initialize=0.95, mutable=True)

        @m.Constraint()
        def li_lb(b):
            return b.rec_perc_li >= m.recovery_li

        @m.Constraint()
        def co_lb(b):
            return b.rec_perc_co >= m.recovery_co

        # select appropriate lower bound
        if self.solute_obj == "Co":
            m.co_lb.deactivate()
        if self.solute_obj == "Li":
            m.li_lb.deactivate()

        # product stream purities
        @m.Expression()
        def purity_co(b):
            return sum(
                m.fs.split_retentate[i].product.flow_mass_solute[0, "Co"]
                for i in RangeSet(self.ns)
            ) / sum(
                m.fs.split_retentate[i].product.flow_mass_solute[0, j]
                for i in RangeSet(self.ns)
                for j in self.solutes
            )

        @m.Expression()
        def purity_li(b):
            return sum(
                m.fs.split_permeate[i].product.flow_mass_solute[0, "Li"]
                for i in RangeSet(self.ns)
            ) / sum(
                m.fs.split_permeate[i].product.flow_mass_solute[0, j]
                for i in RangeSet(self.ns)
                for j in self.solutes
            )

        m.pure = Param(initialize=0.1, mutable=True)

        @m.Constraint()
        def purity_co_lb(b):
            return sum(
                m.fs.split_retentate[i].product.flow_mass_solute[0, "Co"]
                for i in RangeSet(self.ns)
            ) >= m.pure * sum(
                m.fs.split_retentate[i].product.flow_mass_solute[0, j]
                for i in RangeSet(self.ns)
                for j in self.solutes
            )

        @m.Constraint()
        def purity_li_lb(b):
            return sum(
                m.fs.split_permeate[i].product.flow_mass_solute[0, "Li"]
                for i in RangeSet(self.ns)
            ) >= m.pure * sum(
                m.fs.split_permeate[i].product.flow_mass_solute[0, j]
                for i in RangeSet(self.ns)
                for j in self.solutes
            )

        m.purity_co_lb.deactivate()
        m.purity_li_lb.deactivate()

        # product stream mass impurities
        @m.Expression()
        def impurity_retentate(b):
            return sum(
                m.fs.split_retentate[i].product.flow_mass_solute[0, "Li"]
                for i in RangeSet(self.ns)
            )

        @m.Expression()
        def impurity_permeate(b):
            return sum(
                m.fs.split_permeate[i].product.flow_mass_solute[0, "Co"]
                for i in RangeSet(self.ns)
            )

    def mix_products(self, m):
        """Mix process products."""
        m.fs.mix_product_retentate = Mixer(
            num_inlets=self.ns,
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentTotal,
            energy_mixing_type=MixingType.none,
            momentum_mixing_type=MomentumMixingType.none,
        )

        m.fs.mix_product_permeate = Mixer(
            num_inlets=self.ns,
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentTotal,
            energy_mixing_type=MixingType.none,
            momentum_mixing_type=MomentumMixingType.none,
        )
        # connect product streams to product mixer
        for i in RangeSet(self.ns):
            m.fs.add_component(
                f"connect_prod_retentate_{i}",
                Arc(
                    source=m.fs.split_retentate[i].product,
                    destination=getattr(m.fs.mix_product_retentate, f"inlet_{i}"),
                ),
            )
            m.fs.add_component(
                f"connect_prod_permeate_{i}",
                Arc(
                    source=m.fs.split_permeate[i].product,
                    destination=getattr(m.fs.mix_product_permeate, f"inlet_{i}"),
                ),
            )
        TransformationFactory("network.expand_arcs").apply_to(m)

    def add_precipitators(self, m):
        """Add precipitator units."""
        m.fs.precipitator = Precipitator(
            ["retentate", "permeate"],
            outlet_list=["solid", "downstream", "recycle"],
            yields=self.perc_precipitate,
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentTotal,
            momentum_balance_type=MomentumBalanceType.none,
            energy_split_basis=EnergySplittingType.none,
        )

        # connect mixed products
        for prod in ["retentate", "permeate"]:
            m.fs.add_component(
                f"connect_precipitator_{prod}",
                Arc(
                    source=getattr(m.fs, f"mix_product_{prod}").outlet,
                    destination=m.fs.precipitator[prod].inlet,
                ),
            )

        TransformationFactory("network.expand_arcs").apply_to(m)

    def connect_diafiltrate(self, m):
        """Connect precipitator recycle to diafiltrate inlet."""
        # add mixer and splitter
        m.fs.mix_precipitate_recycle = Mixer(
            inlet_list=["retentate", "permeate"],
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentTotal,
            energy_mixing_type=MixingType.none,
            momentum_mixing_type=MomentumMixingType.none,
        )
        m.fs.split_precipitate_recycle = Splitter(
            outlet_list=["waste", "recycle"],
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentTotal,
            momentum_balance_type=MomentumBalanceType.none,
            energy_split_basis=EnergySplittingType.none,
        )

        # connect precipitator outlets to mixer
        for prod in ["retentate", "permeate"]:
            m.fs.add_component(
                f"connect_precipitator_{prod}_mixer",
                Arc(
                    source=m.fs.precipitator[prod].recycle,
                    destination=getattr(m.fs.mix_precipitate_recycle, f"{prod}"),
                ),
            )
        m.fs.connect_precipitate_mix_split = Arc(
            source=m.fs.mix_precipitate_recycle.outlet,
            destination=m.fs.split_precipitate_recycle.inlet,
        )

        # connect to diafiltrate inlet
        m.fs.connect_precipitate_diafiltrate = Arc(
            source=m.fs.split_precipitate_recycle.recycle,
            destination=m.fs.split_diafiltrate.inlet,
        )

        # unfix diafiltrate inlet
        m.fs.split_diafiltrate.inlet.flow_vol[0].unfix()
        for sol in self.solutes:
            m.fs.split_diafiltrate.inlet.flow_mass_solute[0, sol].unfix()

        # This should be the same as the set diafiltrate UB
        m.fs.split_precipitate_recycle.split_fraction[0, "recycle"].fix(
            self.diaf["solvent"] / (self.feed["solvent"] + self.diaf["solvent"])
        )

        TransformationFactory("network.expand_arcs").apply_to(m)

    def precipitate_objectives(self, m):
        """Set up objectives for flowsheet with precipitators."""
        # deactivate objectives, bounds for flowsheet without precipitators
        m.co_obj.deactivate()
        m.li_obj.deactivate()
        m.co_lb.deactivate()
        m.li_lb.deactivate()

        @m.Expression()
        def prec_mass_co(b):
            return m.fs.precipitator["retentate"].solid.flow_mass_solute[0, "Co"]

        @m.Expression()
        def prec_mass_li(b):
            return m.fs.precipitator["permeate"].solid.flow_mass_solute[0, "Li"]

        # percent recovery of solutes
        @m.Expression()
        def prec_perc_co(b):
            return b.prec_mass_co / (
                (m.fs.split_feed.mixed_state[0].flow_mass_solute["Co"])
            )

        @m.Expression()
        def prec_perc_li(b):
            return b.prec_mass_li / (
                (m.fs.split_feed.mixed_state[0].flow_mass_solute["Li"])
            )

        m.prec_co_obj = Objective(expr=m.prec_mass_co, sense=maximize)
        m.prec_li_obj = Objective(expr=m.prec_mass_li, sense=maximize)

        # select specified objective
        if self.solute_obj == "Co":
            m.prec_li_obj.deactivate()
        if self.solute_obj == "Li":
            m.prec_co_obj.deactivate()

        m.prec_li_lb = Constraint(expr=m.prec_perc_li >= m.recovery_li)
        m.prec_co_lb = Constraint(expr=m.prec_perc_co >= m.recovery_co)
        # select appropriate lower bound
        if self.solute_obj == "Co":
            m.prec_co_lb.deactivate()
        if self.solute_obj == "Li":
            m.prec_li_lb.deactivate()

    def initialize_stage_splitters(self, m, stage, mixing="tube"):
        """Initialize splitters of a stage."""
        split_initializer = SeparatorInitializer()
        i = stage
        if i == 1:
            m.fs.split_retentate[i].split_fraction[0, "recycle"].fix(0)
            m.fs.split_permeate[i].split_fraction[0, "product"].fix(0.5)
        elif i == self.ns:
            m.fs.split_retentate[i].split_fraction[0, "product"].fix(0.5)
            m.fs.split_permeate[i].split_fraction[0, "forward"].fix(0)
        else:
            m.fs.split_retentate[i].split_fraction[0, "product"].fix(0.5)
            m.fs.split_permeate[i].split_fraction[0, "product"].fix(0.5)

        split_initializer.initialize(m.fs.split_retentate[i])
        split_initializer.initialize(m.fs.split_permeate[i])

        # propagate recycle if not first stage
        if i != 1:
            if mixing == "tube":
                propagate_state(
                    source=m.fs.split_retentate[i].recycle,
                    destination=m.fs.recycle_splitters[i].inlet,
                )
                for j in RangeSet(self.nt - 1):
                    m.fs.recycle_splitters[i].split_fraction[0, f"outlet_{j}"].fix(
                        1 / self.nt
                    )
                split_initializer.initialize(m.fs.recycle_splitters[i])

                # propagate recycle to the previous stage
                for j in RangeSet(self.nt):
                    m.fs.inlet_mixers[i - 1, j].recycle.flow_vol[0].unfix()
                    for sol in self.solutes:
                        m.fs.inlet_mixers[i - 1, j].recycle.flow_mass_solute[
                            0, sol
                        ].unfix()

                    propagate_state(
                        source=getattr(m.fs.recycle_splitters[i], f"outlet_{j}"),
                        destination=m.fs.inlet_mixers[i - 1, j].recycle,
                    )
            elif mixing == "stage":
                m.fs.inlet_mixers[i - 1].recycle.flow_vol[0].unfix()
                for sol in self.solutes:
                    m.fs.inlet_mixers[i - 1].recycle.flow_mass_solute[0, sol].unfix()
                propagate_state(
                    source=m.fs.split_retentate[i].recycle,
                    destination=m.fs.inlet_mixers[i - 1].recycle,
                )

    def initialize_single_stage(self, m, stage, mixing="tube"):
        """Initialize a single stage."""
        # set up initializers
        stage_initializer = MSContactorInitializer()

        # propagate side stream inlets
        i = stage
        for j in RangeSet(self.nt):
            m.fs.stage[i].retentate_side_stream_state[0, j].flow_vol.unfix()
            for sol in self.solutes:
                m.fs.stage[i].retentate_side_stream_state[0, j].flow_mass_solute[
                    sol
                ].unfix()
            if mixing == "tube":
                propagate_state(
                    source=m.fs.inlet_mixers[i, j].outlet,
                    destination=getattr(m.fs.stage[i], f"retentate_side_stream_{j}"),
                )
            elif mixing == "stage":
                propagate_state(
                    source=getattr(m.fs.splitters[i], f"outlet_{j}"),
                    destination=getattr(m.fs.stage[i], f"retentate_side_stream_{j}"),
                )
            m.fs.stage[i].retentate_side_stream_state[0, j].flow_vol.fix()
            for sol in self.solutes:
                m.fs.stage[i].retentate_side_stream_state[0, j].flow_mass_solute[
                    sol
                ].fix()

            # the mscontactor initializer sets the initial value of the stream
            # to the sum of its inlets. Set material transfer to permeate to a
            # nonzero value to avoid warnings of permeate values being lower
            # than the LB of 1e-8.
            m.fs.stage[i].material_transfer_term[
                0, j, "permeate", "retentate", "solvent"
            ].set_value(1e-4)
            for sol in self.solutes:
                m.fs.stage[i].material_transfer_term[
                    0, j, "permeate", "retentate", sol
                ].set_value(1e-4)
        # propagate retentate inlet if not first stage
        if i != 1:
            propagate_state(
                source=m.fs.split_permeate[i - 1].forward,
                destination=m.fs.stage[i].retentate_inlet,
            )

        # initialize membrane unit and associated product splitters
        stage_initializer.initialize(m.fs.stage[i])

        propagate_state(
            source=m.fs.stage[i].retentate_outlet,
            destination=m.fs.split_retentate[i].inlet,
        )
        propagate_state(
            source=m.fs.stage[i].permeate_outlet,
            destination=m.fs.split_permeate[i].inlet,
        )

        self.initialize_stage_splitters(m, stage, mixing)

    def initialize_precipitators(self, m, precipitate):
        """Initialize precipitators."""
        mixer_initializer = MixerInitializer()
        split_initializer = SeparatorInitializer()

        # initialize precipitator related units
        if precipitate:
            for i in RangeSet(self.ns):
                propagate_state(
                    source=m.fs.split_retentate[i].product,
                    destination=getattr(m.fs.mix_product_retentate, f"inlet_{i}"),
                )
                propagate_state(
                    source=m.fs.split_permeate[i].product,
                    destination=getattr(m.fs.mix_product_permeate, f"inlet_{i}"),
                )
            mixer_initializer.initialize(m.fs.mix_product_retentate)
            mixer_initializer.initialize(m.fs.mix_product_permeate)

            for prod in ["retentate", "permeate"]:
                propagate_state(
                    source=getattr(m.fs, f"mix_product_{prod}").outlet,
                    destination=m.fs.precipitator[prod].inlet,
                )
                split_initializer.initialize(m.fs.precipitator[prod])

                propagate_state(
                    source=m.fs.precipitator[prod].recycle,
                    destination=getattr(m.fs.mix_precipitate_recycle, f"{prod}"),
                )
            mixer_initializer.initialize(m.fs.mix_precipitate_recycle)
            propagate_state(
                source=m.fs.mix_precipitate_recycle.outlet,
                destination=m.fs.split_precipitate_recycle.inlet,
            )
            split_initializer.initialize(m.fs.split_precipitate_recycle)
            propagate_state(
                source=m.fs.split_precipitate_recycle.recycle,
                destination=m.fs.split_diafiltrate.inlet,
            )

    def check_precipitates(self, m, precipitate):
        """Check to see if precipitator exists."""
        if not precipitate:
            if hasattr(m.fs, "precipitator"):
                raise NotImplementedError(
                    "Precipitator was found in model. "
                    "Try setting its initialize option to `True`."
                )

    def initialize_feeds(self, m, mixing):
        """Set inlets and and initialize feed."""
        if mixing == "tube":
            inlets = self.ns * self.nt
        elif mixing == "stage":
            inlets = self.ns
        for i in RangeSet(inlets - 1):
            m.fs.split_feed.split_fraction[0, f"outlet_{i}"].fix(1 / inlets)
            m.fs.split_diafiltrate.split_fraction[0, f"outlet_{i}"].fix(1 / inlets)
        split_initializer = SeparatorInitializer()
        split_initializer.initialize(m.fs.split_feed)

    def initialize(self, m, mixing="tube", precipitate=False, info=True):
        """Initialize all IDAES unit models."""
        # initialize feed and diafiltrate splitters
        # 1. we put a bit of the feed streams into all inlet locations
        # 2. then we use fixed-point iteration to converge recycles

        # loggers
        # turn off IDAES INFO logs
        idaes_logger = logging.getLogger("idaes.init")
        idaes_logger.setLevel(idaeslog.WARNING)

        # add flowsheet logger
        flowsheet_logger = logging.getLogger(__name__)
        flowsheet_logger.setLevel("INFO")
        ch = logging.StreamHandler()
        ch.setLevel(logging.INFO)
        if info:
            flowsheet_logger.addHandler(ch)

        # initialization header
        flowsheet_logger.info("*" * 50)
        flowsheet_logger.info("* Diafiltration Flowsheet Initialization")
        flowsheet_logger.info("*" * 50)

        # Change logger level to avoid flood of initialization INFO

        self.initialize_feeds(m, mixing)
        split_initializer = SeparatorInitializer()

        # outer loop for precipitator initialization
        diaf_old = 0
        diaf_new = 1
        itr = 0
        check_sol = self.solutes[0]
        while not np.isclose(diaf_old, diaf_new) and itr < 100:
            diaf_old = value(
                m.fs.split_diafiltrate.mixed_state[0].flow_mass_solute[check_sol]
            )
            split_initializer.initialize(m.fs.split_diafiltrate)

            # inner loop for membranes initialization
            check_old = 0
            check_new = 1
            iteration = 0
            # check first mixer
            check_loc = m.fs.inlet_mixers.index_set().first()
            while not np.isclose(check_old, check_new) and iteration < 100:
                flowsheet_logger.info(f"  Membranes Iteration: {iteration}")
                # propagate feed and diafiltrate state to mixers
                for i in m.fs.inlet_mixers:
                    if type(i) is tuple:
                        num = (i[0] - 1) * self.nt + i[1]
                    else:
                        num = i
                    propagate_state(
                        source=getattr(m.fs.split_feed, f"outlet_{num}"),
                        destination=m.fs.inlet_mixers[i].feed,
                    )
                    propagate_state(
                        source=getattr(m.fs.split_diafiltrate, f"outlet_{num}"),
                        destination=m.fs.inlet_mixers[i].diafiltrate,
                    )

                    if iteration == 0:
                        # fix recycle streams as 0
                        if m.fs.inlet_mixers[i].recycle.flow_vol[0].value != 1e-8:
                            m.fs.inlet_mixers[i].recycle.flow_vol[0].fix(0)
                            for sol in self.solutes:
                                m.fs.inlet_mixers[i].recycle.flow_mass_solute[
                                    0, sol
                                ].fix(0)
                    else:
                        if i == check_loc:
                            check_old = value(
                                m.fs.inlet_mixers[i].mixed_state[0].flow_vol
                            )

                    mixer_initializer = MixerInitializer()
                    mixer_initializer.initialize(m.fs.inlet_mixers[i])
                    if i == check_loc:
                        check_new = value(m.fs.inlet_mixers[i].mixed_state[0].flow_vol)

                    # propagate state if using stage mixing to the splitter
                    if mixing == "stage":
                        propagate_state(
                            source=m.fs.inlet_mixers[i].outlet,
                            destination=m.fs.splitters[i].inlet,
                        )
                        for j in RangeSet(self.nt - 1):
                            m.fs.splitters[i].split_fraction[0, f"outlet_{j}"].fix(
                                1 / self.nt
                            )
                        split_initializer.initialize(m.fs.splitters[i])

                # initialize stages and relevant splitters
                for i in RangeSet(self.ns):
                    self.initialize_single_stage(m, stage=i, mixing=mixing)

                flowsheet_logger.info(f"  =>Recycle Error: {check_new - check_old}")
                iteration += 1

            ###############################################################
            # check if precipitators are included
            self.check_precipitates(m, precipitate)

            if not precipitate:
                break

            flowsheet_logger.info(f"Precipitator Iteration {itr}")

            self.initialize_precipitators(m, precipitate)

            diaf_new = value(
                m.fs.split_diafiltrate.mixed_state[0].flow_mass_solute[check_sol]
            )
            flowsheet_logger.info(f"=>Recycle Error: {diaf_new - diaf_old}\n")
            itr += 1

        # model scaling
        flowsheet_logger.info("***scaling model***")
        self.model_scaling(m)

        # remove logging handler
        if info:
            flowsheet_logger.removeHandler(ch)

    def num_inlets(self, mixing):
        """Find the number of inlets."""
        if mixing == "tube":
            inlets = self.ns * self.nt
        elif mixing == "stage":
            inlets = self.ns
        return inlets

    def unfix_dof(self, m, mixing="tube", precipitate=False):
        """Unfix model DoF."""
        inlets = self.num_inlets(mixing)
        # go through all split feed/diafiltrate streams and unfix them
        for i in RangeSet(inlets - 1):
            m.fs.split_feed.split_fraction[0, f"outlet_{i}"].unfix()
            m.fs.split_diafiltrate.split_fraction[0, f"outlet_{i}"].unfix()

        # Unfix stage recycle inlets
        for i in m.fs.inlet_mixers:
            if m.fs.inlet_mixers[i].recycle.flow_vol[0].value != 1e-8:
                m.fs.inlet_mixers[i].recycle.flow_vol[0].unfix()
                for sol in self.solutes:
                    m.fs.inlet_mixers[i].recycle.flow_mass_solute[0, sol].unfix()
            if mixing == "stage":
                for j in RangeSet(self.nt - 1):
                    m.fs.splitters[i].split_fraction[0, f"outlet_{j}"].unfix()

        # go through each stage and unfix relevant membrane units and splitters
        for i in RangeSet(self.ns):
            for j in RangeSet(self.nt):
                m.fs.stage[i].retentate_side_stream_state[0, j].flow_vol.unfix()
                for sol in self.solutes:
                    m.fs.stage[i].retentate_side_stream_state[0, j].flow_mass_solute[
                        sol
                    ].unfix()
            m.fs.split_retentate[i].split_fraction[0, "product"].unfix()
            m.fs.split_permeate[i].split_fraction[0, "product"].unfix()

            # unfix recycle splitter
            if i != 1:
                if mixing == "tube":
                    for j in RangeSet(self.nt - 1):
                        m.fs.recycle_splitters[i].split_fraction[
                            0, f"outlet_{j}"
                        ].unfix()

            # unfix stage lengths
            m.fs.stage[i].length.unfix()

        # the recycle and forward stream of respective first/last stages are
        # not used. Fix these to 0.
        m.fs.split_retentate[1].split_fraction[0, "recycle"].fix(0)
        m.fs.split_permeate[self.ns].split_fraction[0, "forward"].fix(0)

        # unfix recycle split fraction and set diafiltrate upper bound
        # the upper bound is set to the saved diafiltrate flow rate
        self.check_precipitates(m, precipitate)
        if precipitate:
            m.fs.split_precipitate_recycle.split_fraction[0, "recycle"].unfix()
            m.fs.split_diafiltrate.inlet.flow_vol.setub(self.diaf["solvent"])
            m.fs.precipitator["retentate"].volume.unfix()
            m.fs.precipitator["permeate"].volume.unfix()
            # m.fs.precipitator["retentate"].yields["solvent", "recycle"].fix(0.6)
            # m.fs.precipitator["permeate"].yields["solvent", "recycle"].fix(0.6)
            for sol in self.solutes:
                m.fs.precipitator["retentate"].yields[sol, "recycle"].fix(0.005)
                m.fs.precipitator["permeate"].yields[sol, "recycle"].fix(0.005)
            m.fs.precipitator["retentate"].split_inlet["bypass"].unfix()
            m.fs.precipitator["permeate"].split_inlet["bypass"].unfix()

    def model_scaling(self, m):
        """Apply model scaling."""
        # scale constraints with water density
        for con in m.component_data_objects(Constraint):
            if m.fs.properties.dens_H2O.name in list(
                i.name for i in identify_components(con.body, [ScalarParam])
            ):
                set_scaling_factor(con, 1 / 1000)

        TransformationFactory("core.scale_model").apply_to(m, rename=False)

    def add_costing(
        self,
        m,
        NS,
        flux,
        feed,
        diaf,
        precipitate,
        atmospheric_pressure,
        operating_pressure,
        simple_costing,
        npv,
        years=15,
    ):
        """
        Adds custom costing block to the flowsheet
        """
        if npv:
            m.fs.costing = QGESSCosting(
                discount_percentage=10,
                plant_lifetime=years,
            )
            # Operation parameters to use later
            hours_per_shift = 8
            shifts_per_day = 3
            operating_days_per_year = 336

            m.fs.annual_operating_hours = Param(
                initialize=hours_per_shift * shifts_per_day * operating_days_per_year,
                mutable=True,
                units=pyunits.hours / pyunits.a,
            )
            m.fs.costing.operating_hours_per_year = Param(
                initialize=m.fs.annual_operating_hours.value,
                mutable=True,
                units=pyunits.hours / pyunits.a,
            )
        else:
            m.fs.costing = DiafiltrationCosting()

        # Create dummy variables to store the UnitModelCostingBlocks
        # These are needed because the sieving coefficient model does not account for pressure
        m.fs.cascade = UnitModelBlock()  # to cost the pressure drop
        m.fs.feed_pump = UnitModelBlock()  # to cost feed pump
        m.fs.diafiltrate_pump = UnitModelBlock()  # to cost diafiltrate pump

        if not simple_costing:
            m.fs.cascade.costing = UnitModelCostingBlock(
                flowsheet_costing_block=m.fs.costing,
                costing_method=DiafiltrationCostingData.cost_membrane_pressure_drop_utility,
                costing_method_arguments={
                    "water_flux": flux * units.m**3 / units.m**2 / units.h,
                    "vol_flow_feed": m.fs.split_feed.mixed_state[0].flow_vol,
                    # * units.m**3
                    # / units.h,  # cascade feed
                    "vol_flow_perm": sum(
                        m.fs.split_permeate[i].product.flow_vol[0] for i in RangeSet(NS)
                    ),  # cascade permeate
                },
            )
            m.fs.feed_pump.costing = UnitModelCostingBlock(
                flowsheet_costing_block=m.fs.costing,
                costing_method=DiafiltrationCostingData.cost_pump,
                costing_method_arguments={
                    "inlet_pressure": atmospheric_pressure * units.kPa,  # 14.7 psia
                    "outlet_pressure": 1e-5  # assume numerically 0 since SEC accounts for feed pump OPEX
                    * units.psi,  # this should make m.fs.feed_pump.costing.variable_operating_cost ~0
                    "inlet_vol_flow": m.fs.split_feed.mixed_state[
                        0
                    ].flow_vol,  # * units.m**3 / units.h,  # feed
                    "simple_costing": simple_costing,
                },
            )
        else:
            m.fs.feed_pump.costing = UnitModelCostingBlock(
                flowsheet_costing_block=m.fs.costing,
                costing_method=DiafiltrationCostingData.cost_pump,
                costing_method_arguments={
                    "inlet_pressure": atmospheric_pressure * units.kPa,  # 14.7 psia
                    "outlet_pressure": operating_pressure * units.psi,
                    "inlet_vol_flow": m.fs.split_feed.mixed_state[
                        0
                    ].flow_vol,  # * units.m**3 / units.h,  # feed
                    "simple_costing": simple_costing,
                },
            )

        m.fs.diafiltrate_pump.costing = UnitModelCostingBlock(
            flowsheet_costing_block=m.fs.costing,
            costing_method=DiafiltrationCostingData.cost_pump,
            costing_method_arguments={
                "inlet_pressure": atmospheric_pressure * units.kPa,  # 14.7 psia
                "outlet_pressure": operating_pressure * units.psi,
                "inlet_vol_flow": m.fs.split_diafiltrate.mixed_state[
                    0
                ].flow_vol,  # * units.m**3 / units.h,  # diafiltrate
                "simple_costing": simple_costing,
            },
        )

        # membrane stage cost blocks
        for n in range(1, NS + 1):
            m.fs.stage[n].costing = UnitModelCostingBlock(
                flowsheet_costing_block=m.fs.costing,
                costing_method=DiafiltrationCostingData.cost_membranes,
                costing_method_arguments={
                    "membrane_length": m.fs.stage[n].length,
                    "membrane_width": m.fs.stage[n].width,
                },
            )

        # precipitator cost blocks
        if precipitate:
            # prices estimated using sources below:
            # ammonium oxalate: https://www.zauba.com/export-ammonium%2Boxalate-hs-code.html
            # oxalic acid: https://businessanalytiq.com/procurementanalytics/index/oxalic-acid-price-index/
            #              https://www.chemanalyst.com/Pricing-data/oxalic-acid-1556
            # cobalt oxalate: https://met3dp.sg/advanced-cobalt-oxalatekey-cutting-edge-technologies/
            # lithium (carbonate) and cobalt: available from various sources like USGS, LME

            # create price parameters
            m.fs.soda_ash_price = Param(
                initialize=0.13, mutable=True, units=units.USD_2021 / units.kg
            )
            m.fs.ammonium_oxalate_price = Param(
                initialize=3.10, mutable=True, units=units.USD_2016 / units.kg
            )
            m.fs.lithium_carbonate_price = Param(
                initialize=10, mutable=True, units=units.USD_2021 / units.kg
            )
            m.fs.cobalt_oxalate_price = Param(
                initialize=40, mutable=True, units=units.USD_2021 / units.kg
            )

            default_market_prices = {
                "Na2CO3": m.fs.soda_ash_price,
                "(NH4)2C2O4": m.fs.ammonium_oxalate_price,
                "Li2CO3": m.fs.lithium_carbonate_price,
                "CoC2O4": m.fs.cobalt_oxalate_price,
            }

            # retentate raw materials
            # assumes 1:1 stoichiometry of (NH4)2C2O4:CoC2O4
            molar_mass_cobalt_oxalate = 0.147  # kg/mol
            molar_mass_ammonium_oxalate = 0.124  # kg/mol
            retentate_raw_materials = {
                "(NH4)2C2O4": m.prec_mass_co
                * molar_mass_ammonium_oxalate
                / molar_mass_cobalt_oxalate,
            }
            m.fs.precipitator["retentate"].costing = UnitModelCostingBlock(
                flowsheet_costing_block=m.fs.costing,
                costing_method=DiafiltrationCostingData.cost_precipitator,
                costing_method_arguments={
                    "precip_volume": m.fs.precipitator["retentate"].volume,
                    "membrane_length": m.fs.precipitator["retentate"].ro_tubes,
                    "membrane_width": 7.9
                    * units.m**2,  # PRO 4040 data sheet active area per tube
                    "material_inlet_rates": retentate_raw_materials,
                    "default_market_prices": default_market_prices,
                    "simple_costing": simple_costing,
                },
            )
            # permeate raw materials
            # assumes 1:1 stoichiometry of Na2CO3:Li2CO3
            molar_mass_lithium_carbonate = 0.0739  # kg/mol
            molar_mass_soda_ash = 0.106  # kg/mol
            permeate_raw_materials = {
                "Na2CO3": m.prec_mass_li
                * molar_mass_soda_ash
                / molar_mass_lithium_carbonate,
            }
            m.fs.precipitator["permeate"].costing = UnitModelCostingBlock(
                flowsheet_costing_block=m.fs.costing,
                costing_method=DiafiltrationCostingData.cost_precipitator,
                costing_method_arguments={
                    "precip_volume": m.fs.precipitator["permeate"].volume,
                    "membrane_length": m.fs.precipitator["permeate"].ro_tubes,
                    "membrane_width": 7.9
                    * units.m**2,  # PRO 4040 data sheet active area per tube
                    "material_inlet_rates": permeate_raw_materials,
                    "default_market_prices": default_market_prices,
                    "simple_costing": simple_costing,
                },
            )

        if npv:
            # Define the recovery rate
            if self.precipitate:
                Li_product = m.prec_mass_li
                Co_product = m.prec_mass_co
            else:
                Li_product = m.rec_mass_li
                Co_product = m.rec_mass_co

            m.fs.recovery_rate_per_year = Expression(
                expr=pyunits.convert(
                    (Li_product + Co_product) * m.fs.annual_operating_hours,
                    to_units=pyunits.kg / pyunits.year,
                )
            )

            m.fs.costing.build_process_costs(
                Lang_factor=2,  # includes installation, material, construction
                labor_types=[],  # labor costs already included in maintenance, admin
                fixed_OM=True,
                variable_OM=True,
                resources=[],  # List of strings of resources.
                rates=[],  # Resource consumption rate.
                prices={},  # Resource prices is not considered.
                recovery_rate_per_year=m.fs.recovery_rate_per_year,
                pure_product_output_rates={
                    # 'Li': m.prec_mass_li,
                    # 'Co': m.prec_mass_co,
                    "Li2CO3": m.prec_mass_li,
                    "CoC2O4": m.prec_mass_co,
                },
                sale_prices=default_market_prices,
                CE_index_year="2021",
                calculate_NPV=True,
            )
        else:
            m.fs.costing.cost_process()

    def add_costing_scaling(self, m, NS, simple_costing):
        """
        Apply scaling factors to certain constraints to improve solver performance

        Args:
            m: Pyomo model
        """
        m.scaling_factor = Suffix(direction=Suffix.EXPORT)

        # Add scaling factors for poorly scaled variables
        m.scaling_factor[m.fs.costing.aggregate_capital_cost] = 1e-5
        m.scaling_factor[m.fs.costing.aggregate_fixed_operating_cost] = 1e-4
        m.scaling_factor[m.fs.costing.aggregate_variable_operating_cost] = 1e-5
        m.scaling_factor[m.fs.costing.total_capital_cost] = 1e-5
        m.scaling_factor[m.fs.costing.total_operating_cost] = 1e-5
        m.scaling_factor[m.fs.costing.maintenance_labor_chemical_operating_cost] = 1e-4
        m.scaling_factor[m.fs.costing.total_annualized_cost] = 1e-5

        for n in range(1, NS + 1):
            m.scaling_factor[m.fs.stage[n].costing.capital_cost] = 1e-5
            m.scaling_factor[m.fs.stage[n].costing.fixed_operating_cost] = 1e-4
            m.scaling_factor[m.fs.stage[n].costing.membrane_area] = 1e-3

        m.scaling_factor[m.fs.feed_pump.costing.capital_cost] = 1e-4
        m.scaling_factor[m.fs.diafiltrate_pump.costing.capital_cost] = 1e-3
        m.scaling_factor[m.fs.diafiltrate_pump.costing.variable_operating_cost] = 1e-3

        if simple_costing:
            m.scaling_factor[m.fs.feed_pump.costing.pump_power_factor_simple] = 1e-2
            m.scaling_factor[m.fs.feed_pump.costing.variable_operating_cost] = 1e-4
            m.scaling_factor[m.fs.diafiltrate_pump.costing.pump_power_factor_simple] = (
                1e-2
            )

        if not simple_costing:
            m.scaling_factor[m.fs.cascade.costing.variable_operating_cost] = 1e-5
            m.scaling_factor[m.fs.cascade.costing.pressure_drop] = 1e-2
            m.scaling_factor[m.fs.feed_pump.costing.variable_operating_cost] = 1e-4
            m.scaling_factor[m.fs.feed_pump.costing.pump_head] = 1e6
            m.scaling_factor[m.fs.feed_pump.costing.pump_power] = 1e2
            m.scaling_factor[m.fs.diafiltrate_pump.costing.pump_head] = 1e-2
            m.scaling_factor[m.fs.diafiltrate_pump.costing.pump_power] = 1e-5

        for prod in ["retentate", "permeate"]:
            m.scaling_factor[m.fs.precipitator[prod].costing.capital_cost] = 1e-5
            if not simple_costing:
                m.scaling_factor[m.fs.precipitator[prod].costing.base_cost_per_unit] = (
                    1e-4
                )

        # Add scaling factors for poorly scaled constraints
        constraint_autoscale_large_jac(m)

    def add_costing_objectives(self, m, npv):
        """
        Method to add cost objective to flowsheet for performing optimization

        Objective choices:
            m.co_obj  # maximize cobalt recovery
            m.li_obj
            m.prec_co_obj # maximize cobalt flow out of precipitator
            m.prec_li_obj
        Constraint choices:
            m.co_lb
            m.li_lb # set a LB on lithium recovery
            m.purity_co_lb
            m.purity_li_lb
            m.prec_co_lb # set a LB on cobalt recovery out of precipitator
            m.prec_li_lb # set a LB on cobalt recovery out of precipitator

        Args:
            m: Pyomo model
        """
        m.co_obj.deactivate()
        m.li_obj.deactivate()
        if self.precipitate:
            m.prec_co_obj.deactivate()
            m.prec_li_obj.deactivate()

        # Deactivate unused constraints.
        m.co_lb.deactivate()
        m.li_lb.deactivate()
        m.purity_co_lb.deactivate()
        m.purity_li_lb.deactivate()
        if self.precipitate:
            m.prec_co_lb.activate()
            m.prec_li_lb.activate()

        if npv:

            def cost_obj(m):
                # return m.fs.costing.total_annualized_cost
                # return m.fs.costing.pv_revenue + m.fs.costing.pv_capital_cost + m.fs.costing.pv_operating_cost
                return m.fs.costing.npv

            sense = maximize
        else:

            def cost_obj(m):
                return m.fs.costing.total_annualized_cost

            sense = minimize

        m.cost_objective = Objective(rule=cost_obj, sense=sense)

    def multiperiod(self, old_m, T, design=[], npv=False):
        """
        Convert a given model into a multi-stage model.

        :param old_m: the original single-stage model
        :T: the number of time periods
        :design: A list of first-stage (design) variables
        :return: model containing T periods each a clone of the original model
        """
        # new model to contain all periods
        m = ConcreteModel()
        m.T = RangeSet(T)  # time periods

        # create indexed blocks for each period
        @m.Block(m.T)
        def period(b, t):
            b.t = Param(initialize=t)

        # deactivate the objectives in old_m
        for obj in list(old_m.component_data_objects(Objective)):
            obj.deactivate()

        # make a clone of old_m and transfer it into each new indexed block
        # design variables are excluded from the deep copy
        for t in m.period:
            # new_block = selective_clone(old_m, design)
            new_block = old_m.clone()

            # add a costing block for corresponding time period

            costing = True
            atmospheric_pressure = 101.325  # ambient pressure, kPa
            operating_pressure = 145  # nanofiltration operating pressure, psi
            simple_costing = False
            npv = npv
            if costing:
                self.add_costing(
                    new_block,
                    NS=self.ns,
                    flux=self.flux,
                    feed=self.feed,
                    diaf=self.diaf,
                    precipitate=self.precipitate,
                    atmospheric_pressure=atmospheric_pressure,
                    operating_pressure=operating_pressure,
                    simple_costing=simple_costing,
                    npv=npv,
                    years=t,
                )

                # no revenue for now...
                new_block.fs.soda_ash_price = 0
                new_block.fs.ammonium_oxalate_price = 0
                new_block.fs.lithium_carbonate_price = 0
                new_block.fs.cobalt_oxalate_price = 0

                self.add_costing_objectives(new_block, npv=npv)

            m.period[t].transfer_attributes_from(new_block)

        # the new objective would have to be specified manually outside
        # of this function.
        return m

    #####################
    # Multiperiod methods
    #####################
    def create_multiperiod(self, m, T, npv=False):
        """Create a multiperiod diafiltration model."""
        mult = self.multiperiod(m, T, npv)
        self.link_cons(mult)
        self.add_multiperiod_objectives(mult, npv)

        return mult

    def link_cons(self, mult):
        """Add constraint linking stage lengths."""

        # add linking rule for first stage design variables
        def link_membrane_rule(m, t):
            if t == mult.T.first():
                return Constraint.Skip
            return (
                mult.period[t].fs.stage[1].length
                == mult.period[t - 1].fs.stage[1].length
            )

        mult.membrane_linking = Constraint(mult.T, rule=link_membrane_rule)

        def link_precipitator_p_rule(m, t):
            if t == mult.T.first():
                return Constraint.Skip
            return (
                mult.period[t].fs.precipitator["permeate"].volume
                == mult.period[t - 1].fs.precipitator["permeate"].volume
            )

        mult.precipitator_p_linking = Constraint(mult.T, rule=link_precipitator_p_rule)

        def link_precipitator_r_rule(m, t):
            if t == mult.T.first():
                return Constraint.Skip
            return (
                mult.period[t].fs.precipitator["retentate"].volume
                == mult.period[t - 1].fs.precipitator["retentate"].volume
            )

        mult.precipitator_r_linking = Constraint(mult.T, rule=link_precipitator_r_rule)

        def link_ro_p_rule(m, t):
            if t == mult.T.first():
                return Constraint.Skip
            return (
                mult.period[t].fs.precipitator["permeate"].yields["solvent", "recycle"]
                == mult.period[t - 1]
                .fs.precipitator["permeate"]
                .yields["solvent", "recycle"]
            )

        mult.precipitator_p_ro_linking = Constraint(mult.T, rule=link_ro_p_rule)

        def link_ro_r_rule(m, t):
            if t == mult.T.first():
                return Constraint.Skip
            return (
                mult.period[t].fs.precipitator["retentate"].yields["solvent", "recycle"]
                == mult.period[t - 1]
                .fs.precipitator["retentate"]
                .yields["solvent", "recycle"]
            )

        mult.precipitator_r_ro_linking = Constraint(mult.T, rule=link_ro_r_rule)

        def link_feed_pump_rule(m, t):
            if t == mult.T.first():
                return Constraint.Skip
            # return mult.period[t].fs.feed_pump.costing.pump_installation_power_simple\
            #     == mult.period[t-1].fs.feed_pump.costing.pump_installation_power_simple
            return (
                mult.period[t].fs.feed_pump.costing.install_inlet_vol_flow
                == mult.period[t - 1].fs.feed_pump.costing.install_inlet_vol_flow
            )

        mult.feed_pump_linking = Constraint(mult.T, rule=link_feed_pump_rule)

        def link_diafiltrate_pump_rule(m, t):
            if t == mult.T.first():
                return Constraint.Skip
            # return mult.period[t].fs.diafiltrate_pump.costing.pump_installation_power_simple\
            #     == mult.period[t-1].fs.diafiltrate_pump.costing.pump_installation_power_simple
            return (
                mult.period[t].fs.diafiltrate_pump.costing.install_inlet_vol_flow
                == mult.period[t - 1].fs.diafiltrate_pump.costing.install_inlet_vol_flow
            )

        mult.diafiltrate_pump_linking = Constraint(
            mult.T, rule=link_diafiltrate_pump_rule
        )

    def add_multiperiod_objectives(self, mult, npv=False):
        """Add Co/Li objective functions."""
        # add multiperiod costing objective
        # mult.costing_obj = Objective(
        #     expr=(1/len(mult.T)*sum(mult.period[t].costing.RR*mult.period[t].costing.C_memb
        #                             + mult.period[t].costing.C_pump_op for t in mult.T)
        #           + mult.period[1].costing.eps*(
        #             sum(mult.period[1].costing.C_prec[i] for i in mult.period[1].precips)
        #             + mult.period[1].costing.C_memb
        #             + mult.period[1].costing.C_pump)
        #         )
        # )

        if npv:
            # overall NPV constraint with cash flows per year
            mult.npv = Var(initialize=mult.period[1].fs.costing.npv)

            @mult.Constraint()
            def multiperiod_npv_constraint(b):
                return b.npv == b.period[1].fs.costing.pv_capital_cost + sum(
                    b.period[t].fs.costing.pv_revenue
                    + b.period[t].fs.costing.pv_loan_interest
                    + b.period[t].fs.costing.pv_operating_cost
                    for t in mult.period
                )

            def npv_obj(m):
                return mult.npv

            mult.cost_objective = Objective(rule=npv_obj, sense=maximize)
        else:
            # overall NPV constraint with cash flows per year
            mult.tac = Var(initialize=mult.period[1].fs.costing.total_annualized_cost)

            @mult.Constraint()
            def multiperiod_tac_constraint(b):
                return b.tac * units.USD_2021 / units.a == b.period[
                    1
                ].fs.costing.total_capital_cost * b.period[
                    1
                ].fs.costing.factor_capital_annualization + sum(
                    b.period[t].fs.costing.total_operating_cost for t in mult.period
                ) / len(
                    mult.period
                )

            def tac_obj(m):
                return mult.tac

            mult.cost_objective = Objective(rule=tac_obj, sense=minimize)

        # deactivate all extraneous objectives
        for t in mult.T:
            mult.period[t].cost_objective.deactivate()

        # deactivate all previous Li lower bounds
        for t in mult.T:
            mult.period[t].co_lb.deactivate()
            mult.period[t].li_lb.deactivate()
            mult.period[t].purity_co_lb.deactivate()
            mult.period[t].purity_li_lb.deactivate()
            if self.precipitate:
                mult.period[t].prec_co_lb.deactivate()
                mult.period[t].prec_li_lb.deactivate()
            # mult.period[t].prec_li_lb.deactivate()
            # mult.period[t].prec_co_lb.deactivate()

        # R lower bound parameter for multiperiod model
        mult.R = Param(initialize=0.7, mutable=True)
        mult.Rco = Param(initialize=0.7, mutable=True)

        # new overall %recovery expression
        if self.precipitate:
            mult.Co_recovery = Expression(
                expr=(
                    sum(mult.period[t].prec_mass_co for t in mult.T)
                    / sum(
                        mult.period[t]
                        .fs.split_feed.mixed_state[0]
                        .flow_mass_solute["Co"]
                        for t in mult.T
                    )
                )
            )

            # new overall % recovery for Li expression
            mult.Li_recovery = Expression(
                expr=(
                    sum(mult.period[t].prec_mass_li for t in mult.T)
                    / sum(
                        mult.period[t]
                        .fs.split_feed.mixed_state[0]
                        .flow_mass_solute["Li"]
                        for t in mult.T
                    )
                )
            )
        else:
            mult.Co_recovery = Expression(
                expr=(
                    sum(mult.period[t].rec_mass_co for t in mult.T)
                    / sum(
                        mult.period[t]
                        .fs.split_feed.mixed_state[0]
                        .flow_mass_solute["Co"]
                        for t in mult.T
                    )
                )
            )

            # new overall % recovery for Li expression
            mult.Li_recovery = Expression(
                expr=(
                    sum(mult.period[t].rec_mass_li for t in mult.T)
                    / sum(
                        mult.period[t]
                        .fs.split_feed.mixed_state[0]
                        .flow_mass_solute["Li"]
                        for t in mult.T
                    )
                )
            )

        # set multiperiod Li lower bound
        mult.li_lb = Constraint(expr=mult.Li_recovery >= mult.R)
        # set multiperiod Co lower bound
        mult.co_lb = Constraint(expr=mult.Co_recovery >= mult.Rco)
