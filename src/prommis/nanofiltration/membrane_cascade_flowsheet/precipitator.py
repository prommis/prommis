#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""
Precipitator unit model.

Modification of the IDAES Separator unit for yield based precipitation.
"""

from pyomo.common.config import ConfigValue

# Pyomo import
from pyomo.environ import Constraint, Param, Var, exp, units

from idaes.core import declare_process_block_class
from idaes.core.util.exceptions import ConfigurationError

# IDAES imports
from idaes.models.unit_models.separator import SeparatorData

__author__ = "Jason Yao"


@declare_process_block_class("Precipitator")
class SplitterData(SeparatorData):
    """Modification of Separator unit for precipitation."""

    CONFIG = SeparatorData.CONFIG()

    CONFIG.declare(
        "yields", ConfigValue(domain=dict, doc="Dictionary of precipitator yields")
    )

    def build(self):
        """
        Build Separator.

        Remove all split fractions and constraints, then add project
        specific constraints.
        """
        super().build()
        self.deactivate_all_cons()
        self._verify_precipitator_inputs()
        self.add_precipitator_constraints()

    def deactivate_all_cons(self):
        """Deactivate all current constraints."""
        for con in self.component_data_objects(Constraint):
            con.deactivate()

    def _verify_precipitator_inputs(self):
        """Check that precipitator inputs are correct."""
        # check outlets
        if not self.config.outlet_list:
            raise ConfigurationError(
                "Precipitator unit must be provided with `outlet_list` arg."
            )
        # if len(self.config.outlet_list) != 2:
        #     raise ConfigurationError(
        #         "Precipitator unit must be provided with two outlets."
        #     )

        # check yields
        sol = [i for i in self.mixed_state.component_list if i != "solvent"]
        if self.index():
            check_yields = self.config.yields[self.index()]
        else:
            check_yields = self.config.yields

        if len(check_yields) != len(sol):
            raise ConfigurationError(
                "Precipitator yields must have same number of solutes as inlet flow."
                f" inlet solutes are: {sol}"
            )

        for i in check_yields:
            if i not in sol:
                raise ConfigurationError(
                    "Precipitator yields must have same solutes as inlet flow."
                    f" inlet solutes are: {sol}"
                )

    def add_precipitator_constraints(self):
        """
        Add Precipitator constraints.
        The precipitator model involves a yield-based, pre-precipitation concentration step
        (e.g., reverse osmosis) that facilitates recycling solvent back into the
        membrane cascade without precipitation reagents.
        This is followed by a yield-based precipitation step.

        1. bypass flow sent directly back to as recycled diafiltrate
        2. yield-based reverse osmosis concentration step
        3. yield-based precipitation step
        """
        # precipitator yield variables
        solutes = self.mixed_state.component_list
        self.yields = Var(solutes, self.outlet_idx, initialize=0, bounds=(0, 1))

        #####
        # Add bypass
        #####
        bypass_flows = ["bypass", "ro"]
        self.split_inlet = Var(bypass_flows, initialize=0, bounds=(0, 1))
        self.split_inlet_flows = Var(solutes, bypass_flows, initialize=0)

        #####
        # add concentration upper bounds
        #####
        @self.Constraint(["Li", "Co"], bypass_flows)
        def conc_limits(b, sol, loc):
            if sol == "Li":
                conc_ub = 20 * units.kg / units.m**3  # kg/m^3
            elif sol == "Co":
                conc_ub = 200 * units.kg / units.m**3  # kg/m^3
            else:
                conc_ub = 200 * units.kg / units.m**3  # generic UB set to 200 kg/m^3
            return (
                conc_ub * b.split_inlet_flows["solvent", loc] * units.m**3 / units.hour
                >= b.split_inlet_flows[sol, loc] * units.kg / units.hour
            )

        # set initial bypass to 0
        self.split_inlet["bypass"].fix(1e-8)

        @self.Constraint(doc="Sum of bypass split frac equation")
        def split_inlet_eqn(b):
            return sum(b.split_inlet[i] for i in bypass_flows) == 1

        @self.Constraint(
            self.flowsheet().time,
            solutes,
            bypass_flows,
            doc="Precipitator outlet equations",
        )
        def bypass_split_eqn(b, t, sol, flows):
            if sol == "solvent":
                return (
                    b.split_inlet[flows] * b.mixed_state[t].flow_vol
                    == b.split_inlet_flows["solvent", flows] * units.m**3 / units.hour
                )
            return (
                b.split_inlet[flows] * b.mixed_state[t].flow_mass_solute[sol]
                == b.split_inlet_flows[sol, flows] * units.kg / units.hour
            )

        #####
        # Reverse osmosis
        #####
        # minimum flow for RO membrane elements
        #
        # assume tubes with .14 recovery
        # (https://www.lenntech.com/Data-sheets/Filmtec-Membrane-Design-Guidlines-L.pdf)
        #
        # assume up to 6 tubes typically used in a stage
        # (https://www.dupont.com/content/dam/water/amer/us/en/water/public/documents/en/RO-NF-FilmTec-Manual-45-D01504-en.pdf)
        self.ro_tubes = Var(initialize=6, bounds=(1, 6))
        self.max_rec_per_tube = Param(initialize=0.14, mutable=True)
        self.min_flow_per_tube = Param(initialize=1.4, mutable=True)

        @self.Constraint(doc="minimum flow for RO membrane element")
        def ro_inlet_solvent_lb(b):
            return self.split_inlet_flows["solvent", "ro"] >= self.min_flow_per_tube / (
                (1 - self.max_rec_per_tube) ** (self.ro_tubes - 1)
            )  # m^3/h

        # solvent recovery constraint
        @self.Constraint(doc="solvent recovery as a function of RO membrane tubes")
        def ro_recycle_yield(b):
            return (
                # log(1 - self.yields["solvent", "recycle"])
                # == log(1-self.max_rec_per_tube)*(self.ro_tubes)
                self.yields["solvent", "recycle"]
                == 1 - (1 - self.max_rec_per_tube) ** (self.ro_tubes)
            )

        # set solute recycle outlet to be 0
        for sol in solutes:
            self.yields[sol, "recycle"].fix(1e-8)

        # fix number of tubes to 1 for initialization
        self.ro_tubes.fix(1)
        self.yields["solvent", "recycle"].unfix()

        #####
        # Product collection
        #####
        # set solvent product outlet to be 0
        self.yields["solvent", "solid"].fix(0)

        # Sum of flows yields is 1
        @self.Constraint(solutes, doc="Sum of yields equation")
        def yields_eqn(b, sol):
            return sum(b.yields[sol, i] for i in self.outlet_idx) == 1

        @self.Constraint(
            self.flowsheet().time,
            self.outlet_idx,
            solutes,
            doc="Precipitator outlet equations",
        )
        def outlet_yield_eqn(b, t, o, sol):
            o_block = getattr(self, o + "_state")
            if sol == "solvent":
                if o == "recycle":
                    return (
                        b.yields[sol, o]
                        * b.split_inlet_flows["solvent", "ro"]
                        * units.m**3
                        / units.hour
                        + b.split_inlet_flows["solvent", "bypass"]
                        * units.m**3
                        / units.hour
                        == o_block[t].flow_vol
                    )
                else:
                    return (
                        b.yields[sol, o]
                        * b.split_inlet_flows["solvent", "ro"]
                        * units.m**3
                        / units.hour
                        == o_block[t].flow_vol
                    )
            if o == "recycle":
                return (
                    b.yields[sol, o]
                    * b.split_inlet_flows[sol, "ro"]
                    * units.kg
                    / units.hour
                    + b.split_inlet_flows[sol, "bypass"] * units.kg / units.hour
                    == o_block[t].flow_mass_solute[sol]
                )
            else:
                return (
                    b.yields[sol, o]
                    * b.split_inlet_flows[sol, "ro"]
                    * units.kg
                    / units.hour
                    == o_block[t].flow_mass_solute[sol]
                )

        # precipitator volume and residence time relations
        self.tau = Var(units=units.hour, initialize=1)
        # initial point 100 m^3
        self.volume = Var(units=units.m**3, bounds=(0, 1000), initialize=100)
        self.volume.fixed = True
        sol = [i for i in self.mixed_state.component_list if i != "solvent"]

        # alpha controls maximum yield of precipitator
        # if precipitator is indexed, access appropriate yield values by index
        if self.index():
            self.alpha = Param(sol, initialize=self.config.yields[self.index()])
        else:
            self.alpha = Param(sol, initialize=self.config.yields)
        self.beta = Param(sol, initialize={s: 4.6 for s in sol}, units=1 / units.hour)

        @self.Constraint(sol)
        def prec_res_time(b, sol):
            return b.yields[sol, "solid"] == b.alpha[sol] * (
                1 - exp(-b.beta[sol] * b.tau)
            )

        @self.Constraint()
        def prec_vol(b):
            return b.volume == b.mixed_state[0].flow_vol * b.tau
