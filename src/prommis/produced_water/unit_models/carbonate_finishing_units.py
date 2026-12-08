#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
r"""
Lithium carbonate finishing unit models
=======================================

Steady-state material balances for the finishing operations of a lithium
carbonate train that do not require a phase-equilibrium calculation:

* :class:`SolidWasher` -- displacement washing of a crystalline solid cake.
* :class:`IonExchangePolisher` -- sodium-form chelating removal of Ca and Mg.
* :class:`SensibleEconomizer` -- liquor-to-liquor sensible heat recovery.
* :class:`SolidDryer` -- dewatering and drying of a solid cake with product grade.

The units use rates and compositions directly, without a property package, so
that they can be connected to equilibrium stages of any kind. All port members
are indexed by flowsheet time. "LCE" is the mass of lithium carbonate.
"""

import pyomo.environ as pyo
from pyomo.common.config import ConfigBlock, ConfigValue, In, ListOf
from pyomo.network import Port

import idaes.logger as idaeslog
from idaes.core import UnitModelBlockData, declare_process_block_class
from idaes.core.solvers import get_solver
from idaes.core.util.exceptions import ConfigurationError, InitializationError

# Molar masses in g/mol. "carbonate" is per mole of charge (half of CO3 2-) and
# "Li2CO3_per_Li" is the mass of Li2CO3 per mole of Li.
MOLAR_MASS = {
    "Na": 22.99,
    "K": 39.098,
    "Cl": 35.453,
    "Ca": 40.078,
    "Mg": 24.305,
    "carbonate": 30.005,
    "Li2CO3_per_Li": 36.945,
}
SALT_IONS = ["Na", "K", "Cl"]
DIVALENTS = ["Ca", "Mg"]


def _mass_fraction(value):
    value = float(value)
    if not 0 <= value < 1:
        raise ValueError(f"Expected a value in [0, 1), got {value}")
    return value


def _fraction(value):
    value = float(value)
    if not 0 <= value <= 1:
        raise ValueError(f"Expected a value in [0, 1], got {value}")
    return value


def _non_negative(value):
    value = float(value)
    if value < 0:
        raise ValueError(f"Expected a non-negative value, got {value}")
    return value


def _steady_state_config():
    config = ConfigBlock()
    config.declare(
        "dynamic",
        ConfigValue(
            domain=In([False]),
            default=False,
            description="Dynamic model flag - must be False",
        ),
    )
    config.declare(
        "has_holdup",
        ConfigValue(
            domain=In([False]),
            default=False,
            description="Holdup construction flag - must be False",
        ),
    )
    return config


def _declare_number(config, name, default, domain, description):
    config.declare(
        name, ConfigValue(default=default, domain=domain, description=description)
    )


def _declare_species(config):
    config.declare(
        "liquor_species",
        ConfigValue(
            domain=ListOf(str),
            description="Names of the species carried by the flash liquor (required)",
        ),
    )


class _FinishingUnitData(UnitModelBlockData):
    """Shared construction and initialization for the finishing units."""

    def _add_param(self, name, units=pyo.units.dimensionless):
        self.add_component(
            name,
            pyo.Param(
                initialize=self.config[name],
                mutable=True,
                units=units,
            ),
        )

    def _add_var(self, name, units, doc, *index, initialize=1.0):
        var = pyo.Var(
            self.flowsheet().time,
            *index,
            initialize=initialize,
            domain=pyo.NonNegativeReals,
            units=units,
            doc=doc,
        )
        self.add_component(name, var)
        return var

    def _species_set(self):
        if not self.config.liquor_species:
            raise ConfigurationError(f"{self.name} requires liquor_species")
        self.species = pyo.Set(initialize=self.config.liquor_species)

    def _inputs(self):
        """Variables held fixed while the unit is initialized."""
        raise NotImplementedError

    def initialize_build(self, outlvl=idaeslog.NOTSET, solver=None, optarg=None):
        """
        Solve the unit at the current values of its inlet and design variables.

        Inequality (product grade) constraints are deactivated during the solve,
        and the fixed and active states are restored afterwards.

        Args:
            outlvl: IDAES logger output level
            solver: name of the solver to use
            optarg: dictionary of solver options

        Returns:
            None
        """
        init_log = idaeslog.getInitLogger(self.name, outlvl, tag="unit")
        solve_log = idaeslog.getSolveLogger(self.name, outlvl, tag="unit")
        to_unfix = [
            data for var in self._inputs() for data in var.values() if not data.fixed
        ]
        inequalities = [
            con
            for con in self.component_data_objects(pyo.Constraint, active=True)
            if not con.equality
        ]
        for data in to_unfix:
            data.fix()
        for con in inequalities:
            con.deactivate()
        try:
            with idaeslog.solver_log(solve_log, idaeslog.DEBUG) as slc:
                results = get_solver(solver, optarg).solve(self, tee=slc.tee)
        finally:
            for data in to_unfix:
                data.unfix()
            for con in inequalities:
                con.activate()
        if not pyo.check_optimal_termination(results):
            raise InitializationError(f"{self.name} failed to initialize")
        init_log.info("Initialization complete.")


@declare_process_block_class("SolidWasher")
class SolidWasherData(_FinishingUnitData):
    """
    Displacement washing of a crystalline solid cake (Aspen Plus ``SWash``).

    Here the solid is crude lithium carbonate washed with hot water. Wash water
    dissolves the solid up to its solubility and displaces a fraction of the
    mother liquor held in the cake. The liquor that remains
    carries Na, K and Cl forward with the washed cake.

    Ports:
        inlet: ``lce_kg_h`` (crude cake) and ``mother_mol_kg`` (Na, K, Cl in the
            entrained mother liquor, mol per kg water)
        outlet: ``lce_kg_h`` (washed cake) and ``impurity_kg_h`` (Na, K, Cl)
    """

    CONFIG = _steady_state_config()
    _declare_number(
        CONFIG, "wash_ratio", 0.25, _non_negative, "kg wash water per kg crude LCE"
    )
    _declare_number(
        CONFIG, "displacement", 0.90, _fraction, "Fraction of mother liquor displaced"
    )
    _declare_number(
        CONFIG,
        "cake_moisture",
        0.105,
        _mass_fraction,
        "Moisture mass fraction of the wet cake",
    )
    _declare_number(
        CONFIG,
        "wash_solubility_g_kg",
        7.83,
        _non_negative,
        "Li2CO3 solubility in the wash water, g per kg water",
    )
    _declare_number(
        CONFIG,
        "cake_load",
        1.0,
        _non_negative,
        "Multiplier on the mother liquor held in the cake",
    )

    def build(self):
        super().build()
        kg_h = pyo.units.kg / pyo.units.hr
        for name in ("wash_ratio", "displacement", "cake_moisture", "cake_load"):
            self._add_param(name)
        self._add_param("wash_solubility_g_kg", pyo.units.g / pyo.units.kg)
        self.ions = pyo.Set(initialize=SALT_IONS)

        crude = self._add_var("crude_lce_kg_h", kg_h, "Crude cake rate")
        mother = self._add_var(
            "mother_mol_kg",
            pyo.units.mol / pyo.units.kg,
            "Mother liquor molality",
            self.ions,
        )
        washed = self._add_var("washed_lce_kg_h", kg_h, "Washed cake rate")
        impurity = self._add_var(
            "impurity_kg_h", kg_h, "Salt carried with the washed cake", self.ions
        )

        @self.Expression(doc="Mother liquor left in the cake, kg water per kg LCE")
        def residual_liquor_fraction(b):
            held = b.cake_moisture / (1 - b.cake_moisture)
            return held * (1 - b.displacement) * b.cake_load

        @self.Expression(self.flowsheet().time, doc="Wash water rate")
        def wash_water_kg_h(b, t):
            return b.wash_ratio * crude[t]

        @self.Constraint(self.flowsheet().time, doc="Lithium carbonate balance")
        def washed_lce_eq(b, t):
            dissolved = pyo.units.convert(
                b.wash_ratio * b.wash_solubility_g_kg, pyo.units.dimensionless
            )
            return washed[t] == crude[t] * (1 - dissolved)

        @self.Expression(self.flowsheet().time, doc="LCE dissolved in the wash water")
        def wash_loss_kg_h(b, t):
            return crude[t] - washed[t]

        @self.Constraint(self.flowsheet().time, self.ions, doc="Salt carryover")
        def impurity_eq(b, t, j):
            molar_mass = MOLAR_MASS[j] * pyo.units.g / pyo.units.mol
            return impurity[t, j] == pyo.units.convert(
                crude[t] * b.residual_liquor_fraction * mother[t, j] * molar_mass, kg_h
            )

        self.inlet = Port(initialize={"lce_kg_h": crude, "mother_mol_kg": mother})
        self.outlet = Port(initialize={"lce_kg_h": washed, "impurity_kg_h": impurity})

    def _inputs(self):
        return [self.crude_lce_kg_h, self.mother_mol_kg]


@declare_process_block_class("IonExchangePolisher")
class IonExchangePolisherData(_FinishingUnitData):
    """
    Sodium-form chelating ion exchange polishing of divalent hardness.

    A fixed fraction of the Ca and Mg load slips through the bed. Each divalent
    ion that is exchanged releases two sodium ions. The monovalent flash liquor
    passes through unchanged; the released sodium is reported separately in
    ``sodium_release_kg_h`` so that the flowsheet can add it to its recycle
    inventory.

    This unit complements ``prommis.ion_exchange``. That model is also
    steady-state, but it predicts removal and sizes the bed from breakthrough
    curves (Clark equation with Freundlich isotherms), and needs a multi-component
    aqueous property package with isotherm, mass transfer and breakthrough data
    for each ion. Use this unit when the removal is a specification and only the
    stoichiometric mass balance is needed.

    Ports:
        inlet, outlet: ``volume_m3`` and ``species_mol`` of the flash liquor
        slip_outlet: ``hardness_kg_h`` (Ca and Mg leaving with the liquor)

    The Ca and Mg load is set through ``hardness_load_kg_h``.
    """

    CONFIG = _steady_state_config()
    _declare_species(CONFIG)
    _declare_number(
        CONFIG,
        "divalent_slip",
        0.01,
        _fraction,
        "Fraction of the Ca and Mg load not removed",
    )

    def build(self):
        super().build()
        kg_h = pyo.units.kg / pyo.units.hr
        self._add_param("divalent_slip")
        self._species_set()
        self.divalents = pyo.Set(initialize=DIVALENTS)

        volume_in = self._add_var("volume_in", pyo.units.m**3, "Inlet liquor volume")
        volume_out = self._add_var("volume_out", pyo.units.m**3, "Outlet liquor volume")
        mol_in = self._add_var(
            "species_mol_in", pyo.units.mol, "Inlet species", self.species
        )
        mol_out = self._add_var(
            "species_mol_out", pyo.units.mol, "Outlet species", self.species
        )
        load = self._add_var(
            "hardness_load_kg_h", kg_h, "Ca and Mg fed to the bed", self.divalents
        )
        slip = self._add_var(
            "hardness_slip_kg_h", kg_h, "Ca and Mg leaving the bed", self.divalents
        )
        sodium = self._add_var("sodium_release_kg_h", kg_h, "Sodium released by resin")

        @self.Constraint(self.flowsheet().time, doc="Liquor volume pass-through")
        def volume_eq(b, t):
            return volume_out[t] == volume_in[t]

        @self.Constraint(self.flowsheet().time, self.species, doc="Liquor pass-through")
        def species_eq(b, t, i):
            return mol_out[t, i] == mol_in[t, i]

        @self.Constraint(self.flowsheet().time, self.divalents, doc="Hardness slip")
        def slip_eq(b, t, j):
            return slip[t, j] == b.divalent_slip * load[t, j]

        @self.Constraint(self.flowsheet().time, doc="Two Na released per divalent ion")
        def sodium_release_eq(b, t):
            return sodium[t] == 2 * (1 - b.divalent_slip) * sum(
                load[t, j] / MOLAR_MASS[j] for j in b.divalents
            ) * (MOLAR_MASS["Na"])

        self.inlet = Port(initialize={"volume_m3": volume_in, "species_mol": mol_in})
        self.outlet = Port(initialize={"volume_m3": volume_out, "species_mol": mol_out})
        self.slip_outlet = Port(initialize={"hardness_kg_h": slip})

    def _inputs(self):
        return [self.volume_in, self.species_mol_in, self.hardness_load_kg_h]


@declare_process_block_class("SensibleEconomizer")
class SensibleEconomizerData(_FinishingUnitData):
    """
    Countercurrent liquor-to-liquor sensible heat recovery.

    Hot decarbonation mother liquor preheats cold polished filtrate. Neither side
    reacts or changes phase. ``effectiveness`` is the fraction of the temperature
    difference between the two inlets removed from the hot side. The cold-side
    outlet temperature and the exchange area depend on the cold circulation rate
    and are not computed here.

    Ports:
        hot_inlet, hot_outlet: ``liquid_m3_h`` and ``conc_mol_l`` of the mother liquor
        cold_inlet, cold_outlet: ``volume_m3`` and ``species_mol`` of the filtrate

    The inlet temperatures are set through ``temperature_hot_in`` and
    ``temperature_cold_in``.
    """

    CONFIG = _steady_state_config()
    _declare_species(CONFIG)
    CONFIG.declare(
        "hot_components",
        ConfigValue(
            domain=ListOf(str),
            default=["Li", "Na", "K", "Cl", "water_equiv", "excess_co2"],
            description="Names of the concentrations carried by the hot liquor",
        ),
    )
    _declare_number(
        CONFIG,
        "volumetric_heat_capacity",
        4.18,
        _non_negative,
        "Liquor heat capacity, MJ per m3 per K",
    )

    def build(self):
        super().build()
        time = self.flowsheet().time
        m3_h = pyo.units.m**3 / pyo.units.hr
        mol_l = pyo.units.mol / pyo.units.L
        kelvin = pyo.units.K
        self._add_param(
            "volumetric_heat_capacity", pyo.units.MJ / pyo.units.m**3 / kelvin
        )
        self._species_set()
        self.hot_components = pyo.Set(initialize=self.config.hot_components)

        self.effectiveness = pyo.Var(
            time, initialize=0.7, bounds=(0.01, 0.97), units=pyo.units.dimensionless
        )
        t_hot = self._add_var(
            "temperature_hot_in", kelvin, "Hot inlet", initialize=363.15
        )
        t_cold = self._add_var(
            "temperature_cold_in", kelvin, "Cold inlet", initialize=293.15
        )
        hot_in = self._add_var("liquid_in", m3_h, "Hot liquor inlet rate")
        hot_out = self._add_var("liquid_out", m3_h, "Hot liquor outlet rate")
        conc_in = self._add_var(
            "conc_in", mol_l, "Hot liquor inlet", self.hot_components
        )
        conc_out = self._add_var(
            "conc_out", mol_l, "Hot liquor outlet", self.hot_components
        )
        volume_in = self._add_var("volume_in", pyo.units.m**3, "Cold inlet volume")
        volume_out = self._add_var("volume_out", pyo.units.m**3, "Cold outlet volume")
        mol_in = self._add_var(
            "species_mol_in", pyo.units.mol, "Cold inlet species", self.species
        )
        mol_out = self._add_var(
            "species_mol_out", pyo.units.mol, "Cold outlet species", self.species
        )

        @self.Constraint(time, doc="Hot liquor volume pass-through")
        def liquid_eq(b, t):
            return hot_out[t] == hot_in[t]

        @self.Constraint(time, self.hot_components, doc="Hot liquor pass-through")
        def conc_eq(b, t, j):
            return conc_out[t, j] == conc_in[t, j]

        @self.Constraint(time, doc="Cold liquor volume pass-through")
        def volume_eq(b, t):
            return volume_out[t] == volume_in[t]

        @self.Constraint(time, self.species, doc="Cold liquor pass-through")
        def species_eq(b, t, i):
            return mol_out[t, i] == mol_in[t, i]

        @self.Expression(time, doc="Hot liquor outlet temperature")
        def temperature_hot_out(b, t):
            return t_hot[t] - b.effectiveness[t] * (t_hot[t] - t_cold[t])

        @self.Expression(time, doc="Sensible heat recovered")
        def heat_duty(b, t):
            return (
                hot_in[t]
                * b.volumetric_heat_capacity
                * (t_hot[t] - b.temperature_hot_out[t])
            )

        @self.Expression(time, doc="Cold-end approach temperature")
        def approach_temperature(b, t):
            return b.temperature_hot_out[t] - t_cold[t]

        @self.Expression(time, doc="Cooling left to bring hot liquor to cold inlet")
        def trim_duty(b, t):
            return hot_in[t] * b.volumetric_heat_capacity * b.approach_temperature[t]

        self.hot_inlet = Port(initialize={"liquid_m3_h": hot_in, "conc_mol_l": conc_in})
        self.hot_outlet = Port(
            initialize={"liquid_m3_h": hot_out, "conc_mol_l": conc_out}
        )
        self.cold_inlet = Port(
            initialize={"volume_m3": volume_in, "species_mol": mol_in}
        )
        self.cold_outlet = Port(
            initialize={"volume_m3": volume_out, "species_mol": mol_out}
        )

    def _inputs(self):
        return [
            self.effectiveness,
            self.temperature_hot_in,
            self.temperature_cold_in,
            self.liquid_in,
            self.conc_in,
            self.volume_in,
            self.species_mol_in,
        ]


@declare_process_block_class("SolidDryer")
class SolidDryerData(_FinishingUnitData):
    """
    Dewatering and drying of a crystalline solid cake with product grade limits
    (Aspen Plus ``CFuge`` followed by ``Dryer``).

    Here the solid is lithium carbonate crystal cake. The wet cake holds mother
    liquor. On drying, the lithium carbonate dissolved
    in that liquor joins the product, and its Na, K and Cl solidify with it. Ca
    and Mg slipping from upstream also report to the solids, and carbonate closes
    the charge balance.

    The product purity and the Na, K and Cl limits (mg per kg Li2CO3) are
    inequality constraints.

    Ports:
        feed: ``crystal_kg_h`` and ``conc_mol_l`` (Li, Na, K, Cl in the entrained
            liquor)
        hardness_inlet: ``hardness_kg_h`` (Ca and Mg)
    """

    CONFIG = _steady_state_config()
    _declare_number(
        CONFIG,
        "cake_moisture",
        0.105,
        _mass_fraction,
        "Moisture mass fraction of the wet cake",
    )
    _declare_number(
        CONFIG, "min_purity", 0.995, _fraction, "Minimum Li2CO3 mass fraction"
    )
    _declare_number(
        CONFIG, "max_Na_mg_kg", 100, _non_negative, "Maximum Na, mg per kg Li2CO3"
    )
    _declare_number(
        CONFIG, "max_K_mg_kg", 50, _non_negative, "Maximum K, mg per kg Li2CO3"
    )
    _declare_number(
        CONFIG, "max_Cl_mg_kg", 200, _non_negative, "Maximum Cl, mg per kg Li2CO3"
    )

    def build(self):
        super().build()
        time = self.flowsheet().time
        kg_h = pyo.units.kg / pyo.units.hr
        g_mol = pyo.units.g / pyo.units.mol
        for name in ("cake_moisture", "min_purity"):
            self._add_param(name)
        for j in SALT_IONS:
            self._add_param(f"max_{j}_mg_kg")
        self.liquor_ions = pyo.Set(initialize=["Li"] + SALT_IONS)
        self.divalents = pyo.Set(initialize=DIVALENTS)
        self.impurities = pyo.Set(initialize=SALT_IONS + DIVALENTS + ["carbonate"])

        crystal = self._add_var("crystal_kg_h", kg_h, "Dry crystal rate")
        conc = self._add_var(
            "conc_mol_l",
            pyo.units.mol / pyo.units.L,
            "Entrained liquor concentration",
            self.liquor_ions,
            initialize=0.1,
        )
        hardness = self._add_var(
            "hardness_kg_h",
            kg_h,
            "Ca and Mg reporting to the solids",
            self.divalents,
            initialize=1e-3,
        )
        product = self._add_var("product_lce_kg_h", kg_h, "Dry Li2CO3 product rate")
        solids = self._add_var(
            "impurity_kg_h",
            kg_h,
            "Impurities in the dry product",
            self.impurities,
            initialize=1e-3,
        )

        @self.Expression(time, doc="Mother liquor entrained in the cake")
        def entrained_liquor_m3_h(b, t):
            water_density = 1000 * pyo.units.kg / pyo.units.m**3
            return (
                crystal[t] * (b.cake_moisture / (1 - b.cake_moisture)) / water_density
            )

        @self.Constraint(time, doc="Lithium carbonate balance")
        def product_eq(b, t):
            dissolved = conc[t, "Li"] * MOLAR_MASS["Li2CO3_per_Li"] * g_mol
            return product[t] == crystal[t] + pyo.units.convert(
                b.entrained_liquor_m3_h[t] * dissolved, kg_h
            )

        @self.Constraint(time, self.impurities, doc="Impurity balances")
        def impurity_eq(b, t, j):
            if j in SALT_IONS:
                return solids[t, j] == pyo.units.convert(
                    b.entrained_liquor_m3_h[t] * conc[t, j] * MOLAR_MASS[j] * g_mol,
                    kg_h,
                )
            if j in DIVALENTS:
                return solids[t, j] == hardness[t, j]
            equivalents = (
                solids[t, "Na"] / MOLAR_MASS["Na"]
                + solids[t, "K"] / MOLAR_MASS["K"]
                + 2 * solids[t, "Ca"] / MOLAR_MASS["Ca"]
                + 2 * solids[t, "Mg"] / MOLAR_MASS["Mg"]
                - solids[t, "Cl"] / MOLAR_MASS["Cl"]
            )
            return solids[t, j] == equivalents * MOLAR_MASS["carbonate"]

        @self.Expression(time, doc="Li2CO3 mass fraction of the dry solids")
        def product_purity(b, t):
            return product[t] / (product[t] + sum(solids[t, j] for j in b.impurities))

        @self.Expression(time, self.impurities, doc="mg impurity per kg dry solids")
        def impurity_ppm(b, t, j):
            return solids[t, j] * 1e6 / (product[t] / b.product_purity[t])

        @self.Expression(time, doc="Water evaporated from the cake")
        def water_evaporated_kg_h(b, t):
            return product[t] * (b.cake_moisture / (1 - b.cake_moisture))

        @self.Constraint(time, doc="Minimum product purity")
        def purity_constraint(b, t):
            return b.product_purity[t] >= b.min_purity

        @self.Constraint(time, SALT_IONS, doc="Impurity limits, mg per kg Li2CO3")
        def grade_constraint(b, t, j):
            return solids[t, j] * 1e6 / product[t] <= b.component(f"max_{j}_mg_kg")

        self.feed = Port(initialize={"crystal_kg_h": crystal, "conc_mol_l": conc})
        self.hardness_inlet = Port(initialize={"hardness_kg_h": hardness})

    def _inputs(self):
        return [self.crystal_kg_h, self.conc_mol_l, self.hardness_kg_h]
