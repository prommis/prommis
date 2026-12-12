#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Softening cleanup and MVR concentration of the acid strip liquor, per raw litre.

The strip liquor is softened with stoichiometric NaOH and Na2CO3 (``fs.cleanup.mixer``), all Mg, Ca
and Sr precipitate as Mg(OH)2, CaCO3 and SrCO3 (``fs.cleanup.precipitator``), the cake is washed
(``fs.cleanup.wash``) and filtered (``fs.cleanup.filter``), and the hardness-free filtrate is
translated onto the carbonation liquor basis (``fs.cleanup.translator``) and concentrated to the
target lithium molality by mechanical vapor recompression (``fs.concentration``).
"""

import math

from pyomo.common.collections import ComponentSet
from pyomo.contrib.incidence_analysis import solve_strongly_connected_components
from pyomo.core.expr.visitor import identify_variables
from pyomo.environ import (
    Block,
    Constraint,
    Expr_if,
    Expression,
    Param,
    TransformationFactory,
    value,
)
from pyomo.network import Arc
from pyomo.util.subsystems import TemporarySubsystemManager, create_subsystem_block

from idaes.core import MomentumBalanceType
from idaes.models.unit_models import Mixer, Separator, Translator
from idaes.models.unit_models.mixer import MixingType, MomentumMixingType
from idaes.models.unit_models.separator import EnergySplittingType, SplittingType

from prommis.precipitate.precipitator import Precipitator
from prommis.produced_water.extraction import stage
from prommis.produced_water.process import waters as brines
from prommis.produced_water.process.liquor_properties import (
    CATION_CHARGES,
    LIQUOR,
    MASSES,
    liquor_properties,
)

HARDNESS = ("Mg", "Ca", "Sr")
SPECIES = ("H2O", "Li", "Na", *HARDNESS, "Cl", "C")
SOLIDS = {"Mg(OH)2": "Mg", "CaCO3": "Ca", "SrCO3": "Sr"}


def properties(fs):
    """Softening liquor (with hardness) and hardness sludge property packages."""
    atomic, masses = brines.MOLAR_MASS, MASSES
    fs.cleanup_properties = stage.MolarFlowParameters(
        phase="aqueous",
        species=SPECIES,
        molar_mass_kg_mol={
            "H2O": brines.WATER_MOLAR_MASS_KG,
            **{e: masses[e] for e in SPECIES[1:-1]},
            "C": atomic["C"] / 1000,
        },
    )
    # Percent of each entering species precipitated: all hardness and all softening carbonate.
    fs.cleanup_properties.split = Param(
        SPECIES, initialize=lambda b, e: 100.0 if e in (*HARDNESS, "C") else 0.0
    )
    carbonate = atomic["C"] + 3 * atomic["O"]
    fs.sludge_properties = stage.MolarFlowParameters(
        phase="solid",
        species=tuple(SOLIDS),
        molar_mass_kg_mol={
            "Mg(OH)2": (atomic["Mg"] + 2 * (atomic["O"] + atomic["H"])) / 1000,
            "CaCO3": (atomic["Ca"] + carbonate) / 1000,
            "SrCO3": (atomic["Sr"] + carbonate) / 1000,
        },
    )
    fs.sludge_properties.react = SOLIDS
    fs.sludge_properties.stoich = dict.fromkeys(SOLIDS, 1)


def build(fs, assumptions):
    """Build ``fs.cleanup`` and ``fs.concentration``; the caller supplies the strip liquor inlet."""
    liquor_properties(fs)
    properties(fs)
    water = brines.WATER_MOLAR_MASS_KG
    moisture, washes, target = (
        assumptions[k] for k in ("moisture", "wash_volumes", "concentrate_li_mol_kg")
    )
    fs.cleanup = c = Block()
    c.mixer = Mixer(
        property_package=fs.cleanup_properties,
        inlet_list=["strip_liquor", "reagents"],
        energy_mixing_type=MixingType.none,
        momentum_mixing_type=MomentumMixingType.none,
    )
    c.precipitator = Precipitator(
        property_package_aqueous=fs.cleanup_properties,
        property_package_precipitate=fs.sludge_properties,
    )
    c.wash = Mixer(
        property_package=fs.cleanup_properties,
        inlet_list=["liquor", "wash_water"],
        energy_mixing_type=MixingType.none,
        momentum_mixing_type=MomentumMixingType.none,
    )
    splitter = {
        "split_basis": SplittingType.componentFlow,
        "energy_split_basis": EnergySplittingType.none,
        "momentum_balance_type": MomentumBalanceType.none,
    }
    c.filter = Separator(
        property_package=fs.cleanup_properties,
        outlet_list=["filtrate", "cake"],
        **splitter,
    )
    c.translator = Translator(
        inlet_property_package=fs.cleanup_properties,
        outlet_property_package=fs.liquor_properties,
    )
    fs.concentration = evaporator = Separator(
        property_package=fs.liquor_properties,
        outlet_list=["concentrate", "vapor"],
        **splitter,
    )
    c.feed = Arc(source=c.mixer.outlet, destination=c.precipitator.aqueous_inlet)
    c.slurry_liquor = Arc(
        source=c.precipitator.aqueous_outlet, destination=c.wash.liquor
    )
    c.washed_slurry = Arc(source=c.wash.outlet, destination=c.filter.inlet)
    c.filtrate = Arc(source=c.filter.filtrate, destination=c.translator.inlet)
    c.concentrator_feed = Arc(source=c.translator.outlet, destination=evaporator.inlet)

    strip = c.mixer.strip_liquor_state[0].flow_mol_comp
    c.unconsumed_hcl_mol = Expression(
        expr=strip["Cl"]
        - sum(CATION_CHARGES[e] * strip[e] for e in ("Li", "Na", *HARDNESS))
    )
    c.naoh_mol = Expression(expr=c.unconsumed_hcl_mol + 2 * strip["Mg"])
    c.na2co3_mol = Expression(expr=strip["Ca"] + strip["Sr"])
    # Free acid is neutralized to water; Mg leaves as Mg(OH)2 and Ca/Sr as carbonates.
    dose = {
        "H2O": c.unconsumed_hcl_mol,
        "Na": c.naoh_mol + 2 * c.na2co3_mol,
        "C": c.na2co3_mol,
    }
    c.reagent_dose = Constraint(
        SPECIES,
        rule=lambda b, e: c.mixer.reagents_state[0].flow_mol_comp[e]
        == dose.get(e, 0.0),
    )

    sludge = c.precipitator.precipitate_state_block[0].flow_mol_comp
    solid_mass = fs.sludge_properties.config.molar_mass_kg_mol
    liquor = c.precipitator.cv_aqueous.properties_out[0].flow_mol_comp
    mass = fs.cleanup_properties.config.molar_mass_kg_mol
    c.dry_sludge_kg = Expression(expr=sum(sludge[s] * solid_mass[s] for s in SOLIDS))
    c.wet_sludge_kg = Expression(expr=c.dry_sludge_kg / (1 - moisture))
    c.liquor_kg = Expression(expr=sum(liquor[e] * mass[e] for e in SPECIES))
    # Fully mixed displacement wash of the cake liquor.
    c.held_liquid_kg = Expression(expr=c.dry_sludge_kg * moisture / (1 - moisture))
    c.held_liquor_fraction = Expression(expr=c.held_liquid_kg / c.liquor_kg)
    c.solute_loss_fraction = Expression(expr=c.held_liquor_fraction * math.exp(-washes))
    # Wash and cake liquor at the screening density of 1 kg/L.
    c.wash_water_dose = Constraint(
        SPECIES,
        rule=lambda b, e: c.wash.wash_water_state[0].flow_mol_comp[e]
        == (washes * c.held_liquid_kg / water if e == "H2O" else 0.0),
    )
    c.cake_liquor = Constraint(
        SPECIES,
        rule=lambda b, e: (
            c.filter.cake_state[0].flow_mol_comp[e]
            == c.held_liquor_fraction * liquor[e]
            if e == "H2O"
            else c.filter.split_fraction[0, "cake", e] == c.solute_loss_fraction
        ),
    )
    # Mg, Ca and Sr are fully precipitated, so the filtrate carries none to carbonation.
    c.translation = Constraint(
        LIQUOR,
        rule=lambda b, e: c.translator.properties_out[0].flow_mol_comp[e]
        == c.translator.properties_in[0].flow_mol_comp[e],
    )

    for e in LIQUOR[1:]:
        evaporator.split_fraction[0, "vapor", e].fix(0.0)
    concentrate = evaporator.concentrate_state[0].flow_mol_comp
    # Unbounded split fractions let a negative vapor flow stand for trim water, keeping the balance smooth.
    evaporator.lithium_target = Constraint(
        expr=concentrate["H2O"] == concentrate["Li"] / target / water
    )

    vapor = evaporator.vapor_state[0].flow_mol_comp["H2O"] * water
    post = liquor["H2O"] * water
    cake_water = c.filter.cake_state[0].flow_mol_comp["H2O"] * water
    wash = c.wash.wash_water_state[0].flow_mol_comp["H2O"] * water
    accounts = {
        "concentrate_water_kg": concentrate["H2O"] * water,
        "post_precipitation_water_kg": post,
        "neutralization_reaction_water_kg": c.unconsumed_hcl_mol * water,
        "fresh_wash_water_kg": wash,
        "final_cake_water_kg": cake_water,
        "recovered_wash_water_kg": c.held_liquor_fraction * post + wash - cake_water,
        "combined_filtrate_water_kg": c.filter.filtrate_state[0].flow_mol_comp["H2O"]
        * water,
        "concentrator_vapor_kg": Expr_if(IF=vapor > 0.0, THEN=vapor, ELSE=0.0),
        "concentrator_trim_water_kg": Expr_if(IF=vapor < 0.0, THEN=-vapor, ELSE=0.0),
    }
    c.water = Expression(tuple(accounts), rule=lambda b, k: accounts[k])
    c.liquor = Expression(
        ("Li", "Na", "Cl"),
        rule=lambda b, e: c.filter.filtrate_state[0].flow_mol_comp[e],
    )
    TransformationFactory("network.expand_arcs").apply_to(c)


def initialize_cleanup_and_evaporation(fs):
    """Solve the cleanup and concentration equations in sequence at the current strip liquor."""
    equations = [
        con
        for b in (fs.cleanup, fs.concentration)
        for con in b.component_data_objects(Constraint, active=True)
        if con.equality
    ]
    inlet = ComponentSet(fs.cleanup.mixer.strip_liquor_state[0].flow_mol_comp.values())
    variables = ComponentSet(
        v
        for con in equations
        for v in identify_variables(con.body, include_fixed=False)
        if v not in inlet
    )
    block = create_subsystem_block(equations, list(variables))
    with TemporarySubsystemManager(to_fix=list(block.input_vars.values())):
        solve_strongly_connected_components(block)
    fraction = fs.cleanup.held_liquor_fraction()
    if not 0 <= fraction < 1:
        raise ValueError("Cake liquid exceeds available stage liquor")


def connect_cleanup_and_evaporation(fs, strip_liquor, assumptions):
    """Build the train with its strip liquor inlet tied to ``strip_liquor`` and initialize it."""
    build(fs, assumptions)
    inlet = fs.cleanup.mixer.strip_liquor_state[0].flow_mol_comp
    for e in SPECIES:
        inlet[e].set_value(value(strip_liquor[e]))
    initialize_cleanup_and_evaporation(fs)
    # Added after initialization so the upstream strip variables stay outside the cleanup subsystem.
    fs.cleanup.strip_liquor = Constraint(
        SPECIES, rule=lambda b, e: inlet[e] == strip_liquor[e]
    )
