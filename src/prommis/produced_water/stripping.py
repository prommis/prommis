#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Acid stripping and organic regeneration for the D2EHDTPA/BuPhen cascade."""

from pyomo.common.collections import ComponentSet
from pyomo.contrib.incidence_analysis import solve_strongly_connected_components
from pyomo.environ import (
    Block,
    Constraint,
    Expression,
    Reference,
    SolverFactory,
    TransformationFactory,
    Var,
    value,
)
from pyomo.network import Arc
from pyomo.util.subsystems import TemporarySubsystemManager, create_subsystem_block

from idaes.core import FlowDirection, MomentumBalanceType
from idaes.models.unit_models import Mixer, Separator, Translator
from idaes.models.unit_models.mixer import MixingType, MomentumMixingType
from idaes.models.unit_models.separator import EnergySplittingType, SplittingType

from prommis.produced_water import extraction_reactions as rc
from prommis.produced_water import feeds
from prommis.produced_water.extraction_properties import (
    ExtentReactions,
    MolarFlowParameters,
)
from prommis.solvent_extraction.solvent_extraction import SolventExtraction


def strip_preparation(acid, volume_l):
    """Prepared dilute HCl at the nominal density of 1 kg/L."""
    active = acid * feeds.HCL_MOLAR_MASS_KG
    stock = active / feeds.hcl_stock_fraction()
    dilution = volume_l - stock
    if value(dilution) < 0:
        raise ValueError("HCl stock mass exceeds prepared strip solution mass")
    return {
        "feed_volume_l": volume_l,
        "outlet_volume_l": volume_l,
        "acid_mol": acid,
        "hcl_mol_l": acid / volume_l,
        "active_hcl_kg": active,
        "hcl_stock_kg": stock,
        "stock_water_kg": stock - active,
        "fresh_dilution_water_kg": dilution,
        "strip_liquor_water_kg": dilution + stock - active,
    }


def fixed_fraction_strip(
    fs, name, complexes, ions, charges, released, fractions, spectators=()
):
    """Build one acid-exchange stage using the supplied charges and ligand stoichiometry."""
    if not hasattr(fs, "acid_properties"):
        fs.acid_properties = MolarFlowParameters(
            phase="aqueous",
            species=("hydrogen-cation", *ions.values(), "chloride-anion"),
        )
        organic = tuple(
            dict.fromkeys(
                (
                    *complexes.values(),
                    *(s for r in released.values() for s in r),
                    *spectators,
                )
            )
        )
        fs.loaded_properties = MolarFlowParameters(phase="organic", species=organic)
        stoich = {(e, "organic", c): -1.0 for e, c in complexes.items()}
        for e in complexes:
            stoich.update(
                {
                    (e, "aqueous", ions[e]): 1.0,
                    (e, "aqueous", "hydrogen-cation"): -charges[e],
                }
            )
            stoich.update({(e, "organic", s): n for s, n in released[e].items()})
        fs.acid_exchange = ExtentReactions(stoichiometry=stoich)
    fs.add_component(name, Block())
    b = getattr(fs, name)
    b.unit = SolventExtraction(
        number_of_finite_elements=1,
        heterogeneous_reaction_package=fs.acid_exchange,
        aqueous_stream={"property_package": fs.acid_properties},
        organic_stream={
            "property_package": fs.loaded_properties,
            "flow_direction": FlowDirection.backward,
        },
    )
    unit = b.unit.mscontactor
    for s in ions.values():
        unit.aqueous_inlet_state[0].flow_mol_comp[s].fix(0.0)
    b.fixed_fraction = Constraint(
        tuple(complexes),
        rule=lambda b, e: unit.heterogeneous_reaction_extent[0, 1, e]
        == fractions[e]
        * unit.organic_inlet_state[0].get_material_flow_terms("organic", complexes[e]),
    )
    b.aqueous_out = Reference(unit.aqueous[0, 1].flow_mol_comp)
    b.organic_out = Reference(unit.organic[0, 1].flow_mol_comp)
    return b


def connect_strip(model, case, assumptions, ratio_bounds):
    """Strip the loaded organic and return the residual complexes."""
    fs = model.fs
    n = len(fs.stages)
    org = fs.stage[1].outlet
    complexes = {e: s for e, s in dict(rc.COMPLEX, Na="naa").items() if s in org}
    ions = {e: rc.ION[e][0] for e in complexes}
    charges = {e: rc.ION[e][2] for e in complexes}
    released = {
        e: {
            "ha": rc.MOIETIES["A"][s],
            **({"buphen": rc.MOIETIES["B"][s]} if e == "Li" else {}),
        }
        for e, s in complexes.items()
    }
    fractions = feeds.BASIS["strip_fractions"][case] | assumptions.get(
        "strip_fractions", {}
    )
    if any(not 0 <= f <= 1 for f in fractions.values()):
        raise ValueError("Strip transfer fractions must be between zero and one")
    strip = fixed_fraction_strip(
        fs,
        "strip",
        complexes,
        ions,
        charges,
        released,
        fractions,
        spectators=("diluent",),
    )
    raffinate_loss = getattr(
        fs,
        "raffinate_entrained_organic",
        dict.fromkeys(model.case.chemistry.supports[1], 0.0),
    )
    strip_feed = {
        s: org[s] - (raffinate_loss[s] if n == 1 else 0.0)
        for s in model.case.chemistry.supports[1]
    }
    inlet = strip.unit.mscontactor.organic_inlet_state[0].flow_mol_comp
    strip.loaded = Constraint(
        fs.loaded_properties.component_list,
        rule=lambda b, s: inlet[s] == strip_feed.get(s, 0.0),
    )
    strip.acid_mol = Expression(
        expr=sum(charges[e] * strip_feed[s] for e, s in complexes.items())
    )
    strip.acid = Constraint(
        ("hydrogen-cation", "chloride-anion"),
        rule=lambda b, s: strip.unit.mscontactor.aqueous_inlet_state[0].flow_mol_comp[s]
        == strip.acid_mol,
    )
    strip.metals = Expression(
        tuple(complexes), rule=lambda b, e: strip.aqueous_out[ions[e]]
    )
    # Strip precedes the cleanup expressions, so initialize its linear acid exchange first.
    _solve_subsystem(
        [
            c
            for c in strip.component_data_objects(Constraint, active=True)
            if c.equality
        ],
        [v for v in strip.component_data_objects(Var) if not v.fixed],
    )
    fs.organic_recycle = recycle = Block()
    entrainment = assumptions["entrainment_l_per_l"]
    raffinate_l = entrainment * fs.aqueous_volume
    volume = fs.design.organic_volume - raffinate_l
    recycle.loaded_volume_l = Expression(expr=volume)
    ratio_name = "strip_aqueous_to_organic"
    ratio = assumptions[ratio_name]
    if not 0 < ratio_bounds[0] <= ratio <= ratio_bounds[1]:
        raise ValueError("Initial strip A/O must lie within its positive bounds")
    recycle.strip_aqueous_to_organic = Var(bounds=ratio_bounds, initialize=ratio)
    recycle.strip_aqueous_to_organic.fix()
    ratio = model.case.decisions[ratio_name] = recycle.strip_aqueous_to_organic
    outlet_l = volume * ratio
    recycle.strip_entrained_volume_l = Expression(expr=entrainment * outlet_l)
    strip_l = recycle.strip_entrained_volume_l
    model.case.process_assumptions = assumptions
    prepared = strip_preparation(strip.acid_mol, outlet_l)
    strip.preparation = Expression(tuple(prepared), initialize=prepared)
    strip.dilution_nonnegative = Constraint(
        expr=strip.preparation["fresh_dilution_water_kg"] >= 0.0
    )
    if limit := assumptions.get("strip_hcl_limit_mol_l"):
        strip.acid_strength = Constraint(expr=strip.acid_mol <= limit * outlet_l)
    recycle.entrainment_feasible = Constraint(expr=strip_l <= volume)
    _organic_loop(fs, recycle, strip, tuple(complexes.values()))
    recirculated = [s for e, s in complexes.items() if e != "Na" and fractions[e] < 1]
    _close_organic_loop(fs, recycle, recirculated)


def _organic_loop(fs, recycle, strip, complexes):
    """Separate entrainment, mix in fresh organic and regenerate with NaOH."""
    recycle.splitter = Separator(
        property_package=fs.loaded_properties,
        outlet_list=["returned", "entrained_loss"],
        split_basis=SplittingType.totalFlow,
        energy_split_basis=EnergySplittingType.none,
        momentum_balance_type=MomentumBalanceType.none,
    )
    recycle.entrainment = Constraint(
        expr=recycle.splitter.split_fraction[0, "entrained_loss"]
        * recycle.loaded_volume_l
        == recycle.strip_entrained_volume_l
    )
    recycle.makeup_mixer = Mixer(
        property_package=fs.loaded_properties,
        inlet_list=["returned", "makeup"],
        energy_mixing_type=MixingType.none,
        momentum_mixing_type=MomentumMixingType.none,
    )
    makeup = recycle.makeup_mixer.makeup_state[0].flow_mol_comp
    # Fresh D2EHDTPA enters in acid form with BuPhen and diluent; it carries no metal or sodium.
    for s in complexes:
        makeup[s].fix(0.0)
    recycle.caustic_properties = MolarFlowParameters(
        phase="aqueous",
        species=("sodium-cation", "hydroxide-anion", "water"),
    )
    recycle.saponification = ExtentReactions(
        stoichiometry={
            ("saponification", "organic", "ha"): -1.0,
            ("saponification", "aqueous", "sodium-cation"): -1.0,
            ("saponification", "aqueous", "hydroxide-anion"): -1.0,
            ("saponification", "organic", "naa"): 1.0,
            ("saponification", "aqueous", "water"): 1.0,
        }
    )
    recycle.regeneration = SolventExtraction(
        number_of_finite_elements=1,
        heterogeneous_reaction_package=recycle.saponification,
        aqueous_stream={"property_package": recycle.caustic_properties},
        organic_stream={
            "property_package": fs.loaded_properties,
            "flow_direction": FlowDirection.backward,
        },
    )
    contactor = recycle.regeneration.mscontactor
    extent = contactor.heterogeneous_reaction_extent[0, 1, "saponification"]
    caustic = contactor.aqueous_inlet_state[0]
    caustic.flow_mol_comp["water"].fix(0.0)
    recycle.caustic = Constraint(
        ("sodium-cation", "hydroxide-anion"),
        rule=lambda b, s: caustic.get_material_flow_terms("aqueous", s) == extent,
    )
    # Every acid-form site leaves regeneration as the sodium salt the extraction cascade loads.
    recycle.complete_saponification = Constraint(
        expr=contactor.organic[0, 1].flow_mol_comp["ha"] == 0.0
    )
    recycle.translator = Translator(
        inlet_property_package=fs.loaded_properties,
        outlet_property_package=fs.organic_properties,
    )
    recycle.loaded_organic = Arc(
        source=strip.unit.organic_outlet, destination=recycle.splitter.inlet
    )
    recycle.returned_organic = Arc(
        source=recycle.splitter.returned, destination=recycle.makeup_mixer.returned
    )
    recycle.regeneration_feed = Arc(
        source=recycle.makeup_mixer.outlet,
        destination=recycle.regeneration.organic_inlet,
    )
    recycle.regenerated_organic = Arc(
        source=recycle.regeneration.organic_outlet, destination=recycle.translator.inlet
    )
    recycle.barren_organic = Arc(
        source=recycle.translator.outlet, destination=fs.extraction.organic_inlet
    )
    TransformationFactory("network.expand_arcs").apply_to(recycle)
    # Accounts read by plant duties, costing and the stream table.
    recycle.strip_loss = Reference(
        recycle.splitter.entrained_loss_state[0].flow_mol_comp
    )
    recycle.returned = Reference(recycle.splitter.returned_state[0].flow_mol_comp)
    recycle.regeneration_naoh = Expression(expr=caustic.flow_mol_comp["sodium-cation"])
    recycle.fresh_acid_form_sites = Expression(expr=makeup["ha"])
    recycle.regeneration_water_kg = Expression(
        expr=contactor.aqueous[0, 1].flow_mol_comp["water"] * feeds.WATER_MOLAR_MASS_KG
    )


def _close_organic_loop(fs, recycle, recirculated):
    """Carry the regenerated organic into the extraction inlet and initialize the loop."""
    translated = recycle.translator.properties_in[0].flow_mol_comp
    barren = recycle.translator.properties_out[0].flow_mol_comp
    # Retained complexes and the design-set NaA, BuPhen and diluent inlet close the loop; a metal-free
    # inlet stays a fixed constant at the extraction boundary, so its translated amount is not equated.
    closed = (*fs.design.organic_inlet.keys(), *recirculated)
    for s in recirculated:
        fs.boundary[s].unfix()
    recycle.translator.organic = Constraint(
        closed, rule=lambda b, s: barren[s] == translated[s]
    )
    equations = [
        *recycle.component_data_objects(Constraint, active=True, descend_into=True),
        *fs.design.organic_inlet.values(),
    ]
    variables = [
        *(
            v
            for v in recycle.component_data_objects(Var, descend_into=True)
            if not v.fixed
        ),
        *(fs.boundary[s] for s in closed),
    ]
    _solve_subsystem([c for c in equations if c.equality], variables)


def _solve_subsystem(equations, variables):
    """Solve a square subsystem with its other variables held at their current values."""
    block = create_subsystem_block(equations, list(ComponentSet(variables)))
    with TemporarySubsystemManager(to_fix=list(block.input_vars.values())):
        solve_strongly_connected_components(block, solver=SolverFactory("ipopt"))
