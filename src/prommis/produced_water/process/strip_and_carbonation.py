#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Shared fixed-fraction acid strip and ePC-SAFT carbonation, per raw litre."""

from pyomo.environ import (
    Block,
    Constraint,
    Expression,
    Reference,
    TransformationFactory,
    Var,
    value,
)
from pyomo.network import Arc

from idaes.core import EnergyBalanceType, FlowDirection, MomentumBalanceType
from idaes.core.util.misc import add_object_reference
from idaes.models.unit_models import Flash, Mixer, Separator, Translator
from idaes.models.unit_models.flash import FlashData
from idaes.models.unit_models.mixer import MixingType, MomentumMixingType
from idaes.models.unit_models.separator import EnergySplittingType, SplittingType

from prommis.precipitate.precipitator import Precipitator
from prommis.produced_water.extraction import stage
from prommis.produced_water.process import design as flowsheet
from prommis.produced_water.process import feeds as records
from prommis.produced_water.process import waters as brines
from prommis.produced_water.process.liquor_properties import LIQUOR, liquor_properties
from prommis.solvent_extraction.solvent_extraction import SolventExtraction

# True when the installed IDAES Flash can route each phase to its own outlet.
FLASH = "phase_outlet_map" in FlashData.CONFIG


def connect(fs, assumptions, retained):
    """``fs.concentration`` concentrate → Mixer/reactor/Separator at the ePC-SAFT Li2CO3 equilibrium.

    Concentrate, soda ash and recycled mother liquor enter the reactor; 2 mol Li and 1 mol C
    leave per mol Li2CO3; the purge closes steady-state Li, Na, Cl, C and water. The reactor is
    an IDAES ``Flash`` on ``fs.carbonation_properties`` when the installed IDAES routes each
    phase to its own outlet, else a ``Precipitator`` whose split follows a state of that package.
    """
    from prommis.produced_water.process import carbonation

    water = brines.WATER_MOLAR_MASS_KG
    liquor_properties(fs)
    fs.carbonation_properties = params = carbonation.EpcsaftCarbonationParameterBlock(
        temperature=float(assumptions["carbonation_temperature_k"]),
        fit=carbonation.fit_filename(assumptions),
        nacl_mol_kg=float(retained["mother_nacl_mol_kg"]),
        molar_mass_kg_mol=fs.liquor_properties.config.molar_mass_kg_mol,
    )
    fs.carbonation = Block()
    carbon = fs.carbonation
    carbon.mixer = Mixer(
        property_package=fs.liquor_properties,
        inlet_list=["concentrate", "soda_ash", "recycle", "bleed_return"],
        energy_mixing_type=MixingType.none,
        momentum_mixing_type=MomentumMixingType.none,
    )
    if FLASH:
        carbon.reactor = Flash(
            property_package=params,
            phase_outlet_map={"Liq": "liq_outlet", "Sol": "sol_outlet"},
            energy_balance_type=EnergyBalanceType.none,
            energy_split_basis=EnergySplittingType.none,
            momentum_balance_type=MomentumBalanceType.none,
            has_heat_transfer=False,
            has_pressure_change=False,
        )
        inlet, liquid = carbon.reactor.inlet, carbon.reactor.liq_outlet
        state = carbon.reactor.control_volume.properties_out[0]
        product = carbon.reactor.sol_outlet.flow_mol_comp[0, "C"]
    else:
        carbon.reactor = Precipitator(
            property_package_aqueous=fs.liquor_properties,
            property_package_precipitate=fs.product_properties,
        )
        inlet, liquid = carbon.reactor.aqueous_inlet, carbon.reactor.aqueous_outlet
        carbon.equilibrium = params.build_state_block(
            [0], has_phase_equilibrium=True, defined_state=False
        )
        state = carbon.equilibrium[0]
        charge = carbon.reactor.cv_aqueous.properties_in[0].flow_mol_comp
        mother = carbon.reactor.cv_aqueous.properties_out[0].flow_mol_comp
        carbon.charge = Constraint(
            LIQUOR, rule=lambda _, e: state.flow_mol_comp[e] == charge[e]
        )
        carbon.precipitation = Constraint(
            ("Li", "C"),
            rule=lambda _, e: mother[e] == state.flow_mol_phase_comp["Liq", e],
        )
        product = carbon.reactor.precipitate_state_block[0].flow_mol_comp["Li2CO3"]
    carbon.splitter = Separator(
        property_package=fs.liquor_properties,
        outlet_list=["purge", "recycle"],
        split_basis=SplittingType.totalFlow,
        energy_split_basis=EnergySplittingType.none,
        momentum_balance_type=MomentumBalanceType.none,
    )
    carbon.feed = Arc(source=carbon.mixer.outlet, destination=inlet)
    carbon.mother_liquor = Arc(source=liquid, destination=carbon.splitter.inlet)
    carbon.recycle = Arc(
        source=carbon.splitter.recycle, destination=carbon.mixer.recycle
    )
    carbon.splitter.split_fraction[0, "recycle"].fix(assumptions["mother_recycle"])
    carbon.concentrate_feed = Arc(
        source=fs.concentration.concentrate, destination=carbon.mixer.concentrate
    )
    soda = carbon.mixer.soda_ash_state[0].flow_mol_comp
    for e in ("H2O", "Li", "Cl"):
        soda[e].fix(0.0)
    # Closed unless a finishing bleed is returned here (see ``return_bleed``).
    carbon.mixer.bleed_return_state[0].flow_mol_comp.fix(0.0)
    carbon.soda_ash = Constraint(expr=soda["Na"] == 2 * soda["C"])
    mother = carbon.splitter.mixed_state[0].flow_mol_comp
    carbon.water_kg = Expression(expr=mother["H2O"] * water)
    add_object_reference(carbon, "nacl_mol_kg", state.nacl_mol_kg)
    carbon.nacl_mol_kg.setlb(assumptions["concentrate_li_mol_kg"])
    carbon.solubility_mol_kg = Expression(
        expr=carbonation.FEED_LI2CO3_MOL_KG - state.solid_amount
    )
    # Soda ash holds the reference excess carbonate in the mother liquor.
    carbon.excess_carbonate = Constraint(
        expr=mother["C"]
        == (carbonation.EXCESS_CARBONATE_MOL_KG + carbon.solubility_mol_kg)
        * carbon.water_kg
    )
    carbon.product_mol = Expression(expr=product)
    carbon.carbonate_mol = Expression(expr=soda["C"])
    carbon.mother = Expression(("Li", "Na", "C"), rule=lambda b, e: mother[e])
    carbon.purge = Expression(
        ("Li", "Na", "C"),
        rule=lambda b, e: carbon.splitter.purge_state[0].flow_mol_comp[e],
    )
    TransformationFactory("network.expand_arcs").apply_to(fs)


def seed_equilibrium(fs):
    """Start the carbonation equilibrium at the Engine value for the current flows."""
    carbon = fs.carbonation
    if FLASH:
        cv = carbon.reactor.control_volume
        states = (cv.properties_in[0], cv.properties_out[0])
    else:
        states = (carbon.equilibrium[0],)
    for state in states:
        state.seed_equilibrium()


def initialize(fs, retained, recycle, *, feed_derived=False):
    """Initialize the common recycle loop from its closed-form material balance."""
    carbon, water = fs.carbonation, brines.WATER_MOLAR_MASS_KG
    mother = dict(
        retained["mother_liquor_mol"],
        H2O=retained["reactor_water_kg"] / water,
        Cl=retained["mother_nacl_mol_kg"] * retained["reactor_water_kg"],
    )
    product = retained["product_li2co3_mol"]
    concentrate = {
        e: value(v) for e, v in carbon.mixer.concentrate_state[0].flow_mol_comp.items()
    }
    if feed_derived:
        # Nonvolatile water and chloride leave only through the purge.
        scale = concentrate["Li"] / (2 * product + retained["mother_purge_mol"]["Li"])
        mother = {e: n * scale for e, n in mother.items()}
        for e in ("H2O", "Cl"):
            mother[e] = concentrate[e] / (1 - recycle)
        product *= scale
        carbonate = product + (1 - recycle) * mother["C"] - concentrate["C"]
        mother["Na"] = (concentrate["Na"] + 2 * carbonate) / (1 - recycle)
    else:
        carbonate = product + retained["mother_purge_mol"]["C"] - concentrate["C"]
    soda = {"H2O": 0.0, "Li": 0.0, "Na": 2 * carbonate, "Cl": 0.0, "C": carbonate}
    feed = {e: concentrate[e] + soda[e] + recycle * mother[e] for e in LIQUOR}
    if FLASH:
        cv = carbon.reactor.control_volume
        reactor = [(cv.properties_in, feed), (cv.properties_out, feed)]
    else:
        reactor = [
            (carbon.reactor.cv_aqueous.properties_in, feed),
            (carbon.reactor.cv_aqueous.properties_out, mother),
            (carbon.equilibrium, feed),
        ]
        carbon.reactor.precipitate_state_block[0].flow_mol_comp["Li2CO3"].set_value(
            product
        )
        for e in ("Li", "C"):
            fs.liquor_properties.split[e].set_value(100 * (1 - mother[e] / feed[e]))
    for state, amounts in (
        (carbon.mixer.soda_ash_state, soda),
        (carbon.mixer.mixed_state, feed),
        *reactor,
        (carbon.splitter.mixed_state, mother),
        (carbon.mixer.recycle_state, {e: recycle * n for e, n in mother.items()}),
        (carbon.splitter.recycle_state, {e: recycle * n for e, n in mother.items()}),
        (
            carbon.splitter.purge_state,
            {e: (1 - recycle) * n for e, n in mother.items()},
        ),
    ):
        for e, n in amounts.items():
            state[0].flow_mol_comp[e].set_value(n)
    carbon.splitter.split_fraction[0, "purge"].set_value(1 - recycle)
    seed_equilibrium(fs)


def fixed_fraction_strip(
    fs, name, complexes, ions, charges, released, fractions, spectators=()
):
    """One acid-exchange stage; the chemistry supplies charge and released ligand stoichiometry."""
    if not hasattr(fs, "acid_properties"):
        fs.acid_properties = stage.MolarFlowParameters(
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
        fs.loaded_properties = stage.MolarFlowParameters(
            phase="organic", species=organic
        )
        stoich = {(e, "organic", c): -1.0 for e, c in complexes.items()}
        for e in complexes:
            stoich.update(
                {
                    (e, "aqueous", ions[e]): 1.0,
                    (e, "aqueous", "hydrogen-cation"): -charges[e],
                }
            )
            stoich.update({(e, "organic", s): n for s, n in released[e].items()})
        fs.acid_exchange = stage.ExtentReactions(stoichiometry=stoich)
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


# --- Mother-liquor return ---


def condition(stream):
    """Per raw litre. Dissolved carbon is reported as carbonate equivalents."""
    acid = 2 * stream["C"]
    stock_kg = acid * flowsheet.HCL_MOLAR_MASS_KG / flowsheet.hcl_stock_fraction()
    water = (
        stream["H2O"]
        + stream["C"]
        + (stock_kg - acid * flowsheet.HCL_MOLAR_MASS_KG) / brines.WATER_MOLAR_MASS_KG
    )
    return {
        "H2O": water,
        "Li": stream["Li"],
        "Na": stream["Na"],
        "Cl": stream["Cl"] + acid,
        "CO2": stream["C"],
        "HCl31_kg": stock_kg,
    }


def mix(model, fraction, initial, *, seed_li_scale=None):
    """Return part of the carbonation purge, acidified with HCl, to the raw brine feed.

    The Separator takes the returned fraction, the Translator carries the HCl conditioning from
    liquor to extraction species, and ``fs.feed_mixer`` blends it into the extraction feed.
    The purge-to-Separator Arc is added by ``split`` once carbonation exists.
    """
    if not 0 <= fraction <= 1:
        raise ValueError("Mother-liquor return fraction must lie in [0, 1]")
    fs = model.fs
    liquor_properties(fs)
    fs.mother_liquor_return = loop = Block()
    loop.fraction = Var(bounds=(0.0, 1.0), initialize=fraction)
    loop.fraction.fix()
    loop.splitter = Separator(
        property_package=fs.liquor_properties,
        outlet_list=["returned", "waste"],
        split_basis=SplittingType.totalFlow,
        energy_split_basis=EnergySplittingType.none,
        momentum_balance_type=MomentumBalanceType.none,
    )
    loop.return_fraction = Constraint(
        expr=loop.splitter.split_fraction[0, "returned"] == loop.fraction
    )
    loop.returned = Reference(loop.splitter.returned_state[0].flow_mol_comp)
    loop.conditioner = Translator(
        inlet_property_package=fs.liquor_properties,
        outlet_property_package=fs.aqueous_properties,
    )
    conditioner_in = loop.conditioner.properties_in[0].flow_mol_comp
    conditioner_out = loop.conditioner.properties_out[0].flow_mol_comp
    pretreated = condition(conditioner_in)
    loop.conditioned = Expression(tuple(pretreated), initialize=pretreated)
    # All liquor acidified for the extraction feed, which sizes the conditioning tanks and acid.
    # A finishing bleed returned to extraction adds its share in ``return_bleed``.
    loop.conditioning_load = Expression(
        tuple(pretreated), initialize=lambda _, k: loop.conditioned[k]
    )
    element = _liquor_element(fs)
    loop.conditioner.acidified = Constraint(
        fs.aqueous_properties.component_list,
        rule=lambda _, s: conditioner_out[s]
        == (loop.conditioned[element[s]] if element[s] in LIQUOR else 0),
    )
    fs.feed_mixer = Mixer(
        property_package=fs.aqueous_properties,
        inlet_list=["raw_brine", "conditioned_return", "bleed_return"],
        energy_mixing_type=MixingType.none,
        momentum_mixing_type=MomentumMixingType.none,
    )
    # Closed unless a finishing bleed is returned here (see ``return_bleed``).
    fs.feed_mixer.bleed_return_state[0].flow_mol_comp.fix(0.0)
    add_object_reference(loop, "feed_mixer", fs.feed_mixer)
    loop.returned_liquor = Arc(
        source=loop.splitter.returned, destination=loop.conditioner.inlet
    )
    loop.conditioned_liquor = Arc(
        source=loop.conditioner.outlet, destination=fs.feed_mixer.conditioned_return
    )
    fs.mixed_feed = Arc(
        source=fs.feed_mixer.outlet, destination=fs.extraction.mscontactor.aqueous_inlet
    )

    # Scale the retained purge estimate on the fresh-feed lithium basis.
    purge = initial["mother_purge_mol"] | {
        "Cl": initial["mother_nacl_mol_kg"] * initial["fresh_water_kg"],
        "H2O": initial["fresh_water_kg"] / brines.WATER_MOLAR_MASS_KG,
    }
    if seed_li_scale is not None:
        purge = {e: n * seed_li_scale for e, n in purge.items()}
    splitter = loop.splitter
    splitter.split_fraction[0, "returned"].set_value(fraction)
    splitter.split_fraction[0, "waste"].set_value(1 - fraction)
    for e, n in purge.items():
        splitter.mixed_state[0].flow_mol_comp[e].set_value(n)
        splitter.returned_state[0].flow_mol_comp[e].set_value(fraction * n)
        splitter.waste_state[0].flow_mol_comp[e].set_value((1 - fraction) * n)
        conditioner_in[e].set_value(fraction * n)
    feed = model.case.feeds[0]
    for s in fs.aqueous_properties.component_list:
        returned = value(loop.conditioned[element[s]]) if element[s] in LIQUOR else 0.0
        fs.feed_mixer.raw_brine_state[0].flow_mol_comp[s].fix(feed.get(s, 0.0))
        for state, n in (
            (fs.feed_mixer.conditioned_return_state, returned),
            (loop.conditioner.properties_out, returned),
            (fs.feed_mixer.mixed_state, feed.get(s, 0.0) + returned),
            (
                fs.extraction.mscontactor.aqueous_inlet_state,
                feed.get(s, 0.0) + returned,
            ),
        ):
            state[0].flow_mol_comp[s].set_value(n)
        fs.boundary[s].unfix()


def _liquor_element(fs):
    """Carbonation-liquor element carried by each extraction aqueous species."""
    return {
        s: {"water": "H2O"}.get(s, records.SPECIES_LABELS[s])
        for s in fs.aqueous_properties.component_list
    }


def return_bleed(fs, block, stream, destination):
    """Feed a finishing bleed ``stream`` (per raw litre) to its upstream bleed-return inlet.

    ``destination`` is ``"extraction"``, where the bleed is acidified like the returned mother
    liquor and enters ``fs.feed_mixer.bleed_return``, or ``"carbonation"``, where it enters
    ``fs.carbonation.mixer.bleed_return`` as is. The link constraint is added to ``block``.
    """
    if destination == "extraction":
        loop = fs.mother_liquor_return
        state = fs.feed_mixer.bleed_return_state[0].flow_mol_comp
        conditioned = condition(stream)
        block.conditioned = Expression(tuple(conditioned), initialize=conditioned)
        element = _liquor_element(fs)
        block.bleed_link = Constraint(
            fs.aqueous_properties.component_list,
            rule=lambda _, s: state[s]
            == (block.conditioned[element[s]] if element[s] in LIQUOR else 0),
        )
        for k, load in loop.conditioning_load.items():
            load.set_value(load.expr + block.conditioned[k])
    elif destination == "carbonation":
        state = fs.carbonation.mixer.bleed_return_state[0].flow_mol_comp
        block.bleed_link = Constraint(LIQUOR, rule=lambda _, e: state[e] == stream[e])
    else:
        raise ValueError(f"Unknown finishing bleed destination: {destination!r}")
    state.unfix()


def split(fs):
    """Connect the carbonation purge to the mother-liquor return Separator."""
    loop = fs.mother_liquor_return
    loop.purge = Arc(
        source=fs.carbonation.splitter.purge, destination=loop.splitter.inlet
    )
    TransformationFactory("network.expand_arcs").apply_to(loop)
