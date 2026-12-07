#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""External carbonation mother-liquor return with stoichiometric chloride conditioning."""

from pyomo.environ import Block, Constraint, Expr_if, Expression, Var, value

from prommis.produced_water.lithium_extraction.process import feeds as records
from prommis.produced_water.lithium_extraction.process import flowsheet
from prommis.produced_water.lithium_extraction.process import (
    retained_references as references,
)
from prommis.produced_water.lithium_extraction.process import (
    strip_and_carbonation as downstream,
)
from prommis.produced_water.lithium_extraction.process import waters as brines

REACTION = "CO3^2- + 2 HCl → CO2 + H2O + 2 Cl^-"


def condition(stream, acid_liquor=None, *, acid=None, caustic=None):
    """Per raw litre. Dissolved carbon is reported as carbonate equivalents."""
    if acid_liquor is not None:
        deficit = 2 * stream["C"] - acid_liquor["H"]
        if acid is None:
            acid = max(0.0, deficit)
            caustic = acid - deficit
        carrier = (1 - flowsheet.hcl_stock_fraction()) / brines.WATER_MOLAR_MASS_KG
        stock_kg = acid * flowsheet.MASS_KG_PER_MOL["HCl31"]
        return {
            "Li": stream["Li"] + acid_liquor["Li"],
            "Na": stream["Na"] + acid_liquor["Na"] + caustic,
            "Cl": stream["Cl"] + acid + acid_liquor["Cl"],
            "H2O": stream["H2O"]
            + acid_liquor["H2O"]
            + stream["C"]
            + caustic
            + carrier * stock_kg,
            "CO2": stream["C"],
            "HCl31_kg": stock_kg,
            "NaOH_mol": caustic,
        }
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


def mix(model, fraction, initial, *, stages_per_nominal_litre=True, return_scrub=False):
    """Compose the mixed nominal feed before attaching the carbonation splitter."""
    if not 0 <= fraction <= 1:
        raise ValueError("Mother-liquor return fraction must lie in [0, 1]")
    fs = model.fs
    fs.mother_liquor_return = loop = Block()
    loop.fraction = Var(bounds=(0.0, 1.0), initialize=fraction)
    loop.fraction.fix()
    purge = initial["mother_purge_mol"] | {
        "Cl": initial["mother_nacl_mol_kg"] * initial["fresh_water_kg"],
        "H2O": initial["fresh_water_kg"] / brines.WATER_MOLAR_MASS_KG,
    }
    loop.returned = Var(
        downstream.LIQUOR,
        bounds=(0.0, None),
        initialize={e: fraction * n for e, n in purge.items()},
    )
    if return_scrub:
        loop.acid_liquor = Var(
            ("Li", "Na", "Cl", "H", "H2O"), bounds=(0.0, None), initialize=0.0
        )
        deficit = 2 * loop.returned["C"] - loop.acid_liquor["H"]
        loop.acid_mol = Var(bounds=(0.0, None), initialize=value(deficit))
        loop.caustic_mol = Var(bounds=(0.0, None), initialize=0.0)
        loop.conditioning_dose = Constraint(
            expr=loop.acid_mol - loop.caustic_mol == deficit
        )
        loop.fresh_acid = Constraint(
            expr=loop.acid_mol == Expr_if(IF=deficit >= 0.0, THEN=deficit, ELSE=0.0)
        )
        pretreated = condition(
            loop.returned,
            loop.acid_liquor,
            acid=loop.acid_mol,
            caustic=loop.caustic_mol,
        )
    else:
        pretreated = condition(loop.returned)
    loop.conditioned = Expression(tuple(pretreated), initialize=pretreated)
    feed = model.case.feeds[0]
    if stages_per_nominal_litre:
        fresh_v = value(fs.washed_feed_l_per_raw_l)
        fs.del_component("washed_feed_l_per_raw_l")
        fs.washed_feed_l_per_raw_l = Expression(
            expr=fresh_v + loop.conditioned["H2O"] * brines.WATER_MOLAR_MASS_KG
        )
        volume = fs.washed_feed_l_per_raw_l
        additions = {
            s: fresh_v * n + (loop.conditioned[e] if e != "H" else 0.0)
            for s, n in feed.items()
            if (e := records.SPECIES_LABELS[s]) in ("Li", "Na", "Cl", "H")
        }
    else:
        volume = 1.0
        additions = {
            s: n + loop.conditioned[e]
            for s, n in feed.items()
            if (e := {"water": "H2O"}.get(s, records.SPECIES_LABELS[s]))
            in ("Li", "Na", "Cl", "H2O")
        }
    loop.mixer = Constraint(
        tuple(additions), rule=lambda _, s: volume * fs.boundary[s] == additions[s]
    )
    for s, amount in additions.items():
        fs.boundary[s].unfix()
        fs.boundary[s].set_value(value(amount) / value(volume))


def split(fs, scrub_return=None, scrub_hcl_mol_l=None):
    loop = fs.mother_liquor_return
    purge = fs.carbonation.splitter.purge_state[0].flow_mol_comp
    loop.split = Constraint(
        downstream.LIQUOR,
        rule=lambda _, e: loop.returned[e] == loop.fraction * purge[e],
    )
    if scrub_return is not None:
        scrub = fs.scrub
        full_scrub = {e: scrub.waste[e] for e in ("Li", "Na")} | {
            "Cl": scrub.acid_mol,
            "H": scrub.acid_mol - sum(scrub.waste.values()),
            "H2O": scrub.acid_mol / (scrub_hcl_mol_l * brines.WATER_MOLAR_MASS_KG),
        }
        wash = getattr(fs, "regeneration_wash", {})
        loop.returned_scrub = Expression(
            tuple(full_scrub),
            initialize={e: scrub_return * n for e, n in full_scrub.items()},
        )
        loop.scrub_waste = Expression(
            tuple(full_scrub),
            initialize={e: (1 - scrub_return) * n for e, n in full_scrub.items()},
        )
        loop.acid_liquor_balance = Constraint(
            tuple(full_scrub),
            rule=lambda b, e: b.acid_liquor[e]
            == b.returned_scrub[e] + (wash[e] if e in wash else 0.0),
        )


def report(fs, *, stoichiometric_scrub=False):
    loop = fs.mother_liquor_return
    f = value(loop.fraction)
    purge = {
        e: value(n)
        for e, n in fs.carbonation.splitter.purge_state[0].flow_mol_comp.items()
    }
    returned = {e: f * n for e, n in purge.items()}
    bleed = {e: n - returned[e] for e, n in purge.items()}
    extra = {}
    liquor = None
    if hasattr(loop, "acid_liquor"):
        scrub = {e: value(n) for e, n in loop.returned_scrub.items()}
        if stoichiometric_scrub:
            # Acid equals demand on this branch, so there is no free proton.
            scrub["H"] = 0.0
        wash = (
            {e: value(fs.regeneration_wash[e]) for e in scrub}
            if hasattr(fs, "regeneration_wash")
            else {}
        )
        liquor = {e: n + wash.get(e, 0.0) for e, n in scrub.items()}
        extra.update(
            scrub_returned_mol_per_raw_l=scrub, wash_returned_mol_per_raw_l=wash
        )
    conditioned = condition(returned, liquor)
    rows = {f"split/{e}": (value(loop.returned[e]), -returned[e]) for e in purge}
    stock_water = (
        conditioned["HCl31_kg"]
        * (1 - flowsheet.hcl_stock_fraction())
        / brines.WATER_MOLAR_MASS_KG
    )
    rows.update(
        {
            "returned charge": (
                returned["Na"],
                returned["Li"],
                -returned["Cl"],
                -2 * returned["C"],
            ),
            "conditioned charge": (
                conditioned["Na"],
                conditioned["Li"],
                -conditioned["Cl"],
            ),
            "carbon": (returned["C"], -conditioned["CO2"]),
            "chloride": (conditioned["Cl"], -returned["Cl"], -2 * returned["C"]),
            "water": (
                conditioned["H2O"],
                -returned["H2O"],
                -returned["C"],
                -stock_water,
            ),
        }
    )
    if liquor is not None:
        rows.update(
            {
                f"acid liquor/{e}": (value(loop.acid_liquor[e]), -n)
                for e, n in liquor.items()
            }
        )
        acid = conditioned["HCl31_kg"] / flowsheet.MASS_KG_PER_MOL["HCl31"]
        caustic = conditioned["NaOH_mol"]
        rows["acid liquor charge"] = (
            liquor["Li"],
            liquor["Na"],
            liquor["H"],
            -liquor["Cl"],
        )
        rows["chloride"] = (conditioned["Cl"], -returned["Cl"], -liquor["Cl"], -acid)
        rows["water"] += (-liquor["H2O"], -caustic)
        for e in ("Li", "Na", "Cl", "H2O", "CO2"):
            rows[f"conditioning/{e}"] = (value(loop.conditioned[e]), -conditioned[e])
        # The NaOH and HCl doses can be zero through cancellation of carbonate and scrub acid.
        demand = 2 * returned["C"]
        rows["conditioning/NaOH_mol"] = (value(loop.conditioned["NaOH_mol"]), -caustic)
        rows["conditioning/HCl"] = (
            value(loop.conditioned["HCl31_kg"]) / flowsheet.MASS_KG_PER_MOL["HCl31"],
            -acid,
        )
        residuals, relative = references.closure_residuals(rows)
        for e, dose in (("NaOH_mol", caustic), ("HCl", acid)):
            key = f"conditioning/{e}"
            relative[key] = references.relative_residual(
                residuals[key], *rows[key], demand, liquor["H"]
            )
    else:
        residuals, relative = references.closure_residuals(rows)
    for s, equation in loop.mixer.items():
        residuals[f"mix/{s}"] = value(equation.body - equation.lower)
    return {
        "return_fraction": f,
        "bleed_fraction": 1 - f,
        "returned_mol_per_raw_l": returned,
        "bleed_mol_per_raw_l": bleed,
        "conditioned": conditioned,
        "residuals_mol_per_raw_l": residuals,
        "relative_residuals": relative,
        "conditioning_reaction": REACTION,
        "volume_basis": "1 kg water/L nominal return volume",
    } | extra


def mixed_feed(model, *, stages_per_nominal_litre=True):
    """Reconstruct the raw-litre physical and model inventories from both inlet streams."""
    fs = model.fs
    fresh = model.case.physical_feed
    if not hasattr(fs, "mother_liquor_return"):
        return fresh
    loop = report(fs)
    conditioned = loop["conditioned"]
    v = value(fs.washed_feed_l_per_raw_l)
    elemental = {
        e: fresh["physical_feed"].get(e, 0.0) + conditioned[e]
        for e in ("Li", "Na", "Cl")
    }
    elemental["water"] = fresh["physical_feed"].get("water", 0.0) + conditioned["H2O"]
    physical = fresh["physical_feed"] | elemental
    projected = {
        records.SPECIES_LABELS[s]: v * value(fs.boundary[s])
        for s in model.case.feeds[0]
    }
    adjustments = {
        e: projected.get(e, 0.0) - physical.get(e, 0.0)
        for e in projected.keys() | physical.keys()
    }
    return (
        fresh
        | {
            "physical_feed": physical,
            "model_feed": projected,
            "model_composition_adjustment": adjustments,
        }
        | ({"washed_feed_l_per_raw_l": v} if stages_per_nominal_litre else {})
    )
