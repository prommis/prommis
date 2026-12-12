#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################

"""unsoftened MS-2 option: strict reactive stages and one-cycle reagent/loss accounts."""

import json
import math
import warnings

from prommis.produced_water.paths import REPO_ROOT
from prommis.produced_water.process import waters

ANALYSIS = REPO_ROOT / "d2ehdtpa_buphen"

BASIS = json.loads((ANALYSIS / "inputs/stage2_basis.json").read_text())

BUPHEN_ORGANIC_AQUEOUS_PARTITION = 1.4e4

HISTORICAL_OCTANOL_FRACTIONS = {
    k: BASIS[k]["vol_fraction"] for k in ("octanol_1", "octanol_2")
}

MOLAR_MASS_KG_MOL = {"BuPhen": 0.29242, "D2EHDTPA": 0.35456, "dodecane": 0.17033484}


ONCE_THROUGH_O_A_MIN = 0.5
CALIBRATED_RANGE = {
    "bounds": {"B": (0.25, 1.0), "S": (0.9, 1.5), "O_A": (0.15, 2.0)},
    "sites_mol_l": (0.020, 0.060),
    "stages": tuple(BASIS["stage_counts"]),
}
PUBLISHED_RECIPE = {"O_A": 1.50, "B": 1.0, "S": 1.20, "strip_aqueous_to_organic": 0.22}
EXPERIMENTAL_SITES_MOL_L = (0.032, 0.050)
TARGET_SITES_MOL_L = 0.040
# The retained carbonate purge contributes about one sixth of the mixed inlet Li.
RECYCLED_LI_FRACTION = 1 / 6


class OutsideDomain(ValueError):
    """A design or feed outside the fixed design domain."""


def internal_organic_recycle_assumed(ratio):
    """Flag an external flow ratio that requires recycle within the contactor."""
    if ratio is None or ratio >= ONCE_THROUGH_O_A_MIN:
        return False
    warnings.warn(
        f"External O/A {ratio:.3g} is below {ONCE_THROUGH_O_A_MIN:g}. "
        "Internal mixer-settler organic recycle is assumed to maintain phase "
        "continuity at a mixer O/A of approximately 1.",
        UserWarning,
        stacklevel=3,
    )
    return True


def _within_bounds(value, bounds):
    low, high = bounds
    # Permit floating-point roundoff when converting between fresh and mixed bases.
    return (
        low <= value <= high
        or math.isclose(value, low, rel_tol=1e-14, abs_tol=0)
        or math.isclose(value, high, rel_tol=1e-14, abs_tol=0)
    )


def site_supply(
    buphen, S, v, stage_count, *, site_basis_li_mol_l=None, design_range=None
):
    """The fixed design domain and site supply, also used by the generic simulation."""
    basis = (
        BASIS["site_basis_li_mol_L"]
        if site_basis_li_mol_l is None
        else site_basis_li_mol_l
    )
    sites = S * basis / v if v > 0 else math.inf
    limits = CALIBRATED_RANGE if design_range is None else design_range
    valid = all(
        _within_bounds(x, limits)
        for x, limits in zip(
            (buphen, S, v, sites),
            (*(limits["bounds"][k] for k in ("B", "S", "O_A")), limits["sites_mol_l"]),
            strict=True,
        )
    )
    if not valid or stage_count not in limits["stages"]:
        raise OutsideDomain(
            f"Outside D2EHDTPA/BuPhen design range: B={buphen}, S={S}, O/A={v}, N={stage_count}, A={sites}"
        )
    return sites


def merge_design_range(baseline, override):
    """Apply a partial explicit range without changing the default controls."""
    override = override or {}
    limits = (
        baseline
        | override
        | {
            "bounds": baseline["bounds"] | override.get("bounds", {}),
        }
    )
    if limits["bounds"].keys() != baseline["bounds"].keys():
        raise ValueError("design_range bounds must use B, S, and O_A")
    ranges = [*limits["bounds"].values(), limits["sites_mol_l"]]
    if "strip_aqueous_to_organic_bounds" in limits:
        ranges.append(limits["strip_aqueous_to_organic_bounds"])
    if any(not (0 < low <= high < math.inf) for low, high in ranges):
        raise ValueError("design_range limits must be positive, finite, and ordered")
    return limits


def operating_limits(design_range):
    """Site-supply envelope in mol Li/L at the extractor and in the fresh brine."""
    low, high = design_range["sites_mol_l"]
    ratio_low, ratio_high = design_range["bounds"]["O_A"]
    supply_low, supply_high = design_range["bounds"]["S"]
    published = PUBLISHED_RECIPE["O_A"] / PUBLISHED_RECIPE["S"]
    inlet = {
        "published": (low * published, high * published),
        "adjustable": (low * ratio_low / supply_high, high * ratio_high / supply_low),
    }
    return {
        recipe: {
            "inlet_mol_l": limits,
            "fresh_mol_l": tuple(n * (1 - RECYCLED_LI_FRACTION) for n in limits),
        }
        for recipe, limits in inlet.items()
    }


def square_recipe(
    fresh_li,
    design_range,
    stages,
    *,
    design_point=None,
    recycled_li_fraction=RECYCLED_LI_FRACTION,
):
    """Select a fixed recipe using the estimated fraction of recycled inlet lithium."""
    inlet = fresh_li / (1 - recycled_li_fraction)
    low, high = operating_limits(design_range)["adjustable"]["inlet_mol_l"]
    if not _within_bounds(inlet, (low, high)):
        mass = 1000 * waters.MOLAR_MASS["Li"]
        raise OutsideDomain(
            f"Estimated extractor inlet lithium is {inlet * mass:.1f} mg/L "
            f"({inlet:.5f} mol/L). The D2EHDTPA/BuPhen window is "
            f"{low * mass:.1f}–{high * mass:.1f} mg/L "
            f"({low:.5f}–{high:.5f} mol/L) at the inlet. "
            f"The lower limit is approximately "
            f"{low * mass * (1 - recycled_li_fraction):.1f} mg/L in fresh feed. "
            "For dilute brine, pre-concentrate the feed, use an alternative DLE "
            "technology, or explicitly set SolventSystem.design_range for exploration."
        )
    recipe = PUBLISHED_RECIPE.copy()

    def validate():
        strip_bounds = design_range.get("strip_aqueous_to_organic_bounds")
        strip_ratio = recipe["strip_aqueous_to_organic"]
        if (
            strip_bounds is not None
            and not strip_bounds[0] <= strip_ratio <= strip_bounds[1]
        ):
            raise OutsideDomain(
                f"Strip A/O {strip_ratio:g} is outside the design range "
                f"[{strip_bounds[0]:g}, {strip_bounds[1]:g}]."
            )
        site_supply(
            recipe["B"],
            recipe["S"],
            recipe["O_A"],
            stages,
            site_basis_li_mol_l=inlet,
            design_range=design_range,
        )

    design_point = design_point or {}
    if unknown := design_point.keys() - recipe.keys():
        raise ValueError(f"Unknown square controls: {sorted(unknown)}")

    bounds = design_range["bounds"]
    if stages not in design_range["stages"]:
        validate()
    if all(lo <= recipe[k] <= hi for k, (lo, hi) in bounds.items()):
        pub_low, pub_high = operating_limits(design_range)["published"]["inlet_mol_l"]
        if _within_bounds(inlet, (pub_low, pub_high)):
            recipe.update(design_point)
            validate()
            return recipe

    def clip(value, bounds):
        return min(max(value, bounds[0]), bounds[1])

    floor, ceiling = design_range["sites_mol_l"]
    recipe["B"] = clip(recipe["B"], bounds["B"])
    supply = clip(recipe["S"], bounds["S"])
    target = clip(TARGET_SITES_MOL_L, (floor, ceiling))
    ratio = clip(supply * inlet / target, bounds["O_A"])
    # Leave up to 5% site-loading headroom when the nominal supply is near the floor.
    if supply * inlet / ratio < 1.05 * floor:
        supply = clip(1.05 * floor * ratio / inlet, (supply, bounds["S"][1]))
    elif supply * inlet / ratio > ceiling:
        supply = clip(ceiling * ratio / inlet, bounds["S"])
    recipe.update(O_A=ratio, S=supply)
    recipe.update(design_point)
    validate()
    return recipe


def separated_losses(
    raffinate,
    strip,
    free_b_concentration,
    entrained,
    *,
    modifier_fractions=HISTORICAL_OCTANOL_FRACTIONS,
    aqueous_volume=1.0,
    buphen_partition=BUPHEN_ORGANIC_AQUEOUS_PARTITION,
    octanol_dissolution_fraction=1.0,
):
    """Losses in kg/raw L from the actual separated species and nominal diluent formulation."""
    from prommis.produced_water.thermodynamics import d2ehdtpa_buphen_reactions as rc

    masses = MOLAR_MASS_KG_MOL
    lost = {s: (raffinate[s] if s in raffinate else 0.0) + n for s, n in strip.items()}
    losses = {
        "BuPhen_dissolution": aqueous_volume
        * free_b_concentration
        / buphen_partition
        * masses["BuPhen"],
        "BuPhen_entrainment": sum(
            rc.MOIETIES["B"].get(s, 0) * n for s, n in lost.items()
        )
        * masses["BuPhen"],
        "D2EHDTPA_entrainment": sum(
            rc.MOIETIES["A"].get(s, int(s == "ha")) * n for s, n in lost.items()
        )
        * masses["D2EHDTPA"],
        "diluent": (1 - sum(modifier_fractions.values()))
        * lost["diluent"]
        * masses["dodecane"],
    }
    for k in ("octanol_1", "octanol_2"):
        row = BASIS[k]
        losses[k + "_dissolution"] = (
            aqueous_volume
            * row["pure_water_solubility_kg_m3"]
            * octanol_dissolution_fraction
            / 1000
        )
        losses[k + "_entrainment"] = (
            entrained * modifier_fractions[k] * row["density_kg_L"]
        )
    return losses | {
        f"octanol_{key}": sum(losses[k + "_" + key] for k in ("octanol_1", "octanol_2"))
        for key in ("dissolution", "entrainment")
    }
