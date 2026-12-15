#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Produced-water assays, solvent operating limits and reference plant inputs."""

import csv
import json
import math
import warnings
from collections.abc import Callable
from dataclasses import dataclass, field

from prommis.produced_water import _DATA_DIR

# Reaktoro 2.13 pitzer.dat values used for brine conversion, including its species masses.
MOLAR_MASS = {
    "H": 1.008,
    "O": 16.0,
    "C": 12.0111,
    "Na": 22.9898,
    "K": 39.0983,
    "Mg": 24.305,
    "Ca": 40.08,
    "Sr": 87.62,
    "Ba": 137.33,
    "Li": 6.941,
    "Cl": 35.453,
    "Br": 79.904,
    "S": 32.064,
    "B": 10.81,
    "SO4": 96.06509715981777,
    "HCO3": 61.01964857990889,
}
NOMINAL_WATER_MOL_L = 55.508
WATER_MOLAR_MASS_KG = 0.018016  # Reaktoro 2.13 pitzer.dat H2O, kg/mol; distinct from the ePC-SAFT water approximation.
CHARGE = {
    "Li": 1,
    "Na": 1,
    "K": 1,
    "Ca": 2,
    "Mg": 2,
    "Sr": 2,
    "Ba": 2,
    "Cl": -1,
    "Br": -1,
    "SO4": -2,
    "B": 0,
    "HCO3": -1,
    "CO2": 0,
    "H": 1,
    "OH": -1,
    "BTA": -1,
    "water": 0,
}
PROCESS_PH = 5.77
CURATED = {"MS2": "MS-2", "BR2": "BR-2", "MarsHill": "17258", "Westmoreland": "164"}
SOUTH_AR = "southAR_brines_2022.txt"
PWGD = "usgs_pwgd_v3_site_extract.csv"
ANALYTES = (
    "Li",
    "Na",
    "K",
    "Ca",
    "Mg",
    "Sr",
    "Ba",
    "Cl",
    "Br",
    "SO4",
    "B",
    "HCO3",
    "DIC",
)
REQUIRED = ("Li", "Na", "Ca", "Mg", "Cl")


def feed(mg_l, close_with="Cl", co2_mol=0.0):
    """Convert reported mg/L to mol/L and close the charge balance."""
    mol = {k: v / 1000.0 / MOLAR_MASS[k] for k, v in mg_l.items()}
    charge = sum(CHARGE[k] * n for k, n in mol.items())
    mol[close_with] -= charge / CHARGE[close_with]
    if co2_mol:
        mol["CO2"] = co2_mol
    return mol


def _number(value):
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) and value >= 0 else None


def raw_feed(name, scale=1.0, *, lithium_scale=1.0, reference_cations=None):
    """Curated feed or an ID in the retained USGS tables; missing optional analytes are labelled."""
    if not math.isfinite(scale) or scale < 0:
        raise ValueError("Ca/Mg scale must be finite and nonnegative")
    if not math.isfinite(lithium_scale) or lithium_scale < 0:
        raise ValueError("Lithium scale must be finite and nonnegative")
    identity = CURATED.get(name, str(name))
    matches = []
    for path, key in ((SOUTH_AR, "SITEID"), (PWGD, "IDUSGS")):
        with (_DATA_DIR / "feeds" / path).open(encoding="utf-8") as stream:
            matches.extend(
                (path, row) for row in csv.DictReader(stream) if row[key] == identity
            )
    if len(matches) != 1:
        raise ValueError(
            f"USGS ID {identity}: expected one retained source row, found {len(matches)}"
        )
    path, row = matches[0]
    missing = [e for e in REQUIRED if _number(row.get(e)) is None]
    if missing:
        raise ValueError(
            f'USGS ID {identity}: missing required analytes: {", ".join(missing)}'
        )
    curated = name in CURATED
    elements = ANALYTES[:11] if path == SOUTH_AR else ANALYTES[:10]
    if not curated:
        elements = tuple(e for e in ANALYTES if e != "DIC")
    ions = {e: _number(row.get(e)) for e in elements}
    omitted = [e for e in elements if ions[e] is None]
    ions = {e: v for e, v in ions.items() if v is not None or not curated}
    ions = {e: v if v is not None else 0.0 for e, v in ions.items()}
    dic = _number(row.get("DIC"))
    ph = _number(row.get("PH"))
    if path != SOUTH_AR and curated:
        omitted += ["B", "DIC", "pH"]
    elif not curated:
        omitted += [e for e, value in (("DIC", dic), ("pH", ph)) if value is None]
    sg, tds = _number(row.get("SG")), _number(row.get("TDS"))
    water = None if sg is None or tds is None else sg - tds / 1e6
    if water is not None and water <= 0:
        raise ValueError(
            f"USGS ID {identity}: SG minus TDS gives nonpositive water mass"
        )
    mol = feed(ions, co2_mol=(dic or 0.0) / 1000 / MOLAR_MASS["C"])
    if reference_cations is not None:
        for e, n in reference_cations.items():
            if e not in mol or CHARGE[e] <= 0 or not math.isfinite(n) or n < 0:
                raise ValueError(
                    "reference conversions require reported finite nonnegative cations"
                )
            mol["Cl"] += CHARGE[e] * (n - mol[e])
            mol[e] = n
    delta_cl = mol["Cl"] - ions["Cl"] / 1000 / MOLAR_MASS["Cl"]
    anions = sum(
        -CHARGE[e] * n / 1000 / MOLAR_MASS[e] for e, n in ions.items() if CHARGE[e] < 0
    )
    percent = 100 * delta_cl / anions if anions else None
    if mol["Cl"] < 0:
        raise ValueError(
            f"USGS ID {identity}: charge closure requires negative chloride"
        )
    labels = [
        (
            "pH: not reported"
            if e == "pH"
            else (
                f"{e}: curated omission"
                if curated
                else f"{e}: not reported; assumed zero"
            )
        )
        for e in omitted
    ]
    if percent is None or abs(percent) > 5:
        labels.append("large charge-closure adjustment")
    if water is None:
        labels.append("water mass unavailable: SG or TDS not reported")
    for e in ("Ca", "Mg"):
        original = mol[e]
        mol[e] *= scale
        mol["Cl"] += 2 * (mol[e] - original)
    if mol["Cl"] < 0:
        raise ValueError(
            f"USGS ID {identity}: Ca/Mg scaling requires negative chloride"
        )
    original_li = mol["Li"]
    mol["Li"] *= lithium_scale
    mol["Cl"] += mol["Li"] - original_li
    locator = f"{path}: " + (
        f'SITEID={identity}; IDDB={row["IDDB"]}'
        if path == SOUTH_AR
        else f'IDUSGS={identity}; {row["REFERENCE"]}'
    )
    result = {
        "name": name,
        "source_locator": locator,
        "source_row": row,
        "printed_mg_l": ions,
        "dic_mg_c_l": dic,
        "measured_pH": ph,
        "water_kg": water,
        "tds_mg_l": tds,
        "mol": mol,
        "omitted": omitted,
        "labels": labels,
        "pH": PROCESS_PH,
        "pH_basis": "process assumption, not measured feed pH",
        "divalent_scale": scale,
        "charge_closure_mol_l": delta_cl,
        "charge_closure_percent_anion_eq": percent,
        "ca_mg_li_mass_ratio": (
            scale * (ions["Ca"] + ions["Mg"]) / ions["Li"] if ions["Li"] else None
        ),
    }
    if lithium_scale != 1.0:
        result["lithium_scale"] = lithium_scale
        result["li_mg_per_raw_l"] = mol["Li"] * MOLAR_MASS["Li"] * 1000
        result["ca_mg_li_mass_ratio"] = (
            sum(mol[e] * MOLAR_MASS[e] for e in ("Ca", "Mg"))
            / (mol["Li"] * MOLAR_MASS["Li"])
            if mol["Li"]
            else None
        )
    if name == "MS2":
        result["T_C"] = float(row["TEMP"])
    return result


@dataclass(frozen=True)
class BrineFeed:
    """Produced-water site chemistry (ion concentrations in mg/L).

    Provide measured concentrations for at least ``Li``, ``Na``, ``Ca``, ``Mg``,
    and ``Cl`` (or omit ``Cl`` to compute it by charge balance).
    Supply ``water_kg_per_l`` to use this assay with ``physical_water=True``.
    """

    name: str
    ions_mg_l: dict[str, float]
    close_with: str = "Cl"
    water_kg_per_l: float | None = None
    tds_mg_l: float | None = None

    @classmethod
    def from_site(cls, site: str = "MarsHill"):
        """Load a retained USGS produced-water assay by site name or ID."""
        raw = raw_feed(site)
        ions_mg_l = {
            ion: mol * MOLAR_MASS[ion] * 1000.0
            for ion, mol in raw["mol"].items()
            if ion in MOLAR_MASS
        }
        return cls(
            name=site,
            ions_mg_l=ions_mg_l,
            water_kg_per_l=raw["water_kg"],
            tds_mg_l=raw["tds_mg_l"],
        )

    def to_raw_feed(self):
        """Convert mg/L assay into the charge-balanced mol/L feed dictionary."""
        assay = dict(self.ions_mg_l)
        assay.setdefault(self.close_with, 0.0)
        missing = [k for k in ("Li", "Na", "Ca", "Mg") if k not in assay]
        if missing:
            raise ValueError(f"BrineFeed missing required ions (mg/L): {missing}")
        mol = feed(assay, close_with=self.close_with)
        return {
            "name": self.name,
            "site": self.name,
            "water_kg": self.water_kg_per_l,
            "tds_mg_l": self.tds_mg_l,
            "mol": mol,
            "labels": [],
        }


@dataclass(frozen=True)
class SolventSystem:
    """Solvent-extraction chemistry, stage count, and economic parameter overrides."""

    name: str = "D2EHDTPA-Figiel"
    stages: int = 4
    ln_K_Li_Mg_Ca: tuple[float, float, float] | None = None
    packet_id: str | None = None
    entrainment_l_per_l: float | None = None
    unit_prices: dict[str, float] = field(default_factory=dict)
    design_range: dict | None = None


D2EHDTPA_BUPHEN = SolventSystem()


def _resolve_brine(brine):
    if brine is None:
        return None
    if isinstance(brine, BrineFeed):
        return brine.to_raw_feed()
    if isinstance(brine, dict):
        if "mol" in brine:
            return brine
        return BrineFeed(name="custom", ions_mg_l=brine).to_raw_feed()
    raise TypeError(f"Unsupported brine specification: {type(brine).__name__}")


@dataclass
class Case:
    """Model inputs, decision variables, and attained state for one extraction case."""

    solvent: str | None = None
    name: str | None = None
    physical_feed: dict | None = None
    design: dict | None = None
    design_range: dict | None = None
    feeds: tuple[dict, dict] | None = None
    chemistry: object = None
    chemistries: tuple = ()
    incoming: Callable | None = None
    maximum_stages: int = 5
    packet_id: str | None = None
    conserved_names: tuple = ()
    omitted_moieties: tuple = ()
    returns_aqueous: bool = False
    process_assumptions: dict | None = None
    decisions: dict | None = None
    objective: dict | None = None
    plant_inputs: dict | None = None
    solution: dict | None = None
    solved_values: dict | None = None


BASIS = json.loads(
    (_DATA_DIR / "extraction/solvent_basis.json").read_text(encoding="utf-8")
)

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
        mass = 1000 * MOLAR_MASS["Li"]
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
    from prommis.produced_water import extraction_reactions as rc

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


_DESIGN = {
    "bounds": CALIBRATED_RANGE["bounds"],
    "sites_mol_l": CALIBRATED_RANGE["sites_mol_l"],
    "li_target": 0.95,
}
SOLVENTS = {
    "D2EHDTPA-Held": {
        "labels": [
            "Held mixed-Mg discrepancy remains unresolved",
            "Na and formulation transfer not supported",
        ],
        "ion_basis": "held_explicit_sr",
        "design": _DESIGN,
    },
    "D2EHDTPA-Figiel": {
        "labels": [
            "provisional conditional basis",
            "binary salts only; Sr counted as Ca",
            "Na and formulation transfer not supported",
        ],
        "ion_basis": "packet",
        "design": _DESIGN,
    },
}

SCOPES = ("extraction_only", "full_process")


def extraction_chemistry(solvent, *, retained=None, ln_k=None, packet_id=None):
    """Resolve the selected ion basis and its source constants before overrides."""
    if solvent not in SOLVENTS:
        raise ValueError(f"Unknown D2EHDTPA solvent: {solvent!r}")
    record = SOLVENTS[solvent]
    if record["ion_basis"] != "packet" and packet_id is not None:
        raise ValueError(f"Unsupported explicit packet {packet_id!r} for {solvent}")
    chemistry = dict(retained or {})
    if ln_k is None and "ln_k" not in chemistry:
        fit = _DATA_DIR / "extraction/exchange_constants.json"
        if record["ion_basis"] != "packet" or not fit.is_file():
            raise ValueError(
                f"No packaged fit for {solvent}; supply SolventSystem.ln_K_Li_Mg_Ca"
            )
        ln_k = json.loads(fit.read_text(encoding="utf-8"))["ln_K_Li_Mg_Ca"]
    if ln_k is not None:
        chemistry["ln_k"] = list(ln_k)
    chemistry["packet"] = packet_id or chemistry.get("packet")
    return chemistry


# Species names are transport labels, not a new reaction or element-conservation model.
SPECIES_LABELS = {
    "water": "water",
    "lithium-cation": "Li",
    "sodium-cation": "Na",
    "hydrogen-cation": "H",
    "hydroxide-anion": "OH",
    "bta-anion": "BTA",
    "chloride-anion": "Cl",
    "potassium-cation": "K",
    "magnesium-cation": "Mg",
    "calcium-cation": "Ca",
    "strontium-cation": "Sr",
}


def unrepresented_ions(brine):
    """Reported ions outside the extraction model, in mol/mol fresh lithium."""
    mol = brine["mol"]
    return {
        ion: amount / mol["Li"]
        for ion, amount in mol.items()
        if amount > 0 and CHARGE.get(ion, 0) and ion not in SPECIES_LABELS.values()
    }


def extraction_water_basis(brine, *, physical_water=False):
    """Return the water inventory used by equilibrium per litre of raw brine."""
    if not physical_water:
        return "nominal calibration", NOMINAL_WATER_MOL_L
    mass = brine.get("water_kg")
    if mass is None or not math.isfinite(mass) or mass <= 0:
        raise ValueError(
            "Physical extraction water requires positive water_kg_per_l or site SG and TDS"
        )
    return "physical assay", mass / WATER_MOLAR_MASS_KG


def extraction_feed(
    brine,
    solvent,
    scope="extraction_only",
    *,
    process_pH=PROCESS_PH,
    synthetic_softened=False,
    physical_water=False,
):
    """Physical and model feed inventories per litre of raw brine."""
    record = SOLVENTS[solvent]
    if scope not in SCOPES:
        raise ValueError(f"Unknown extraction scope {scope!r}")
    if not math.isfinite(process_pH):
        raise ValueError("process pH must be finite")
    water_basis, water_mol_l = extraction_water_basis(
        brine, physical_water=physical_water
    )
    if synthetic_softened:
        physical = {e: brine["mol"][e] for e in ("Li", "Na", "K") if e in brine["mol"]}
        physical.update(water=water_mol_l, H=10**-process_pH)
        physical["Cl"] = sum(physical.get(e, 0) for e in ("Li", "Na", "K", "H"))
    else:
        mass = brine.get("water_kg")
        physical = dict(
            brine["mol"],
            water=water_mol_l if mass is None else mass / WATER_MOLAR_MASS_KG,
        )
    if any(not math.isfinite(n) or n < 0 for n in physical.values()):
        raise ValueError("physical feed must be finite and nonnegative")
    removed = {}
    from prommis.produced_water import extraction_reactions as rc

    cations = {e: physical.get(e, 0.0) for e in rc.ION if e != "Cl"}
    if synthetic_softened:
        cations["K"] = 0.0  # unchanged KCl remains in physical accounting.
    if record["ion_basis"] == "packet":
        from prommis.produced_water import chloride_parameters

        cations = chloride_parameters.lumped_feed(cations)
    aqueous = rc.aqueous_feed(cations, water_mol_l=water_mol_l)
    model = {SPECIES_LABELS[e]: n for e, n in aqueous.items()}
    if synthetic_softened:
        removed = {e: brine["mol"].get(e, 0) for e in ("Mg", "Ca", "Sr", "Ba")}
        removed["Cl"] = 2 * sum(removed.values())
    conditioning = (
        {"H": physical["H"], "Cl": physical["H"]} if synthetic_softened else {}
    )
    adjustment = {
        e: model.get(e, 0.0) - physical.get(e, 0.0)
        for e in physical.keys() | model.keys()
    }
    labels = [*brine.get("labels", ()), *record["labels"]]
    if brine["mol"]["Li"] > 0:
        labels.extend(
            f"{ion}: {ratio:.4g} mol/mol Li outside the extraction model"
            for ion, ratio in unrepresented_ions(brine).items()
        )
    quantities = (
        ("projected Li", model["Li"], "mol/L aqueous"),
        ("projected Na", model["Na"], "mol/L aqueous"),
        ("process pH", process_pH, "dimensionless"),
    )
    for quantity, value, unit in quantities:
        labels.append(
            f"{quantity} = {value:.17g} {unit}: physical calibration coverage unverified for arbitrary brine"
        )
    labels.append(
        f"process pH = {process_pH:.17g} dimensionless: H/pH not represented by "
        f"existing feed chemistry"
    )
    labels.append(
        "changed model input: raw-brine source/mass basis; physical feed and model feed are tracked separately"
    )
    return {
        "basis": "mol per raw litre",
        "physical_feed": physical,
        "model_feed": model,
        "model_composition_adjustment": adjustment,
        "removed_at_no_cost": removed,
        "assumed_conditioning_input_mol_per_raw_l": conditioning,
        "synthetic_softened": synthetic_softened,
        "dropped_components": (
            ["Br", "SO4", "B", "H2S", "Fe", "Mn", "Zn", "NPOC"]
            if synthetic_softened
            else []
        ),
        "water_mass_basis": water_basis,
        "water_mol_l": water_mol_l,
        "process_pH": process_pH,
        "pH_basis": "process assumption; H/pH is not represented by the existing D2EHDTPA feed model",
        "labels": labels,
    }


HCL_MOLAR_MASS_KG = 0.036461
MASS_KG_PER_MOL = {
    "NaOH": 0.039997,
    "Na2CO3": 0.105988,
    "HCl31": HCL_MOLAR_MASS_KG / 0.31,
}


def _row(path, key, value):
    with (_DATA_DIR / path).open(encoding="utf-8") as stream:
        return next(r for r in csv.DictReader(stream) if r[key] == value)


def hcl_stock_fraction():
    row = _row("costing/reagent_prices.csv", "component", "HCl")
    return float(row["active_mass_fraction"])


def entrainment_l_per_l(case):
    """Shared mechanical loss: litres of organic per litre of every aqueous stream leaving
    the circuit, from the sourced mass loss and the copper-plant organic density."""
    row = _row("costing/solvent_entrainment.csv", "case", case)
    return (
        float(row["organic_mg_per_l_aqueous"])
        / float(row["organic_density_kg_l"])
        / 1e6
    )


def process_assumptions():
    """Use registered entrainment in place of the screening loss assumptions."""
    path = _DATA_DIR / "design/process_assumptions.json"
    assumptions = json.loads(path.read_text(encoding="utf-8"))
    return assumptions | {
        "entrainment_l_per_l": entrainment_l_per_l("base"),
        "entrainment_provenance": "costing/solvent_entrainment.csv:base; no purge",
    }


def reference_plant():
    """Load a fresh reference plant with the current solvent bounds."""
    path = _DATA_DIR / "design/reference_plant.json"
    record = json.loads(path.read_text(encoding="utf-8"))
    candidate = record["candidate"]
    candidate["design_range"].update(
        bounds=CALIBRATED_RANGE["bounds"].copy(),
        sites_mol_l=CALIBRATED_RANGE["sites_mol_l"],
        strip_aqueous_to_organic_bounds=candidate["strip_aqueous_to_organic_bounds"],
    )
    return record


def finishing_start(record):
    """Return a copy of the total-pressure start for runtime saturation correction."""
    return record["finishing_start"].copy()


def operating_window(brine, *, solvent=None, physical_water=False, design_point=None):
    """Screen a fresh-feed assay against the estimated D2EHDTPA/BuPhen window.

    Accepts a site name/ID, :class:`BrineFeed`, or ion concentrations in mg/L.
    An outside-domain assay returns its diagnostic and no square recipe. The
    envelope uses a retained lithium recycle estimate. A ``design_point`` can
    override the selected recipe within that envelope. Thermodynamic transfer
    to another brine chemistry requires separate validation.
    """
    raw = raw_feed(brine) if isinstance(brine, str) else _resolve_brine(brine)
    water_basis, water_mol_l = extraction_water_basis(
        raw, physical_water=physical_water
    )
    solvent = solvent or D2EHDTPA_BUPHEN
    baseline = reference_plant()["candidate"]["design_range"]
    limits = merge_design_range(baseline, solvent.design_range)
    extrapolated = any(
        lo < old_lo or hi > old_hi
        for (lo, hi), (old_lo, old_hi) in (
            (limits["sites_mol_l"], baseline["sites_mol_l"]),
            (
                limits["strip_aqueous_to_organic_bounds"],
                baseline["strip_aqueous_to_organic_bounds"],
            ),
            *((limits["bounds"][k], old) for k, old in baseline["bounds"].items()),
        )
    ) or bool(set(limits["stages"]) - set(baseline["stages"]))
    li = raw["mol"]["Li"]
    mass = 1000 * MOLAR_MASS["Li"]
    window = operating_limits(limits)
    for band in window.values():
        band["inlet_mg_l"] = tuple(n * mass for n in band["inlet_mol_l"])
        band["fresh_mg_l"] = tuple(n * mass for n in band["fresh_mol_l"])
    recipe, diagnostic, estimated_sites = None, None, None
    try:
        recipe = square_recipe(li, limits, solvent.stages, design_point=design_point)
    except OutsideDomain as exc:
        diagnostic = str(exc)
    else:
        estimated_sites = li / (1 - RECYCLED_LI_FRACTION) * recipe["S"] / recipe["O_A"]
    exp_low, exp_high = EXPERIMENTAL_SITES_MOL_L
    return {
        **window,
        "name": raw.get("name"),
        "fresh_li_mg_l": li * mass,
        "estimated_inlet_li_mg_l": li * mass / (1 - RECYCLED_LI_FRACTION),
        "tds_mg_l": raw.get("tds_mg_l"),
        "water_mass_basis": water_basis,
        "water_mol_l": water_mol_l,
        "ca_mg_li_mass_ratio": (
            sum(raw["mol"].get(e, 0) * MOLAR_MASS[e] for e in ("Ca", "Mg"))
            / (li * MOLAR_MASS["Li"])
            if li > 0
            else None
        ),
        "unrepresented_ions_mol_per_mol_li": (
            unrepresented_ions(raw) if li > 0 else {}
        ),
        "square_recipe": recipe,
        "estimated_sites_mol_l": estimated_sites,
        "experimental_sites_mol_l": EXPERIMENTAL_SITES_MOL_L,
        "inside_experimental_sites": (
            estimated_sites is not None and exp_low <= estimated_sites <= exp_high
        ),
        "internal_organic_recycle_assumed": internal_organic_recycle_assumed(
            recipe["O_A"] if recipe is not None else None
        ),
        "design_range_extrapolated": extrapolated,
        "diagnostic": diagnostic,
    }


def resolve_plant_inputs(
    record,
    *,
    brine=None,
    site="MarsHill",
    solvent=None,
    stages=None,
    objective_inputs=None,
    design_point=None,
    physical_water=False,
):
    """Select the starting recipe and clear equipment ratings when sizing changes."""
    job = record["candidate"].copy()
    objective_inputs = objective_inputs or {}
    job["objective"] = job["objective"] | objective_inputs
    job["process_assumptions"] = job["process_assumptions"] | {
        "mother_liquor_return": record["mother_liquor_return"]["return_fraction"]
    }
    if solvent is not None and stages is None:
        stages = int(solvent.stages)
    needs_custom_start = (
        brine is not None
        or site != "MarsHill"
        or design_point is not None
        or physical_water
        or (stages is not None and stages != job["stages"])
        or (
            solvent is not None
            and (
                solvent.name != job["solvent"]
                or solvent.ln_K_Li_Mg_Ca is not None
                or solvent.packet_id is not None
                or solvent.entrainment_l_per_l is not None
                or solvent.design_range is not None
            )
        )
    )
    needs_resizing = needs_custom_start or (
        job["objective"]["capacity_m3_h"]
        != record["candidate"]["objective"]["capacity_m3_h"]
    )
    if brine is not None and brine.get("name"):
        job["site"] = brine["name"]
    elif site != "MarsHill":
        job["site"] = site
    if stages is not None:
        job["stages"] = int(stages)
    if solvent is not None:
        retained = job["d2_aqueous"] if solvent.name == job["solvent"] else None
        job["d2_aqueous"] = extraction_chemistry(
            solvent.name,
            retained=retained,
            ln_k=solvent.ln_K_Li_Mg_Ca,
            packet_id=solvent.packet_id,
        )
        job["solvent"] = solvent.name
        if solvent.entrainment_l_per_l is not None:
            job["process_assumptions"][
                "entrainment_l_per_l"
            ] = solvent.entrainment_l_per_l
        job["design_range"] = merge_design_range(
            job["design_range"], solvent.design_range
        )
        if solvent.unit_prices:
            job["objective"]["unit_prices"] = job["objective"].get(
                "unit_prices", {}
            ) | dict(solvent.unit_prices)
    if needs_custom_start:
        brine = brine if brine is not None else raw_feed(job["site"])
        job["fixed_design"] = square_recipe(
            brine["mol"]["Li"],
            job["design_range"],
            job["stages"],
            design_point=design_point,
        )
    if needs_resizing:
        for key in (
            "mvr_configuration",
            "dryer_configuration",
            "product_thickener_count",
            "product_thickener_rating",
            "cleanup_thickener_count",
            "cleanup_thickener_rating",
        ):
            if key not in objective_inputs:
                job["objective"].pop(key, None)
    return job, brine, needs_custom_start


def retain_cleanup_bank(job, record, raw, solvent, physical_water):
    """Keep the installed cleanup bank for lithium and price sensitivities."""
    return (
        job["fixed_design"] == PUBLISHED_RECIPE
        and not physical_water
        and job["stages"] == record["candidate"]["stages"]
        and job["d2_aqueous"] == record["candidate"]["d2_aqueous"]
        and (solvent is None or solvent.entrainment_l_per_l is None)
        and _retained_brine_matrix(raw, record)
    )


def _retained_brine_matrix(raw, record):
    reference = raw_feed(record["candidate"]["site"])["mol"]
    return all(
        math.isclose(raw["mol"].get(e, 0), reference.get(e, 0))
        for e in reference.keys() | raw["mol"].keys()
        if e not in ("Li", "Cl")
    )
