#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""records and feed quantities only; no equilibrium or process model is built."""

import json
import math
from collections.abc import Callable
from dataclasses import dataclass

from prommis.produced_water.extraction.d2ehdtpa_buphen_accounts import CALIBRATED_RANGE
from prommis.produced_water.paths import REPO_ROOT
from prommis.produced_water.process import waters as brines

CASES = ("base", "optimistic")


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


D2_PROCESS = {
    "design": {
        "optimized": False,
        "stages": (5,),
        "scopes": {"extraction_only": ("base",), "full_process": CASES},
        # The retained design starts every solve; O/A 1.25 at Mars Hill.
        "fixed": {"B": 1.0, "S": 1.2, "O_A": 1.0, "Sr_decade": 0.0},
        "site_fixed": {"MarsHill": {"O_A": 1.25}},
        # design range, released by BuPhen M, site ratio per feed Li, O/A; organic sites M.
        "bounds": CALIBRATED_RANGE["bounds"],
        "sites_mol_l": CALIBRATED_RANGE["sites_mol_l"],
        "li_target": 0.95,
        "sodium_limit": None,
    },
}
SOLVENTS = {
    "D2EHDTPA-Held": {
        "labels": [
            "Held mixed-Mg discrepancy remains unresolved",
            "Na and formulation transfer not supported (F2)",
        ],
        "name": "D2EHDTPA/BuPhen, Held ion parameters",
        "cell_id": {
            "extraction_only": "D2Held_{site}",
            "full_process": "D2Held_{site}_full_process_{case}",
        },
        "ion_basis": "held_explicit_sr",
        "fit_folder": "",
        **D2_PROCESS,  # under d2ehdtpa_buphen.ANALYSIS
    },
    "D2EHDTPA-Figiel": {
        "labels": [
            "provisional conditional basis",
            "binary salts only; Sr counted as Ca",
            "Na and formulation transfer not supported (F2)",
        ],
        "name": "D2EHDTPA/BuPhen, Figiel ion parameters",
        "cell_id": {
            "extraction_only": "D2Figiel_{site}",
            "full_process": "D2Figiel_{site}_full_process_{case}",
        },
        "ion_basis": "packet",
        "fit_folder": "conditional_figiel_packet",
        **D2_PROCESS,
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
        fit = (
            REPO_ROOT
            / "d2ehdtpa_buphen/results"
            / record["fit_folder"]
            / "fig7_exchange_start0.json"
        )
        try:
            ln_k = json.loads(fit.read_text())["ln_K_Li_Mg_Ca"]
        except FileNotFoundError as exc:
            raise ValueError(
                f"No packaged fit for {solvent}; supply SolventSystem.ln_K_Li_Mg_Ca"
            ) from exc
    if ln_k is not None:
        chemistry["ln_k"] = list(ln_k)
    if packet_id is not None and packet_id != chemistry.get("packet"):
        chemistry.pop("packet_path", None)
        chemistry.pop("packet_sha256", None)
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
        if amount > 0
        and brines.CHARGE.get(ion, 0)
        and ion not in SPECIES_LABELS.values()
    }


def extraction_water_basis(brine, *, physical_water=False):
    """Return the water inventory used by equilibrium per litre of raw brine."""
    if not physical_water:
        return "nominal calibration", brines.NOMINAL_WATER_MOL_L
    mass = brine.get("water_kg")
    if mass is None or not math.isfinite(mass) or mass <= 0:
        raise ValueError(
            "Physical extraction water requires positive water_kg_per_l or site SG and TDS"
        )
    return "physical assay", mass / brines.WATER_MOLAR_MASS_KG


def extraction_feed(
    brine,
    solvent,
    scope="extraction_only",
    *,
    process_pH=brines.PROCESS_PH,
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
            water=water_mol_l if mass is None else mass / brines.WATER_MOLAR_MASS_KG,
        )
    if any(not math.isfinite(n) or n < 0 for n in physical.values()):
        raise ValueError("physical feed must be finite and nonnegative")
    removed = {}
    from prommis.produced_water.thermodynamics import d2ehdtpa_buphen_reactions as rc

    cations = {e: physical.get(e, 0.0) for e in rc.ION if e != "Cl"}
    if synthetic_softened:
        cations["K"] = 0.0  # unchanged KCl remains in physical accounting.
    if record["ion_basis"] == "packet":
        from prommis.produced_water.thermodynamics.d2ehdtpa_buphen_figiel_chloride import (
            lumped_feed,
        )

        cations = lumped_feed(cations)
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
