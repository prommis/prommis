#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Process design basis, retained Mars Hill record, reagent lookup, and D2 builder."""

import csv
import functools
import importlib.metadata
import json
import math
from pathlib import Path
from urllib.parse import unquote, urlparse

from prommis.produced_water.paths import REPO_ROOT
from prommis.produced_water.process import waters as brines

# --- Retained Mars Hill design record ---


MARS_HILL_RECORD = REPO_ROOT / "mars_hill/mars_hill_design_record.json"


def selected_plants():
    """Return the retained Mars Hill D2EHDTPA/BuPhen design record."""
    from prommis.produced_water.extraction.d2ehdtpa_buphen_accounts import (
        CALIBRATED_RANGE,
    )

    record = json.loads(MARS_HILL_RECORD.read_text(encoding="utf-8"))
    # The retained state has a wider stage-count range. Use today's solvent bounds.
    candidate = record["candidate"]
    candidate["design_range"].update(
        bounds=CALIBRATED_RANGE["bounds"].copy(),
        sites_mol_l=CALIBRATED_RANGE["sites_mol_l"],
        strip_aqueous_to_organic_bounds=candidate["strip_aqueous_to_organic_bounds"],
    )
    return {
        ("MarsHill", "all_data"): ({"water": "MarsHill", "fit": "all_data"}, record)
    }


# --- Balance residual checks ---


RELATIVE_CLOSURE_TOLERANCE = 1e-12


def relative_residual(residual, *terms):
    magnitude = math.fsum(map(abs, terms))
    if not math.isfinite(residual) or not math.isfinite(magnitude):
        return math.inf
    return abs(residual) / magnitude if magnitude else (math.inf if residual else 0.0)


def closure_residuals(rows, *, inventories=None):
    """Return signed closures and relative errors using supplied stream inventories where available."""
    raw = {name: math.fsum(terms) for name, terms in rows.items()}
    inventories = {} if inventories is None else inventories
    return raw, {
        name: relative_residual(raw[name], *inventories.get(name, terms))
        for name, terms in rows.items()
    }


# --- Reagent stock and Engine provenance ---


# Source commits of the public native packages supported by the tutorial.
ENGINE_CONDA_RELEASES = {
    "0.2.0": "52bb717c04ddd1cf4c6464e13ab57bd7b2dc32e7",
    "0.2.1": "bee4ae80054cc9945d45eeaa47087c015d921b5c",
}

ENGINE_COMMITS = {
    "211b37e30d67cb87f6b08ec0c64622a9f5bfb6690385d5a5bddaa298e396b5dc": "548fd08e72346700dc3745ed941b6944d7673f9f",
    "a31ee478b29bc86f45e345d9b9c0c252004e997b84d8dd191c047b56609d9a77": "a30fb90db7e4000efd99affc01570f878714ae40",
    "393e2f0f36e037cba039c5ceb21d6bd2b3786af490a6ba5baeeb33646200a7a1": "80e7ae869f4a82764dc70b4f324f7462a17240b0",
    "e2668bb17d6e3468586802f77b30dc2e8953b38a9b3603cbce02ed9a6ebe5860": "5cb4867fd9e690bff74043a32eaec4a0ec97306d",
    "e904494fbc17fb18837e2d9725a2f685bc484fb03e45db5c56a62d83237efdb3": "d180b2e24f9f71b0cd103eea13fbc307c90904cd",
    "16f8d54caf704d235db6dd093634161c4c1028c96285be44ad247a0ba2f08025": "ce6b4fcbd91d77de638089b1631b0b53b1322fc1",
    "7e7ef16f989913a4618b0eb50a345a71e645fe4d648c2556df9e07ea55663bba": "7316df21d03dc406e235e92d1abf14353a7a2e02",
}


def hcl_stock_fraction():
    return float(
        _row(
            "mars_hill/ligand_prices/revision_prices.csv",
            "component",
            "HCl",
        )["active_mass_fraction"]
    )


HCL_MOLAR_MASS_KG = 0.036461
MASS_KG_PER_MOL = {
    "NaOH": 0.039997,
    "Na2CO3": 0.105988,
    "HCl31": HCL_MOLAR_MASS_KG / 0.31,
}


def installed_engine():
    """Identify a declared wheel or a conda release allowed by the tutorial export."""
    from prommis.produced_water.thermodynamics.reaction_topology import (
        _sha256,
        _verify_wheel,
    )

    distribution = importlib.metadata.distribution("epcsaft")
    direct = json.loads(distribution.read_text("direct_url.json") or "{}")
    if "archive_info" in direct:  # installed from a wheel file
        wheel = Path(unquote(urlparse(direct["url"]).path))
        sha256 = _sha256(wheel)
        if sha256 not in ENGINE_COMMITS:
            raise ValueError(
                f"Installed Engine wheel {wheel} ({sha256}) is not a declared wheel; older "
                "wheels, including epcsaft 1.2.0, lack the (T, P, *controls) equilibrium "
                "callback this code calls"
            )
        return _verify_wheel(wheel, sha256, ENGINE_COMMITS[sha256]) | {
            "identified_by": "wheel sha256"
        }
    version = distribution.version
    # A conda package's direct URL points to its source build directory.
    if (
        distribution.read_text("INSTALLER") or ""
    ).strip() == "conda" and version in ENGINE_CONDA_RELEASES:
        return {
            "filename": f"epcsaft-{version}",
            "version": version,
            "source_commit": ENGINE_CONDA_RELEASES[version],
            "identified_by": "conda release version",
        }
    raise ValueError(
        f"Installed epcsaft {version} needs a wheel declared by SHA-256 or a supported conda release. "
        f"Allowed conda versions: {sorted(ENGINE_CONDA_RELEASES)}"
    )


def _row(path, key, value):
    with (REPO_ROOT / path).open() as stream:
        return next(r for r in csv.DictReader(stream) if r[key] == value)


# --- Process assumptions and D2 extraction builder ---


STUDY = REPO_ROOT / "mars_hill"


@functools.cache
def case_assumptions(case):
    """Read the retained strip, cleanup, carbonation, and entrainment assumptions."""
    from prommis.produced_water.process.costing import entrainment_l_per_l

    assumptions = json.loads(
        (STUDY / f"results/full_process/MS2_{case}.json").read_text()
    )["full_process"]["assumptions"]
    dropped = (
        "extractant_mol_l",
        "band_end",
        "organic_loss",
        "organic_loss_provenance",
    )
    return {k: n for k, n in assumptions.items() if k not in dropped} | {
        "entrainment_l_per_l": entrainment_l_per_l("base"),
        "entrainment_provenance": "reference/tea/solvent_entrainment.csv:base; no purge",
    }


def _interpolated(rows, n):
    """Sample `n` stage rows from a retained profile of another stage count."""
    return [rows[round(k * (len(rows) - 1) / max(n - 1, 1))] for k in range(n)]


def build_d2(
    job, retained, *, brine=None, custom=False, model=None, physical_water=False
):
    """Build the D2EHDTPA/BuPhen extraction cascade and connect the strip recycle.

    When ``brine`` is supplied (or ``custom=True``), the cascade initializes from the
    user-supplied brine composition and solvent parameters instead of requiring an
    exact match to the retained Mars Hill record.
    """
    from prommis.produced_water.extraction import d2ehdtpa_buphen_accounts as accounts
    from prommis.produced_water.extraction import d2ehdtpa_buphen_stage as d2
    from prommis.produced_water.extraction import stage
    from prommis.produced_water.process import whole_process as full_process

    raw = brine if brine is not None else brines.raw_feed(job["site"])
    if not custom and any(
        retained["candidate"][key] != job[key] for key in ("site", "solvent", "case")
    ):
        raise ValueError("Fixed design and candidate conditions differ")
    assumptions = case_assumptions(job["case"]) | {
        "strip_aqueous_to_organic": job["strip_aqueous_to_organic"]
    }
    assumptions.update(job["process_assumptions"])
    if custom and "fixed_design" not in job:
        job["fixed_design"] = accounts.square_recipe(
            raw["mol"]["Li"], job["design_range"], job["stages"]
        )
    settings = job.get("fixed_design", {})
    if "strip_aqueous_to_organic" in settings:
        assumptions["strip_aqueous_to_organic"] = settings["strip_aqueous_to_organic"]
    fixed = {
        k: settings.get(k, retained["fixed_design"][k])
        for k in ("B", "S", "O_A", "Sr_decade")
    }
    fresh_li = raw["mol"]["Li"]
    ratio = fixed["O_A"]
    design = dict(
        fixed,
        site_basis_li_mol_l=fresh_li,
        ln_K_Li_Mg_Ca=job["d2_aqueous"]["ln_k"],
    )
    anchor = design
    if custom:
        anchor = design | {
            "site_basis_li_mol_l": fresh_li / (1 - accounts.RECYCLED_LI_FRACTION)
        }
    else:
        minimum, maximum = job["design_range"]["sites_mol_l"]
        if not minimum <= fixed["S"] * fresh_li / ratio <= maximum:
            sites = retained["sites_mol_l_organic"]
            anchor = design | {"site_basis_li_mol_l": sites * ratio / fixed["S"]}
    model = d2.build_flowsheet(
        raw,
        solvent=job["solvent"],
        scope=job["scope"],
        stages=job["stages"],
        scenario=anchor,
        design_range=job["design_range"],
        raffinate_entrainment_l=assumptions["entrainment_l_per_l"],
        packet_id=job["d2_aqueous"]["packet"],
        aqueous_return=True,
        model=model,
        physical_water=physical_water,
    )
    model.case.name = job["case"]
    if anchor is not design:
        model.case.design["site_basis_li_mol_l"] = design["site_basis_li_mol_l"]
    if custom:
        profiles = [d2.single_contact_profile(model, anchor)] * job["stages"]
    else:
        profiles = [
            row["outlet_mol_per_raw_l"]
            for row in _interpolated(retained["stages"], job["stages"])
        ]
    stage.initialize(model, profiles)
    d2.decisions(model, organic_recycle=True)
    full_process.connect_strip(
        model,
        job["case"],
        assumptions,
        job["design_range"]["strip_aqueous_to_organic_bounds"],
    )
    stage.initialize(model, profiles)
    return model, raw, assumptions
