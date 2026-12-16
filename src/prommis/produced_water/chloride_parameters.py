#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Shared aqueous chlorides and the conditional Figiel extraction basis.

The conditional fit uses an ordered subset of the shared document. Verify its
packaged bytes before projecting onto the extraction species.
"""

import hashlib
import json
from copy import deepcopy

from prommis.produced_water import _DATA_DIR

SHARED_AQUEOUS_PACKET = "lithium-extraction-aqueous-chlorides-option-1-primary/2"
FIGIEL_PACKET = "figiel-2025-chloride-activity-refit/2"
FIGIEL_FINGERPRINT = "c3c08d5f159496a5cf1c7a66b56ae92f45dd9ee0bf93bab4bf2ef38394e015ef"
PACKETS = {
    FIGIEL_PACKET: "d2ehdtpa-buphen-conditional-figiel-chloride-refit-2",
    SHARED_AQUEOUS_PACKET: "lithium-d2ehdtpa-buphen-option-1",
}


def shared_parameters():
    """Return a fresh mapping for projection or carbonate addition."""
    path = _DATA_DIR / "thermodynamics/aqueous_chlorides.json"
    return json.loads(path.read_text(encoding="utf-8"))


def _exchange_fit():
    path = _DATA_DIR / "extraction/exchange_constants.json"
    return json.loads(path.read_text(encoding="utf-8"))


def fingerprint(root, parameters):
    """Hash the packaged entries, including the virtual parameter file."""
    entries = {
        path.relative_to(root).as_posix(): path.read_bytes()
        for path in root.rglob("*")
        if path.is_file()
    }
    name = "parameters/parameters.json"
    if name in entries:
        raise RuntimeError(f"Conflicting Figiel packet file: {name}")
    entries[name] = (json.dumps(parameters, indent=2, ensure_ascii=True) + "\n").encode(
        "utf-8"
    )
    digest = hashlib.sha256()
    for name, contents in sorted(entries.items()):
        for part in (name.encode("utf-8"), contents):
            digest.update(len(part).to_bytes(8, "big"))
            digest.update(part)
    return digest.hexdigest()


def figiel_parameters():
    """Reconstruct and verify the conditional packet before species selection."""
    document = shared_parameters()
    document["document_id"] = FIGIEL_PACKET.split("/")[0]
    document["purpose"] = _exchange_fit()["description"]
    for key, count in (
        ("sources", 9),
        ("domains", 6),
        ("components", 10),
        ("pairs", 27),
    ):
        document[key] = document[key][:count]
    del document["cation_mixing"]
    if fingerprint(_DATA_DIR / "thermodynamics/figiel", document) != FIGIEL_FINGERPRINT:
        raise RuntimeError("Figiel packet differs from its expected fingerprint")
    return document


def assemble_packet(packet_id, held, priors, ions):
    """Project onto the D2 species and supply the Born solvation factors."""
    document_id = PACKETS[packet_id]
    document = (
        shared_parameters()
        if packet_id == SHARED_AQUEOUS_PACKET
        else figiel_parameters()
    )
    held_aqueous = {"water", *(name for name, _, _ in ions.values())}
    aqueous = held_aqueous - {ions["Sr"][0]}
    document["components"] = [
        c for c in document["components"] if c["component_id"] in aqueous
    ]
    document["components"] += [
        deepcopy(c) for c in held["components"] if c["component_id"] not in held_aqueous
    ]
    prior = {c["component_id"]: c for c in priors["components"]}
    for record in document["components"][
        len(aqueous) :
    ]:  # Born needs the solvation factor that Held omitted.
        name = record["component_id"]
        factor = deepcopy(
            next(
                c
                for c in prior["diluent" if name == "diluent" else "hbta"][
                    "coefficients"
                ]
                if c["family"] == "solvation_factor"
            )
        )
        factor["identity"] = f"component/{name}/solvation_factor"
        record["coefficients"].append(factor)
    names = {c["component_id"] for c in document["components"]}
    document["pairs"] = [
        p
        for p in document["pairs"]
        if {p["component_id_a"], p["component_id_b"]} <= aqueous
    ]
    document["pairs"] += [
        deepcopy(p)
        for p in held["pairs"]
        if {p["component_id_a"], p["component_id_b"]} <= names
        and not {p["component_id_a"], p["component_id_b"]} <= held_aqueous
    ]
    document["correlations"] = [
        c for c in document["correlations"] if c["component_id"] in aqueous
    ]
    if "cation_mixing" in document:
        document["cation_mixing"] = [
            r
            for r in document["cation_mixing"]
            if {r["solvent"], r["anion"], *r["cations"]} <= aqueous
        ]
    document["topology"]["sites"] = [
        s for s in document["topology"]["sites"] if s["component_id"] in aqueous
    ]
    document["topology"]["edges"] = [
        e
        for e in document["topology"]["edges"]
        if {e["endpoint_a"]["component_id"], e["endpoint_b"]["component_id"]} <= aqueous
    ]
    used = json.dumps(document["components"] + document["pairs"])
    for key, field in (("sources", "source_id"), ("domains", "domain_id")):
        present = {r[field] for r in document[key]}
        document[key] += [
            r for r in held[key] if r[field] not in present and f'"{r[field]}"' in used
        ]
    document["document_id"] = document_id
    return document


def lumped_feed(feed):
    """Count Sr as Ca at equal moles and charge because the packet omits Sr."""
    feed = feed.copy()
    feed["Ca"] += feed.pop("Sr")
    return feed


def packet_label(packet_id):
    if packet_id == SHARED_AQUEOUS_PACKET:
        return f"CONDITIONAL on {packet_id}: fixed D aqueous subset; Sr lumped into Ca"
    if packet_id == FIGIEL_PACKET:
        return _exchange_fit()["activity_error_label"]
    raise KeyError(packet_id)
