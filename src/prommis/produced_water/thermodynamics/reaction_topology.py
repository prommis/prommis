#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################

"""Verify the tutorial Engine wheel and its loaded extensions."""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
import re
from pathlib import Path
from urllib.parse import unquote, urlparse


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _verify_wheel(wheel: Path, expected_sha256: str, commit: str) -> dict[str, str]:
    try:
        import epcsaft
        from epcsaft import equilibrium
    except ModuleNotFoundError as exc:
        if exc.name != "epcsaft":
            raise
        raise ModuleNotFoundError(
            "Install the lithium tutorial environment (lithium_setup.md)."
        ) from exc

    wheel = wheel.resolve()
    if not wheel.is_file():
        raise ValueError(f"Engine wheel does not exist: {wheel}")
    expected = expected_sha256.removeprefix("sha256:")
    actual = _sha256(wheel)
    if actual != expected:
        raise ValueError(
            f"Engine wheel hash differs: expected {expected}, received {actual}"
        )
    if re.fullmatch(r"[0-9a-f]{40}", commit) is None:
        raise ValueError("Engine commit must be a full lowercase Git object identity")
    distribution = importlib.metadata.distribution("epcsaft")
    direct = json.loads(distribution.read_text("direct_url.json") or "{}")
    installed = Path(unquote(urlparse(str(direct.get("url", ""))).path)).resolve()
    if direct.get("dir_info", {}).get("editable", False) or installed != wheel:
        raise ValueError("installed Engine is not the declared immutable wheel")
    installed_root = Path(distribution.locate_file("")).resolve()
    for module in (epcsaft, equilibrium):
        if installed_root not in Path(module.__file__).resolve().parents:
            raise ValueError(
                f"{module.__name__} does not originate from the Engine wheel"
            )
    extras = []
    for candidate in importlib.metadata.distributions():
        name = candidate.metadata.get("Name", "")
        normalized = re.sub(r"[-_.]+", "-", name).lower()
        if normalized.startswith("epcsaft") and normalized not in {
            "epcsaft",
            "epcsaft-pse",
        }:
            extras.append(name)
    if extras:
        raise ValueError(
            f"retired ePC-SAFT distributions are installed: {sorted(extras)}"
        )
    return {
        "filename": wheel.name,
        "sha256": actual,
        "source_commit": commit,
        "version": distribution.version,
    }
