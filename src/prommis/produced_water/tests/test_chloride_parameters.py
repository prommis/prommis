#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Packet integrity and equilibrium regressions for the produced-water chemistry."""

import hashlib
import json
import shutil
import subprocess
import sys

import pyomo.environ as pe

import pytest

from prommis.produced_water import (
    _DATA_DIR,
)
from prommis.produced_water import carbonation_properties as carbonate
from prommis.produced_water import chloride_parameters as chloride
from prommis.produced_water import extraction_reactions as reactions
from prommis.produced_water import feeds


def _packet_bytes(document):
    return (json.dumps(document, indent=2, ensure_ascii=True) + "\n").encode("utf-8")


@pytest.mark.unit
def test_no_optional_imports():
    # Start before any solver modules can be cached by other tests.
    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys

class BlockOptional:
    def find_spec(self, fullname, path, target=None):
        if fullname.split(".")[0] in {"epcsaft", "epcsaft_pse", "reaktoro", "watertap"}:
            raise AssertionError(fullname)

sys.meta_path.insert(0, BlockOptional())
from prommis.produced_water import carbonation_properties, chloride_parameters, extraction_reactions, feeds
extraction_reactions.parameters(chloride_parameters.FIGIEL_PACKET)
carbonation_properties.carbonate_parameters()
""",
        ],
        check=True,
    )


@pytest.mark.unit
def test_packaged_parameter_bytes():
    shared = _packet_bytes(chloride.shared_parameters())
    assert (
        hashlib.sha256(shared).hexdigest()
        == "ad423384c6f6603b683d7b820f9600a7e2203bedfe8b64573bb8f5d7044e9a1d"
    )
    document = chloride.figiel_parameters()
    parameters = _packet_bytes(document)
    assert len(parameters) == 67999
    assert (
        hashlib.sha256(parameters).hexdigest()
        == "ad0d274da83b6fe6228b97d1720ec75540c5a5471fa475204559f89fbb54b926"
    )
    root = _DATA_DIR / "thermodynamics/figiel"
    assert (
        chloride.fingerprint(root, document)
        == "c3c08d5f159496a5cf1c7a66b56ae92f45dd9ee0bf93bab4bf2ef38394e015ef"
    )


@pytest.mark.unit
@pytest.mark.parametrize(
    "change", ["coefficient", "manifest", "deleted", "extra", "conflict"]
)
def test_tampered_packet(tmp_path, monkeypatch, change):
    data = tmp_path / "data"
    root = shutil.copytree(_DATA_DIR / "thermodynamics", data / "thermodynamics")
    shutil.copytree(_DATA_DIR / "extraction", data / "extraction")
    monkeypatch.setattr(chloride, "_DATA_DIR", data)
    packet = root / "figiel"
    if change == "coefficient":
        path = root / "aqueous_chlorides.json"
        document = json.loads(path.read_text(encoding="utf-8"))
        # Even bromide, removed during species selection, must be protected.
        document["components"][0]["coefficients"][0]["value"]["magnitude"] += 1
        path.write_bytes(_packet_bytes(document))
    elif change == "manifest":
        manifest = packet / "packet.toml"
        manifest.write_bytes(manifest.read_bytes() + b"\n")
    elif change == "deleted":
        (packet / "provenance/source-origin.toml").unlink()
    elif change == "extra":
        (packet / "unexpected").touch()
    else:
        (packet / "parameters").mkdir()
        (packet / "parameters/parameters.json").touch()
    with pytest.raises(
        RuntimeError, match="Conflicting" if change == "conflict" else "fingerprint"
    ):
        reactions.parameters(chloride.FIGIEL_PACKET)


@pytest.mark.unit
@pytest.mark.parametrize("reverse", [False, True])
def test_independent_assemblies(reverse):
    # The order of the assembled species and interactions is significant.
    shared, figiel = chloride.SHARED_AQUEOUS_PACKET, chloride.FIGIEL_PACKET
    expected = {
        shared: "bf2a579225b917fcff599d94546c443ba8f6d62d068d3ef48befdfd090a126d7",
        figiel: "68402ff1d54df0eb2a6e94629fb24d32992a91ec50b510188786ac1eeb27a891",
        None: "5918ff1754cf07822ddf4f942c7d8d4ad4d9ca7846374bca9c10264105db4bde",
        "carbonate": "80c3bd9361866a209e6291b00284b9671e5421cb0ff9a89883c2170db76550ef",
    }
    order = [shared, figiel, "carbonate", shared, None]
    if reverse:
        order.reverse()
    for basis in order:
        if basis == "carbonate":
            doc = carbonate.carbonate_parameters(
                lithium_carbonate_pair=-2.3809500155192276,
                sodium_carbonate_pair=-2.261133119460053,
            )
        else:
            doc = reactions.parameters(basis)
        assert hashlib.sha256(_packet_bytes(doc)).hexdigest() == expected[basis]
        doc["components"].clear()


@pytest.mark.unit
def test_extraction_basis():
    brine = {"mol": {"Li": 0.05, "Na": 0.1, "Sr": 0.025, "Ca": 0.05}}
    held = feeds.extraction_feed(brine, "D2EHDTPA-Held")["model_feed"]
    figiel = feeds.extraction_feed(brine, "D2EHDTPA-Figiel")["model_feed"]
    assert "Sr" not in figiel
    assert figiel["Ca"] == held["Ca"] + held["Sr"]
    assert figiel["Cl"] == held["Cl"] == pytest.approx(0.3)
    with pytest.raises(ValueError, match="No packaged fit"):
        feeds.extraction_chemistry("D2EHDTPA-Held")
    assert feeds.extraction_chemistry("D2EHDTPA-Figiel")["ln_k"] == [
        6.264090711817285,
        6.001440961346725,
        5.087148457736258,
    ]


@pytest.mark.component
def test_figiel_equilibrium():
    """Raiguel Figure 7 direct solve and exact derivatives."""
    eq = pytest.importorskip("epcsaft.equilibrium")
    args = (
        {"Li": 0.05, "K": 0.1, "Mg": 0.05, "Ca": 0.05},
        0.05,
        0.75,
        feeds.extraction_chemistry("D2EHDTPA-Figiel")["ln_k"],
    )
    result = reactions.solve(*args, packet_id=chloride.FIGIEL_PACKET)
    assert result["D"] == pytest.approx(
        {
            "Li": 4.546544236722015,
            "Mg": 0.059131647098593414,
            "Ca": 0.025386134308104415,
        },
        rel=1e-12,
        abs=1e-12,
    )
    mixture, problem, *_ = reactions.build_problem(
        *args, packet_id=chloride.FIGIEL_PACKET
    )
    compiled = eq.compile_problem(mixture, problem)
    solution = eq.solve_equilibrium(mixture, problem)
    point = solution.coordinates[: compiled.primal_size]
    assert (
        compiled.objective_gradient(point)[0],
        compiled.jacobian(point)[0],
        compiled.hessian(point, solution.constraint_multipliers)[0],
    ) == pytest.approx(
        (12.721135353047451, 0.040462746979805786, 0.562094050147742),
        rel=1e-12,
        abs=1e-12,
    )


@pytest.mark.component
def test_carbonate_equilibrium():
    """Solid molality and exact NaCl derivatives."""
    pytest.importorskip("epcsaft")
    model = pe.ConcreteModel()
    model.params = carbonate.EpcsaftCarbonationParameterBlock(
        temperature=343.15,
        fit=carbonate.fit_filename({}),
        nacl_mol_kg=2.0,
        molar_mass_kg_mol={
            "H2O": 0.018016,
            "Li": 0.00694,
            "Na": 0.02299,
            "Cl": 0.035453,
            "C": 0.06001,
        },
    )
    expression = model.params.solid_mol_kg(2.0)
    value, gradient, hessian = model.params.solid_amount_function.evaluate_fgh(
        expression.args, fgh=2
    )
    assert (value, gradient[2], hessian[5]) == pytest.approx(
        (
            0.5634352279978259,
            0.010629304482044005,
            -0.0007117317902436422,
        ),
        rel=1e-12,
        abs=1e-12,
    )
