#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""#216 DES-2 fixed-decision verification, before the owner's optimization release."""

import json
import signal
import subprocess
import sys
import time
from pathlib import Path

from pyomo.environ import value

from prommis.produced_water.lithium_extraction.extraction import des_stage as adapter
from prommis.produced_water.lithium_extraction.extraction import stage
from prommis.produced_water.lithium_extraction.extraction.solve_budget import (
    EXTRACTION_WALL_SECONDS,
)
from prommis.produced_water.lithium_extraction.thermodynamics import des_chemistry as d

OUT = d.STUDY / "runs/des2/results"


def save(name, result):
    (OUT / name).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def timeout(signum, frame):
    raise TimeoutError("DES-2 attempt exhausted its 290 s wall budget")


def fixed(candidate, n):
    signal.signal(signal.SIGALRM, timeout)
    signal.alarm(EXTRACTION_WALL_SECONDS)
    started = time.monotonic()
    print("fixed", candidate, n, "starting", flush=True)
    record = {
        "candidate": candidate,
        "N": n,
        "accepted": False,
        "label": "conditional extrapolative predictions in composition and loading",
    }
    model = None
    try:
        total_n = adapter.preparation(10.0, adapter.feed())["total_N_mol"]
        model = adapter.build(candidate, n, total_n, 0.3, adapter.feed())
        record["initialization"] = model.case.des_initialization
        stage.solve(model, Path("build/issue216/des2") / f"{candidate}_fixed{n}")
        result = stage.report(model)
        record["result"] = result
        record["F4"] = adapter.charge_bound(model, result)
        record["actual_stream_injection"] = adapter.injected_ion_check(
            model, record["F4"]["Q_DES_by_N"][n - 1]
        )
        assert record["F4"]["passed"] and result["strict_certificate"]
        assert max(map(abs, result["balance_residuals_mol_per_raw_l"].values())) <= 1e-9
        assert all(
            row["certificate"]["physical_outlet_max_difference_mol"] <= 1e-9
            for row in result["stages"]
        )
        record["quantities"] = adapter.metrics(model, result)
        record.update(
            total_N_mol=total_n,
            topo_wt_pct=30.0,
            preparation_pH=10.0,
            E_Li=value(model.fs.des.extraction),
            fixed_direct=model.case.des_initial,
            accepted=True,
        )
    except Exception as error:
        record["error"] = f"{type(error).__name__}: {error}"
        if model is not None:
            record["actual_stage_outlets"] = [
                {s: value(model.fs.stage[k].outlet[s]) for s in d.IDS}
                for k in model.fs.stages
            ]
            record["actual_stage_inlets"] = [
                {s: value(model.case.incoming(k, s)) for s in d.IDS}
                for k in model.fs.stages
            ]
            record["solve"] = model.case.solution
    finally:
        signal.alarm(0)
        record["seconds"] = time.monotonic() - started
        save(f"fixed_{candidate}_N{n}.json", record)
        print(
            candidate,
            n,
            record["accepted"],
            record.get("E_Li", record.get("error")),
            record["seconds"],
            flush=True,
        )
    return record


def summarize_pmax():
    directory = d.STUDY / "runs/des2/pmax"
    records = [
        (p.name, json.loads(p.read_text()))
        for p in sorted(directory.glob("DES-*_N*.json"))
    ]
    groups = []
    for candidate in ("X", "S"):
        previous = None
        for n in range(1, 6):
            starts = [
                (p, r)
                for p, r in records
                if r["arm"] == "DES-" + candidate and r["n"] == n
            ]
            accepted = sorted(
                ((p, r) for p, r in starts if r["accepted"]),
                key=lambda pair: pair[1]["quantities"]["E_Li"],
                reverse=True,
            )
            distinct = []
            for path, row in accepted:
                extraction = row["quantities"]["E_Li"]
                match = next(
                    (
                        g
                        for g in distinct
                        if abs(extraction - g["E_Li"]) <= 1e-4 * abs(g["E_Li"])
                    ),
                    None,
                )
                if match is None:
                    distinct.append(dict(E_Li=extraction, sources=[path]))
                else:
                    match["sources"].append(path)
            best = accepted[0][1]["quantities"]["E_Li"] if accepted else None
            trend = (
                None if best is None or previous is None else best >= previous - 1e-6
            )
            groups.append(
                dict(
                    candidate=candidate,
                    N=n,
                    starts=[p for p, r in starts],
                    attempted_starts=len(starts),
                    accepted_starts=len(accepted),
                    distinct_objectives=distinct,
                    P_max_raw=best,
                    F9_previous_N=trend,
                )
            )
            previous = best
    (directory / "summary.json").write_text(
        json.dumps(groups, indent=2, allow_nan=False) + "\n"
    )
    return groups


def pmax():
    for candidate in ("X", "S"):
        for n in range(1, 6):
            for start in range(3):
                command = [
                    sys.executable,
                    "-m",
                    __package__ + ".optimization",
                    "DES-" + candidate,
                    str(n),
                    "max",
                    str(start),
                ]
                subprocess.run(command, check=True)
    summarize_pmax()


if __name__ == "__main__":
    if sys.argv[1:] == ["pmax"]:
        pmax()
    else:
        OUT.mkdir(parents=True, exist_ok=True)
        save(
            "preparation.json",
            [adapter.preparation(ph, adapter.feed()) for ph in (9.5, 10.0, 10.5)],
        )
        for candidate in ("X", "S"):
            for n in range(1, 6):
                fixed(candidate, n)
