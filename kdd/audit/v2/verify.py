"""Check v2 reference behavior and controls across all active stages."""

import contextlib
import csv
import io
import os
import sys
import tempfile
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from rdkit import RDLogger, rdBase

from evaluate.v2.artifacts import run_export
from evaluate.v2.catalog import ACTIVE, TASKS, TURNS
from evaluate.v2.checks import fail
from evaluate.v2.references import REPAIRS
from evaluate.v2.runner import assess, witness


def exercise(key, stage, seed):
    inputs, refs = witness(key, stage, seed)
    prior = witness(key, "P0", seed)[1] if key == "L5Q37" and stage == "P1" else None
    repeat = witness(key, stage, seed)[1] if key == "L5Q37" and stage == "P2" else None
    review = assess(key, stage, inputs, refs, refs, prior, repeat)
    controls = []
    for name, v in [
        ("none", None),
        ("empty", []),
        ("object", {}),
        ("true", True),
        ("false", False),
        ("first", refs[0]),
        ("echo", None),
    ]:

        def stub(args, name=name, v=v):
            return (args[0] if args else None) if name == "echo" else v

        pred = []
        for args in inputs:
            try:
                pred.append(run_export(key, args, stub))
            except (ValueError, OSError, csv.Error):
                pred.append(fail("invalid export"))
        if assess(key, stage, inputs, refs, pred, prior, repeat)["state"] == "pass":
            controls.append(name)
    return {
        "cases": len(inputs),
        "populated": sum(v not in (None, [], {}, "") for v in refs),
        "state": review["state"],
        "reason": review["reason"],
        "control_pass": " ".join(controls),
    }


def verify(output, seeds=(42,)):
    RDLogger.DisableLog("rdApp.*")
    counts = Counter()
    with output.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames="task_id stage seed rdkit openness source cases populated state reason control_pass".split(),
        )
        writer.writeheader()
        for seed in seeds:
            for key in ACTIVE:
                for stage in ("P0", "P1", "P2"):
                    if stage != "P0" and (key, stage) not in TURNS:
                        continue
                    entry = dict(
                        task_id=key,
                        stage=stage,
                        seed=seed,
                        rdkit=rdBase.rdkitVersion,
                        openness=TASKS[key]["openness"],
                        source="v2" if key in REPAIRS else "v1",
                    )
                    try:
                        with contextlib.redirect_stdout(io.StringIO()):
                            entry.update(exercise(key, stage, seed))
                    except Exception as e:
                        entry.update(state="infra", reason=f"{type(e).__name__}: {str(e)[:110]}")
                    writer.writerow(entry)
                    counts[entry["state"]] += 1
                    stream.flush()
    return counts


if __name__ == "__main__":
    output = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE / "reference_audit.csv"
    old = Path.cwd()
    with tempfile.TemporaryDirectory() as tmp:
        try:
            os.chdir(tmp)
            summary = verify(output, tuple(map(int, sys.argv[2:])) or (42, 43, 44))
            print(summary)
            with output.open(encoding="utf-8-sig", newline="") as f:
                leaks = [
                    (r["task_id"], r["stage"], r["seed"], r["control_pass"])
                    for r in csv.DictReader(f)
                    if r["control_pass"]
                ]
            if summary["fail"] or summary["infra"] or leaks:
                raise SystemExit(f"Audit failed. Accepted controls: {leaks}")
        finally:
            os.chdir(old)
