"""Summarize complete trajectories for one generation run. No imputation across turns."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

from .catalog import ACTIVE, EDITION, TASKS, TURNS
from .runner import report

STAGES = ("P0", "P1", "P2")


def stratify(rows):
    return {
        "all": report(rows),
        **{label: report([r for r in rows if r["openness"] == label]) for label in ("O1", "O2", "O3")},
    }


def summarize(reports):
    if len(reports) != 3 or {r["stage"] for r in reports} != set(STAGES):
        raise ValueError("Expected one file per stage")
    fields = ("edition", "release_sha256", "v2_code_sha256", "run_id", "seed", "rdkit")
    metadata = {k: reports[0][k] for k in fields}
    if not metadata["run_id"] or any(r[k] != metadata[k] for k in fields for r in reports):
        raise ValueError("Different or missing run identity, version or seed")
    if (
        metadata["edition"] != "questions_v2"
        or metadata["release_sha256"]
        != hashlib.sha256((EDITION / "release.json").read_bytes()).hexdigest()
    ):
        raise ValueError("Different question release")
    rows = {}
    for data in reports:
        stage = data["stage"]
        expected = {k for k in ACTIVE if stage == "P0" or (k, stage) in TURNS}
        items = data["tasks"]
        if len(items) != len(expected) or {r["task_id"] for r in items} != expected:
            raise ValueError(
                "Incomplete or duplicate inventory. Represent missing files explicitly as infra."
            )
        report(items)
        for row in items:
            k = row["task_id"]
            if stage != row["stage"] or row["openness"] != TASKS[k]["openness"]:
                raise ValueError("Mismatched task metadata")
            rows[k, stage] = row
    by_stage = {}
    transitions = {}
    final = []
    for i, stage in enumerate(STAGES):
        stage_rows = [rows[k, stage] for k in ACTIVE if (k, stage) in rows]
        ready = [r for r in stage_rows if stage >= TASKS[r["task_id"]]["goal_stage"]]
        by_stage[stage] = dict(
            total=len(stage_rows),
            await_preference=len(stage_rows) - len(ready),
            specified=stratify(ready),
        )
        final.extend(r for r in ready if TASKS[r["task_id"]]["followup_count"] == str(i))
        if i:
            previous = STAGES[i - 1]
            pairs = Counter()
            for row in ready:
                k = row["task_id"]
                if previous >= TASKS[k]["goal_stage"]:
                    pairs[rows[k, previous]["state"] + "->" + row["state"]] += 1
            transitions[previous + "->" + stage] = dict(both_specified=sum(pairs.values()), counts=pairs)
    if len(final) != len(ACTIVE):
        raise ValueError("Every task needs a specified final turn")
    return dict(
        **metadata,
        stages=by_stage,
        final_per_task=stratify(final),
        final_by_stage=Counter(r["stage"] for r in final),
        transitions=transitions,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reports", type=Path, nargs=3)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    result = summarize([json.loads(p.read_text()) for p in args.reports])
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print(result["final_per_task"]["all"])
