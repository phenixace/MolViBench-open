"""Reconcile historical prompt eligibility and current self-tests, without requesting predictions."""

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, strict=True))


def build():
    versions = read(HERE.parents[1] / "data/questions_v2/questions.csv")
    archive = {r["task_id"]: r for r in read(HERE.parent / "task_changes.csv")}
    probes = defaultdict(dict)
    for item in read(HERE / "reference_audit.csv"):
        key = item["task_id"], item["stage"]
        if (
            item["seed"] in probes[key]
            or item["control_pass"]
            or item["state"] not in {"pass", "unverified"}
        ):
            raise ValueError(f"Invalid or duplicate probe {key}")
        probes[key][item["seed"]] = item
    reasons = {
        "all cases verified": "reference_pass",
        "fixed target verified, computation needs inspection": "inspect_program",
        "additional user constraints need review": "inspect_followup",
        "user preference not supplied": "await_preference",
    }
    rows = []
    for q in versions:
        key = q["task_id"]
        if q["status"] != "active":
            continue
        rec = {k: q[k] for k in ("task_id", "openness", "goal_stage", "cn_changed", "en_changed")}
        for lang in ("en", "cn"):
            action = archive[key][lang + "_action"]
            if action not in ("reuse_prediction", "regenerate"):
                raise ValueError((key, action))
            rec[lang + "_p0"] = (
                "changed_prompt"
                if q[lang + "_changed"] == "1"
                else ("historical_prompt_mismatch" if action == "regenerate" else "check_reuse")
            )
        for i in range(int(q["followup_count"]) + 1):
            stage = "P" + str(i)
            items = probes.pop((key, stage))
            if set(items) != {"42", "43", "44"}:
                raise ValueError(f"Incomplete seeds {key} {stage}")
            states = {reasons.get(v["reason"], "inspect_followup") for v in items.values()}
            if any(
                (v["state"] == "pass") != (v["reason"] == "all cases verified") for v in items.values()
            ):
                raise ValueError(f"Inconsistent self-test state {key} {stage}")
            rec[stage] = next(iter(states)) if len(states) == 1 else "seed_dependent"
            rec["reference_base"] = items["42"]["source"]
        rows.append(rec)
    if probes:
        raise ValueError("Unexpected task or stage")
    return rows


def rerun_plan(rows):
    """Minimum request set when all eligible conversations are recoverable."""
    release = json.loads((HERE.parents[1] / "data/questions_v2/release.json").read_text())
    all_ids = [r["task_id"] for r in rows]
    if len(set(all_ids)) != len(all_ids) or len(all_ids) != release["active"]:
        raise ValueError("Incomplete question inventory")
    return {
        "edition": release["edition"],
        "sha256": {k: release["sha256"][k] for k in ("active.csv", "followups.csv")},
        "new_configuration_p0": all_ids,
        "same_configuration_minimum_p0": {
            lang: [r["task_id"] for r in rows if r[lang + "_p0"] != "check_reuse"]
            for lang in ("en", "cn")
        },
        "followups": {stage: [r["task_id"] for r in rows if r.get(stage)] for stage in ("P1", "P2")},
    }


if __name__ == "__main__":
    rows = build()
    fields = (
        "task_id openness goal_stage cn_changed en_changed en_p0 cn_p0 reference_base P0 P1 P2".split()
    )
    with (HERE / "manifest.csv").open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (HERE / "rerun.json").write_text(json.dumps(rerun_plan(rows), indent=2) + "\n", encoding="utf-8")
    for name in ("en_p0", "cn_p0", "P0", "P1", "P2"):
        print(name, Counter(r[name] for r in rows if name in r))
