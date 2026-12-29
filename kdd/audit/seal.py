"""Check task coverage, reference implementations and recorded verification evidence."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
MANIFEST = HERE / "reference_release.json"
REFERENCE_CHECKS = HERE / "reference_checks.csv"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, strict=True))


def build():
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    from evaluate.catalog import ACTIVE, TASKS, TURNS
    from evaluate.references import source_for
    from audit.known import check
    from audit.challenges import check as challenges

    data = ROOT / "data"
    meta = json.loads((data / "release.json").read_text())
    if (len(ACTIVE) != meta["active"] or len(read(data / "questions.csv")) != len(ACTIVE)
            or any(sha(data / k) != v for k, v in meta["sha256"].items())):
        raise ValueError("Task inventory mismatch")
    pairs = {(k, "P0") for k in ACTIVE} | set(TURNS)
    if pairs != {(k, f"P{i}") for k in ACTIVE
                 for i in range(int(TASKS[k]["followup_count"]) + 1)}:
        raise ValueError("Incomplete conversation")
    literal = check()
    probes = list(challenges())
    if (literal != read(HERE / "known_checks.csv")
            or probes != read(HERE / "challenge_checks.csv")
            or any(r["actual"] != r["expected"] for r in probes)):
        raise ValueError("Check results differ from the recorded evidence")
    counts = Counter(r["task_id"] for r in literal)
    routes = {}
    for key in ACTIVE:
        source, function = source_for(key)
        if not (ROOT / source).is_file():
            raise ValueError(f"Missing reference for {key}")
        routes[key] = dict(source=source, function=function, goal_stage=TASKS[key]["goal_stage"],
                           literal_assertions=counts[key])
    expected = {(k, stage, str(seed)) for k, stage in pairs for seed in (42, 43, 44)}
    for row in read(REFERENCE_CHECKS):
        k, stage, seed = (row[field] for field in ("task_id", "stage", "seed"))
        if (k, stage, seed) not in expected:
            raise ValueError(f"Unexpected or duplicate reference check for {k}, {stage}, {seed}")
        expected.remove((k, stage, seed))
        state = "unverified" if stage < routes[k]["goal_stage"] else "pass"
        if (row["source"] != routes[k]["source"] or row["openness"] != TASKS[k]["openness"]
                or row["control_pass"] or row["state"] != state):
            raise ValueError(f"Inconsistent evidence for {k}, {stage}, {seed}")
    if expected:
        raise ValueError("Reference checks missing")
    files = {REFERENCE_CHECKS, ROOT / "requirements.txt", data / "release.json",
             HERE / "known_checks.csv", HERE / "challenge_checks.csv",
             ROOT / "answer_extraction.py", ROOT / "generation_prompts.py", ROOT / "export_prompts.py"}
    files.update(data / k for k in meta["sha256"])
    for folder in ("evaluate", "solutions", "audit"):
        files.update((ROOT / folder).rglob("*.py"))
    files.update(f for f in (ROOT / "evaluate/inputs").glob("*")
                 if f.is_file() and not f.name.startswith("."))
    return dict(tasks=routes, sha256={p.relative_to(ROOT).as_posix(): sha(p) for p in sorted(files)})


def verify():
    release = json.loads(MANIFEST.read_text())
    if build() != release:
        raise ValueError("Reference files or validation evidence changed")
    return release


if __name__ == "__main__":
    print("Verified reference implementations for", len(verify()["tasks"]), "tasks.")
