"""Freeze/check the actual v2 reference dispatch, dependencies and validation evidence."""

import argparse
import csv
import hashlib
import inspect
import json
import sys
from collections import Counter
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
# The r1 digest is part of the original generation plans. Keep that binding
# immutable even though new execution evidence uses r2.
RELEASE = HERE / "reference_release.json"
CURRENT_RELEASE = HERE / "reference_release_r2.json"
PACKAGE = HERE / "package.json"
R1_ARCHIVE = ROOT / "runs/MolViBench-v2.0.1-ref-r1.zip"
R1_DIGEST = "59b5c4384e801f6f10006af3985e626e735aef06a16fee0e416cd42a320ab033"
QUESTIONS = ROOT / "data/questions_v2"


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def read(file):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, strict=True))


def build():
    from evaluate.v2.catalog import ACTIVE, TASKS, path
    from evaluate.v2.references import REPAIRS
    from audit.v2.manifest import build as manifest
    from audit.v2.known import check
    from audit.v2.challenges import check as challenges

    release = json.loads((QUESTIONS / "release.json").read_text())
    if len(ACTIVE) != release["active"] or any(
        sha(QUESTIONS / k) != v for k, v in release["sha256"].items()
    ):
        raise ValueError("Unverified question release")
    literal = check()
    probes = list(challenges())
    if (
        literal != read(HERE / "known_checks.csv")
        or probes != read(HERE / "challenge_checks.csv")
        or any(r["actual"] != r["expected"] for r in probes)
    ):
        raise ValueError("Outdated validation evidence")
    fixed = Counter(r["task_id"] for r in literal)
    rows = manifest()
    if set(ACTIVE) != {r["task_id"] for r in rows}:
        raise ValueError("Incomplete inventory")
    routes = {}
    files = set((ROOT / "evaluate/v2").glob("*.py"))
    files.update((ROOT / "evaluate").glob("*.py"))
    files.update(
        f for f in (ROOT / "evaluate/inputs").glob("*") if f.is_file() and not f.name.startswith(".")
    )
    files.update(
        [ROOT / "requirements.txt", ROOT / "evaluate/test_molecules.json", QUESTIONS / "release.json"]
    )
    files.update(QUESTIONS / k for k in release["sha256"])
    files.update(
        ROOT / k
        for k in (
            "task_data.py",
            "data/retired.json",
            "audit/known_cases.py",
            "audit/task_changes.csv",
            "audit/v2/manifest.py",
            "data/questions_v2/README.md",
        )
    )
    files.update(
        HERE / name
        for name in (
            "reference_audit.csv",
            "known_checks.csv",
            "challenge_checks.csv",
            "known.py",
            "challenges.py",
            "verify.py",
            "manifest.csv",
        )
    )
    for row in rows:
        k = row["task_id"]
        for i in range(int(TASKS[k]["followup_count"]) + 1):
            stage = f"P{i}"
            expected = "await_preference" if stage < TASKS[k]["goal_stage"] else "reference_pass"
            if row[stage] != expected:
                raise ValueError(f"Unexpected reference state {k} {stage}")
        if row["reference_base"] != ("v2" if k in REPAIRS else "v1"):
            raise ValueError(f"Stale reference audit {k}")
        # Even an overridden task may use a legacy helper or legacy fixture inference.
        files.add(path(k))
        fn = REPAIRS.get(k)
        source = Path(inspect.getfile(fn)).resolve() if fn else path(k)
        routes[k] = dict(
            source=source.relative_to(ROOT).as_posix(),
            function=fn.__name__ if fn else "level_function",
            literal_assertions=fixed[k],
            goal_stage=TASKS[k]["goal_stage"],
        )
    parent = verify_r1()
    changed = {rel for rel, digest in parent["sha256"].items() if sha(ROOT / rel) != digest}
    if changed != {"evaluate/v2/checks.py", "evaluate/v2/conditional.py"} or routes != parent["tasks"]:
        raise ValueError("Unexpected changes outside the L4Q6 correction")
    if {p.relative_to(ROOT).as_posix() for p in files} != set(parent["sha256"]):
        raise ValueError("Unexpected changes to reference inventory")
    files.update({RELEASE, ROOT / "tests/test_l4q6_reference_v2.py"})
    return dict(
        edition="MolViBench-references-v2.0.1-r2",
        parent=parent["edition"],
        revisions={"L4Q6": {"P0": "Formal H2 addition at one nonaromatic double bond. P1 unchanged."}},
        questions=release["edition"],
        tasks=routes,
        sha256={f.relative_to(ROOT).as_posix(): sha(f) for f in sorted(files)},
    )


def verify_r1(archive=R1_ARCHIVE):
    """Check the original sealed contents in place, without importing archived code."""
    if sha(RELEASE) != R1_DIGEST:
        raise ValueError("Historical r1 binding changed")
    data = json.loads(RELEASE.read_text())
    with ZipFile(archive) as z:
        if z.read(RELEASE.relative_to(ROOT).as_posix()) != RELEASE.read_bytes():
            raise ValueError("Historical archive manifest mismatch")
        for rel, expected in data["sha256"].items():
            if hashlib.sha256(z.read(rel)).hexdigest() != expected:
                raise ValueError(f"Historical reference mismatch {rel}")
    return data


def verify():
    data = json.loads(CURRENT_RELEASE.read_text())
    if sha(RELEASE) != R1_DIGEST or data["edition"] != "MolViBench-references-v2.0.1-r2":
        raise ValueError("Unexpected release or parent")
    package = json.loads(PACKAGE.read_text())
    if sha(CURRENT_RELEASE) != package["reference_sha256"]:
        raise ValueError("Reference manifest mismatch")
    if set(package["files"]) != {
        "evaluate/__init__.py", "evaluate/prompts.py", "generation_prompts.py", "export_prompts.py"
    }:
        raise ValueError("Unexpected generation modules")
    data["sha256"].update(package["files"])
    for rel, expected in data["sha256"].items():
        if sha(ROOT / rel) != expected:
            raise ValueError(f"Reference release mismatch {rel}")
    if set(data["tasks"]) != {r["task_id"] for r in read(QUESTIONS / "active.csv")}:
        raise ValueError("Task set mismatch")
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze", action="store_true", help="Create a new seal, never overwrite")
    parser.add_argument("--archive", type=Path, help="Write a new local source snapshot")
    parser.add_argument("--r1", action="store_true", help="Verify the original archived r1 files")
    args = parser.parse_args()
    if args.r1:
        if args.archive or args.freeze:
            parser.error("--r1 checks the existing snapshot only")
        data = verify_r1()
        print(data["edition"], len(data["tasks"]), "tasks", len(data["sha256"]), "files", sha(RELEASE))
        sys.exit()
    if args.freeze:
        data = build()
        with CURRENT_RELEASE.open("x", encoding="utf-8") as stream:
            json.dump(data, stream, indent=2)
            stream.write("\n")
    data = verify()
    if args.archive:
        with ZipFile(args.archive, "x", compression=ZIP_DEFLATED) as z:
            for rel in data["sha256"]:
                z.write(ROOT / rel, rel)
            z.write(CURRENT_RELEASE, CURRENT_RELEASE.relative_to(ROOT))
            z.write(PACKAGE, PACKAGE.relative_to(ROOT))
            z.write(__file__, "audit/v2/seal.py")
    print(data["edition"], len(data["tasks"]), "tasks", len(data["sha256"]), "files", sha(CURRENT_RELEASE))
