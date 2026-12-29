"""Score single-input program outputs against the direct chemistry questions (RQ3)."""

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

from rdkit import Chem, rdBase
from reproduce import ROOT, check, read

BENZENE = {"L2Q9", "L2Q10", "L2Q11"}


def records(name):
    return [json.loads(line) for line in (ROOT / name).read_text(encoding="utf-8").splitlines()]


def molecules(values):
    """Canonical structures with multiplicity, accepting a single product as a string."""
    values = [values] if isinstance(values, str) else values
    if not isinstance(values, list):
        return None
    result = Counter()
    parser = Chem.SmilesParserParams()
    parser.parseName = False
    parser.allowCXSMILES = False
    for item in values:
        if isinstance(item, dict):
            item = item.get("smiles")
        if not isinstance(item, str) or not item.strip():
            return None
        with rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(item, parser)
        if mol is None or not mol.GetNumAtoms():
            return None
        result[Chem.MolToSmiles(mol, isomericSmiles=True)] += 1
    return result


def correct(question, value):
    expected = question["example_answer"]
    if type(expected) in (bool, int) or question["task_id"] == "L1Q2":
        return type(value) is type(expected) and value == expected
    if question["task_id"] == "L5Q14" and isinstance(value, list) and all(type(x) is bool for x in value):
        library = question["args"][0]
        if len(library) != len(value):
            return False
        value = [s for s, keep in zip(library, value) if keep]
    target = molecules(expected)
    check(target is not None, "Invalid target structure")
    return molecules(value) == target


def compare():
    models = [r["configuration"] for r in read("results/configurations.csv") if r["main"] == "1"]
    key = records("audit/transfer_pilot/answer_key.jsonl")
    cases = {r["case_id"]: r for r in key}
    questions = records("audit/transfer_pilot/chemistry.jsonl")
    check(len(cases) == len(key) == len(questions), "Duplicate or missing question")
    check(
        {r["case_id"]: r["task_id"] for r in questions} == {k: q["task_id"] for k, q in cases.items()},
        "Mismatched direct questions and answer key",
    )
    direct = {}
    for r in read("results/outcomes.csv"):
        if r["scope"] != "chemistry":
            continue
        m, k = r["configuration"], r["case_id"]
        check(m in models and r["task_id"] == cases[k]["task_id"], "Unmatched direct answer")
        check((m, k) not in direct and r["primary"] in ("0", "1"), "Invalid direct decision")
        direct[m, k] = int(r["primary"])
    local = {m for m, _ in direct}
    check(set(direct) == {(m, k) for m in local for k in cases}, "Incomplete direct answers")
    programs = {}
    for r in records("results/qa_program_outputs.jsonl"):
        m, k = r["configuration"], r["case_id"]
        check((m, k) not in programs and ("value" in r) != ("error" in r), "Invalid program output")
        check(r["binding"] != "default" or cases[k]["task_id"] in BENZENE, "Unexpected default binding")
        programs[m, k] = "value" in r and correct(cases[k], r["value"])
    check(set(programs) == {(m, k) for m in models for k in cases}, "Incomplete program outputs")
    reduced = [k for k, q in cases.items() if q["task_id"] not in BENZENE]
    rows = []
    for m in models:
        rows.append(
            {
                "configuration": m,
                "questions": len(cases),
                "direct": sum(direct[m, k] for k in cases) if m in local else "",
                "via_code": sum(programs[m, k] for k in cases),
                "questions_excluding_benzene": len(reduced),
                "direct_excluding_benzene": sum(direct[m, k] for k in reduced) if m in local else "",
                "via_code_excluding_benzene": sum(programs[m, k] for k in reduced),
            }
        )
    return rows


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, help="New path for model-level counts")
    args = cli.parse_args()
    rows = compare()
    if args.out:
        with args.out.open("x", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    for suffix in ("", "_excluding_benzene"):
        hosted = [r["via_code" + suffix] for r in rows if r["direct"] == ""]
        print(
            f"{rows[0]['questions' + suffix]} questions, hosted programs {min(hosted)} to {max(hosted)} correct"
        )
        for r in rows:
            n = r["direct" + suffix]
            if n != "":
                print(
                    r["configuration"],
                    "direct",
                    n,
                    "via code",
                    r["via_code" + suffix],
                    "hosted models scoring higher than direct",
                    sum(x > n for x in hosted),
                    "of",
                    len(hosted),
                )
