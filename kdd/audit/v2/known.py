"""Literal regression examples. No expected value comes from running the program being graded."""

import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

from audit.known_cases import EXAMPLES
from evaluate.v2.catalog import ACTIVE, SALT, cases
from evaluate.v2.checks import primitive
from evaluate.v2.references import reference


def examples():
    for level, rows in EXAMPLES.items():
        for q, args, expected in rows:
            key = f"L{level}Q{q}"
            if key not in ACTIVE or key == "L3Q52":
                continue
            if key in {"L5Q12", "L5Q14", "L5Q15"}:
                expected = [item["smiles"] for item in expected]
            yield key, args, (), expected
    yield "L3Q52", cases("L3Q52")[0], (), ["alcohol", "oxidation"]
    yield "L3Q52", cases("L3Q52")[2], (), []
    yield "L3Q37", ("C=C[O-]", "[CH2-]C=O"), (), True
    yield "L3Q37", ("CC(=O)C", "CC(O)=C"), (), False
    yield "L4Q16", ("CC(N)=O",), ("matched",), False
    yield "L4Q16", ("CCN",), ("product",), "CC[N+](=O)[O-]"
    yield "L5Q7", ("C1CCC1",), ("formula",), "C4H8"
    yield "L3Q56", cases("L3Q56")[0], ("product",), "CC(=O)Nc1ccncc1"
    yield "L1Q23", (SALT,), (), False
    yield "L1Q25", ("CC(O)C(O)C",), (), 2
    yield "L1Q37", ("CCO", "CO"), (), [1, 2]
    yield "L1Q37", ("CCO", "N"), (), []
    yield "L1Q43", ("CC(=O)O",), (), ["hydroxyl", "carboxyl"]
    yield "L1Q43", ("CC(=O)C",), (), ["ketone"]
    yield "L2Q61", ("C=C",), ("edge_attr",), [2, 2]
    yield "L2Q61", ("[NH4+]",), ("node_features", 0, 2), 1
    yield "L2Q62", cases("L2Q62")[0], (0, "correspondence"), [{"reactant_index": 2, "map_number": 7}]
    yield "L2Q70", cases("L2Q70")[-1], (), [0, None, 0, 1]
    yield "L3Q1", ("CCO",), ("products",), ["CCCl"]
    yield "L3Q2", ("CC(=O)O", "CCO"), ("products",), ["CCOC(C)=O"]
    yield "L3Q3", ("CC(=O)O", "CCN"), ("products",), ["CCNC(C)=O"]
    yield "L3Q6", ("CCCl", "O"), (), "CCO"
    yield "L3Q22", cases("L3Q22")[2], (), [["CC(=O)O", "CCO"]]
    yield "L3Q23", cases("L3Q23")[0], (), {"hydrolysis": [["CC(=O)O", "CCO"]]}
    yield "L3Q24", (["[Na+]"], ["[Na]"]), (), False
    yield "L3Q24", (["O", "O"], ["O"]), (), False
    yield "L3Q24", (["C=C", "[H][H]"], ["CC"]), (), True
    yield "L3Q25", cases("L3Q25")[0], (), True
    yield "L3Q25", cases("L3Q25")[1], (), False
    yield "L3Q44", cases("L3Q44")[0], (), {"oxidation": [["CC=O"]], "hydrolysis": []}
    yield "L3Q45", cases("L3Q45")[1], (), ["hydroxyl", "nitrogen"]
    yield "L3Q46", cases("L3Q46")[3], (), {"oxygen": [[0], [3]], "carbonyl": []}
    yield "L4Q3", ("CCN",), ("product",), "CCNC(C)=O"
    yield "L4Q3", ("CCC",), ("matched",), False
    yield "L4Q59", cases("L4Q59")[0], (), dict(valid=2, repaired=2, failed=1)
    yield "L4Q63", (["CCO", "OCC", "invalid"],), ("rows", 0, "SMILES"), "CCO"
    yield "L4Q63", ([],), ("header",), ["SMILES", "MW", "LogP", "TPSA", "QED"]
    yield "L4Q68", ("CCO", "CCN"), ("common",), "CC"
    yield "L5Q2", ("CO",), (), ["CCO", "NCO", "OCCl", "OCF", "OCO"]
    yield "L5Q9", ("CO",), (), ["OCBr", "OCCl", "OCF", "OCI"]
    yield "L5Q18", (["CO", "CCN", "CCN"], {"oxygen": "[#8]"}), (), ["CCN", "CCN"]
    yield "L5Q38", (["CCO", "OCC", "invalid"],), ("scaffold_diversity_index",), 0.5
    yield "L5Q56", cases("L5Q56")[0], ("best", "delta"), 3.0
    yield "L5Q64", cases("L5Q64")[0], ("inside",), [True, False, True]
    # Additional out-of-fixture illustrations for the reference release.
    yield "L1Q11", ("CCC",), (), 0.0
    yield "L1Q13", ("C",), (), "InChI=1S/CH4/h1H4"
    yield "L1Q53", ("CC(O)F",), (), [[1, "?"]]
    yield "L1Q57", ("C[Na]",), (), {"0": None, "1": None}
    yield "L1Q63", ("*C",), (), {"0": None, "1": "SP3"}
    yield "L2Q2", ("CCO", "OCC"), (), 1.0
    yield "L2Q3", ("CCO", "OCC"), (), 1.0
    yield "L2Q6", ("CCO", "OCC"), (), 0
    yield "L2Q65", ("[*:1]C", {1: ["O", "N"]}), (), ["CN", "CO"]
    yield "L2Q66", ("OCC", ["CO", "CCO", "OCC"], 2), (), [{"smiles": "CCO", "similarity": 1.0}] * 2
    yield "L2Q72", ("COC", "[#6]"), (), [[0], [2]]
    for q, args, expected in [
        (7, ("CCCCO",), "CCCC=O"),
        (8, ("CCC=O",), "CCC(=O)O"),
        (9, ("CCC(=O)O",), "CCCO"),
        (10, ("CCC(=O)CC",), "CCC(O)CC"),
        (11, ("CCO",), "C=C"),
        (12, ("CC=CC",), "CCCC"),
        (13, ("C=C",), "ClCCCl"),
        (14, ("CC#C",), "C=CC"),
        (15, ("CC#C",), "CCC"),
        (16, ("c1ccccc1", "CCCl"), "CCc1ccccc1"),
        (17, ("c1ccccc1", "CCC(=O)Cl"), "CCC(=O)c1ccccc1"),
        (18, ("CCO", "CBr"), "CCOC"),
        (19, ("C=CC=C", "C=C"), "C1=CCCCC1"),
        (20, ("CC(=O)O", "CO"), "COC(C)=O"),
        (21, ("CC(=O)O", "CN"), "CNC(C)=O"),
        (26, ("CC",), "CCCl"),
        (27, ("c1ccccc1",), "Brc1ccccc1"),
        (28, ("CC=O", "CN"), "CNC(C)O"),
        (29, ("CCBr",), "C=C"),
        (60, ("Brc1ccccc1", "OB(O)c1ccccc1"), "c1ccc(-c2ccccc2)cc1"),
        (61, ("[NH3+]CCN=[N+]=[N-]", "C#C"), "[NH3+]CCn1ccnn1"),
        (62, ("Brc1ccccc1", "CCN"), "CCNc1ccccc1"),
    ]:
        yield f"L3Q{q}", args, (), [expected]
    yield "L3Q64", ("C=CC(=O)N", "NC(CS)C(=O)O"), ("product",), ["NC(=O)CCSCC(N)C(=O)O"]
    generated = (["", "CCO", "OCC", "CCN"], ["OCC"])
    for metric, expected in [("validity", 0.75), ("uniqueness", 0.6667), ("novelty", 0.5)]:
        yield "L3Q72", generated, (metric,), expected
        yield "L5Q62", generated, ("metrics", metric), expected
    yield "L4Q11", ("C" * 21,), ("empty_scaffold",), True
    yield "L4Q11", ("C" * 15 + "c1ccccc1",), ("product",), "c1ccccc1"
    yield "L4Q17", ("CC(=O)Oc1ccccc1",), ("formula_alcohol",), "C6H6O"
    yield "L4Q17", ("CC(=O)Oc1ccccc1",), ("formula_acid",), "C2H4O2"
    yield "L4Q23", ("c1ccncc1",), (), None
    yield "L4Q23", ("c1ccccc1",), ("num_products",), 3
    yield "L4Q23", ("c1ccccc1-c1ccccc1",), ("num_products",), 6
    yield "L4Q35", ("C=C",), ("product",), "C1=CCCCC1"
    yield (
        "L4Q72",
        ("[*:1]C([*:2])[*:3]", {1: ["F"], 2: ["Cl"], 3: ["Br"]}),
        ("top_k", 0, "smiles"),
        "FC(Cl)Br",
    )


def check():
    rows = []
    for key, args, path, expected in examples():
        actual = primitive(reference(key, args))
        for field in path:
            actual = actual[field]
        if actual != expected or type(actual) is not type(expected):
            raise AssertionError((key, args, path, expected, actual))
        rows.append(
            dict(
                task_id=key,
                args=json.dumps(args),
                field=json.dumps(path),
                expected=json.dumps(expected),
                actual=json.dumps(actual),
            )
        )
    return rows


if __name__ == "__main__":
    rows = check()
    with (HERE / "known_checks.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows), "literal checks,", len({r["task_id"] for r in rows}), "tasks")
