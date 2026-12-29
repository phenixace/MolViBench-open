"""The evaluator and the review tools share one task inventory and fixture source."""

import csv
from copy import deepcopy
from functools import lru_cache
from pathlib import Path

from evaluate.fixtures import AMIDE, REVERSE, STEREO_TASKS, stereo_pairs, task_cases
from evaluate.scaffold_controls import extra_cases
from evaluate.molecules import (
    MOLECULE_ACTIVITIES, MOLECULE_LABELS, MOLECULE_LIBRARY, MOLECULE_PAIRS,
    SUBSTRUCTURE_SMARTS, stratified_sample,
)

ROOT = Path(__file__).resolve().parents[1]
EDITION = ROOT / "data"


def read(name):
    with (EDITION / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, strict=True))


TASKS = {row["task_id"]: row for row in read("questions.csv")}
TURNS = {(row["task_id"], row["stage"]): row for row in read("followups.csv")}
ACTIVE = tuple(k for k, row in TASKS.items() if row["status"] == "active")


def prompt(key, lang="en", stage="P0"):
    """Return only the user utterances available up through stage."""
    if key not in ACTIVE or lang not in ("cn", "en") or stage not in ("P0", "P1", "P2"):
        raise ValueError((key, lang, stage))
    row = TASKS[key]
    if int(stage[1]) > int(row["followup_count"]):
        raise ValueError(f"Undefined turn: {key} {stage}")
    return [row["p0_" + lang]] + [TURNS[key, f"P{i}"][lang] for i in range(1, int(stage[1]) + 1)]


def path(key):
    row = TASKS[key]
    return ROOT / "solutions" / ("level" + row["level"]) / ("temp" + row["question"] + ".py")


def singles(*smiles):
    return [(s,) for s in smiles]


AROM = "c1ccccc1"
ASP = "CC(=O)Oc1ccccc1C(=O)O"
SALT = "[NH4+].[Cl-]"
MESO = "C[C@H](O)[C@H](O)C"
LIB = [
    "CCO",
    AROM,
    "CC(=O)O",
    "c1ccncc1",
    "Oc1ccccc1",
    "CCCC",
    "CCN",
    "Fc1ccccc1",
    "CCOC",
    "CCCO",
    "COc1ccccc1",
    "Cc1ccccc1",
]
LIB2 = [
    "CC(=O)N",
    "CCO",
    ASP,
    "CC(C)O",
    "CCCCl",
    "CCN",
    "Cc1ccccc1",
    "CCOc1ccccc1",
    "NCCN",
    "CCOC",
    "O=C(O)c1ccccc1",
    "C1CCCCC1",
]
HIGHPOLAR = "OCC(O)C(O)C(O)C(O)C(O)CO"
ALERTS = {"halogen": "[F,Cl,Br,I]", "hydroxyl": "[OX2H]", "nitrogen": "[#7]"}
PATTERNS = {"oxygen": "[#8]", "carbonyl": "[C](=O)"}
TRANSFORMS = {
    "oxidation": "[CH2:1][OH:2]>>[CH:1]=[O:2]",
    "hydrolysis": "[C:1](=[O:2])[O:3][C:4]>>[C:1](=[O:2])O.[O:3][C:4]",
}
CSV_ROWS = [
    ("CCO", "OCC", "invalid", AROM, "C[C@@H](O)F", "C[C@H](O)F"),
    ("invalid", "C1CC"),
    (),
    ("CC(=O)O", "CCO", "CCN"),
]
DIRECT = {
    "L1Q1": singles("CCO", "CCl", "[2H]CO", "CC(=O)O"),
    "L1Q23": singles("CCO", "[NH4+]", SALT, "[NH3+]CC(=O)[O-]", "CC(=O)[O-]"),
    "L1Q30": singles(MESO, "C[C@@H](F)O", "CCO", "C[C@H](O)[C@@H](O)C"),
    "L1Q37": [("OCCO", "CO"), ("CCO", "N"), ("CC(=O)O", "C(=O)O"), ("CCC", "CC")],
    "L1Q47": singles("CCO", "CCS", "CSSC", "S=C=S"),
    "L1Q53": singles("C[C@H](O)F", "CC(O)F", MESO, "CCO"),
    "L1Q54": singles("C/C=C/C", "CC=CC", "CC=O", "C/C=C\\C"),
    "L1Q61": singles("C1CC", "C(C", "not_smiles", "C(C)(C)(C)(C)C", "", "CCO"),
    "L1Q65": singles("C", "CCO", AROM, "[2H]CO"),
    "L1Q73": singles(ASP, "CCO", "C" * 30),
    "L2Q1": [
        ("CCCCCCO", "CCCCCCN"),
        ("C[C@@H](F)Cl", "C[C@H](F)Cl"),
        ("CCO", "CCCO"),
        ("CCO", "OCC"),
        ("CCO", AROM),
        ("CCCO", "CCO"),
    ],
    **{f"L2Q{i}": [(AROM,), (AROM, "F"), (AROM, "Cl")] for i in (9, 10, 11)},
    "L2Q24": singles("CCCCCC", "CCCOCC", "CCO"),
    "L2Q25": [
        ("CCC", [[0, 0, 0], [1, 0, 0], [1, 1, 0]], xyz)
        for xyz in ([[3, 0, 0], [3, 1, 0], [2, 1, 0]], [[0, 0, 0], [1, 0, 0], [4, 1, 0]])
    ]
    + [
        ("CC", [[0, 0, 0], [1, 0, 0]], [[0, 0, 0], [2, 0, 0]]),
        (
            "CCCC",
            [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]],
            [[-1, 1, 1], [-1, -1, -1], [1, 1, -1], [1, -1, 1]],
        ),
    ],
    "L2Q26": singles("CCCCC", "CCO", "CCCOCC"),
    "L2Q27": singles("CCCCCC", "CCO", "CCCOCC"),
    "L2Q35": [()] * 6,  # independent seeds for a no-argument generator
    "L2Q36": [("CCO", 1000.0), ("CCO", -1000.0), ("CCCCC", 10.0)],
    "L2Q44": singles("CCO", "C[C@H](F)Cl", "CC(=O)O", "C"),
    "L2Q49": [(LIB,), (LIB2,)],
    "L2Q50": [(LIB,), (LIB2,), (["CCO", "CCO", AROM],)],
    "L2Q56": [
        (["Cc1ccccc1", "Oc1ccccc1", "Fc1ccccc1"], AROM),
        (["Cc1ccncc1", "Clc1ccncc1", "Fc1ccncc1"], "c1ccncc1"),
    ],
    "L2Q61": singles("CCO", "COC", AROM, "[NH4+]", "C=C"),
    "L2Q65": [
        ("[*:1]c1ccc([*:2])cc1", {1: ["C", "CC", "O"], 2: ["F", "Cl"]}),
        ("[*:1]CC", {1: ["F", "C"]}),
    ],
    "L2Q69": [
        (["CC(=O)O", "CCC(=O)O"], ["CN", "NCC"], AMIDE),
        (["CC(=O)O", "CC(=O)O"], ["CN", "CN"], AMIDE),
    ],
    "L2Q70": [(LIB, 0.6), (LIB2, 0.7)],
    "L3Q1": singles("CCO", "CCCCO", "CC(C)O"),
    "L3Q2": [("CC(=O)O", "CCO"), ("CCC(=O)O", "CO"), ("CC(=O)O", "CCCO")],
    "L3Q3": [("CC(=O)O", "CCN"), ("CCC(=O)O", "CN"), ("CC(=O)O", "CCCN")],
    "L3Q6": [("CCCl", "O"), ("CCCCl", "O"), ("CC(C)Cl", "O")],
    "L3Q22": [
        (["CC(=O)O", "CCN"], AMIDE),
        (["CCC", "CN"], AMIDE),
        (["CC(=O)OCC"], TRANSFORMS["hydrolysis"]),
    ],
    "L3Q23": [("CC(=O)OCC", REVERSE), ("CC", REVERSE), ("CCC(=O)OC", REVERSE)],
    "L3Q24": [
        (["CC(=O)O", "CCO"], ["CC(=O)OCC", "O"]),
        (["CC(=O)O", "CCO"], ["CC(=O)OCC"]),
        (["[Na+]"], ["[Na]"]),
        (["O", "O"], ["O"]),
        (["[H][H]", "C=C"], ["CC"]),
    ],
    "L3Q26": singles("CCC", "CC(C)C", "CC"),
    "L3Q27": singles(AROM, "Cc1ccccc1", "Oc1ccccc1"),
    "L3Q33": singles("CC(O)F", "CC=CC", "C[C@H](O)C(O)C", "CC(O)C(O)C"),
    "L3Q37": [("CCO", "CCO"), ("C=C[O-]", "[CH2-]C=O"), ("CC(=O)C", "CC(O)=C")],
    "L3Q44": [(s, TRANSFORMS) for s in ("CCO", "CC(=O)OCC", "CCC", "OCCO")],
    "L3Q45": [("CCN", ALERTS), ("NCCO", ALERTS), ("CC", ALERTS), ("CCO", {"test": "O"})],
    "L3Q46": [(s, PATTERNS) for s in ("CCO", "CC(=O)O", "CCC", "OCCO")],
    "L3Q49": singles("CCO", "Oc1ccccc1O", "O=C1C=CC(=O)C=C1", AROM),
    "L3Q54": singles("CCN", "CN", "Nc1ccccc1"),
    "L3Q64": [("C=CC(=O)N", "NC(CS)C(=O)O"), ("CCC(=O)N", "NC(CS)C(=O)O")],
    "L3Q69": singles(ASP, "CCO", "C" * 30),
    "L3Q71": [(LIB,), (LIB2,)],
    "L3Q72": [(["CCO", "OCC", "CCN", "C1CC"], ["CCO"]), (LIB2, LIB)],
    "L4Q10": singles("C1CCCCC1", "CCC", "CC1CCC(C)C1"),
    "L4Q46": singles("CCO", "CCC", "CCCO"),
    "L4Q48": singles("C1CCOC1", "CCC", "C1CCNCC1"),
    "L4Q23": singles(AROM, "CCC", "Cc1ccccc1", "c1ccncc1", "c1ccccc1-c1ccccc1"),
    "L4Q57": [(), (), ()],
    "L4Q72": [
        ("[*:1]c1ccc([*:2])cc1[*:3]", {1: ["C", "CC", "F"], 2: ["O", "N", "Cl"], 3: ["F", "Cl"]}),
        ("[*:1]c1ccc([*:2])cc1[*:3]", {1: ["C"], 2: ["O"], 3: ["F"]}),
    ],
    "L4Q63": [(list(rows),) for rows in CSV_ROWS],  # materialized as input and output paths
    "L4Q68": [("CCO", "COC"), ("CCO", "CCN"), ("CC(C)C", "CCCC"), ("CCO", "OCC")],
    "L4Q70": [([ASP, "CCO", "C" * 30],), (LIB2,)],
    "L5Q2": singles("CO", "CCO", AROM, "CC(C)C"),
    "L5Q4": singles("[OH]", "c1ccccc1", "[#7]"),
    "L5Q5": [(["Cc1ccccc1", "Oc1ccccc1", "Fc1ccccc1"],), (["CCCO", "CCCN", "CCCC"],)],
    "L5Q8": singles("CC(O)F", "C[C@H](O)CC", "CC(O)C(O)C"),
    "L5Q9": singles("CO", "CCO", AROM, "CC(C)C"),
    "L5Q10": [
        (["C[C@H](F)Cl"], ["C[C@@H](F)Cl", "C[C@H](F)Cl", "C[C@@H](F)Cl"]),
        (["CCCCCO"], LIB2 + ["CCCCO", "CCCCCCO", "CCCCCO"]),
        (LIB2, LIB),
    ],
    "L5Q15": [(["C" * 12, "C" * 13, "C" * 14],), (["C" * 14, "C" * 13],), (["CCO", "OCC", "C" * 12],)],
    "L5Q17": [(["CCO", "Oc1ccccc1O", "O=C1C=CC(=O)C=C1"],), (LIB2,)],
    "L5Q18": [(LIB, ALERTS), (["CO", "CC", "CCC"], {"carbon": "[#6]"}), (LIB2, PATTERNS)],
    "L5Q31": [(LIB,), (LIB2,)],
    "L5Q32": [(LIB,), (LIB2,), (["CCO", "CCN"],)],
    "L5Q33": [(LIB + ["C" * 40],), (LIB2,)],
    "L5Q34": [(LIB + [HIGHPOLAR],), (["CO", "CCO", "CN", "CC(=O)O"],)],
    "L5Q36": [(LIB,), (LIB2,), (LIB[:5],)],
    "L5Q37": [(LIB,), (LIB2,), (["CCO", "OCC", "CCN", AROM, "CCCC", "NCCN"],)],
    "L5Q38": [(LIB,), (LIB2,)],
    "L5Q39": [(["CCCCCCC", "CCCCCCCC", "CCO", "CCCO"],), (["CCO", AROM],)],
    "L5Q40": [(LIB,), (LIB2,)],
    "L5Q42": [([AROM, "c1ccncc1", "c1ccc2[nH]ccc2c1"],), ([AROM, "Oc1ccccc1"],)],
    "L5Q48": [("Aromatic ring", "a1aaaaa1"), ("Hydrogen-bond donor", "[O,N;!H0]"), ("Silicon", "[#14]")],
    "L5Q54": [
        (MOLECULE_LIBRARY, MOLECULE_ACTIVITIES, LIB),
        (MOLECULE_LIBRARY[2:], MOLECULE_ACTIVITIES[2:], LIB2),
    ],
    "L5Q55": [(MOLECULE_LIBRARY, MOLECULE_LABELS), (MOLECULE_LIBRARY[2:], MOLECULE_LABELS[2:])],
    "L5Q56": [
        (["Cc1ccccc1", "Oc1ccccc1", "Fc1ccccc1"], [5.0, 4.0, 7.0]),
        (["CCCCC", "CCCCN", "CCCCO"], [0.0, 1.0, 3.0]),
    ],
    "L5Q59": [
        (LIB + ["CCCCCO", "CCCCO"], "CCCCCO", {"MW": [0, 400], "LogP": [-1, 4]}),
        (LIB2, "CCO", {"MW": [0, 40]}),
    ],
    "L5Q61": [("CCO", LIB, {"MW": [0, 400], "LogP": [-1, 4]}), ("CCCO", LIB2, {"MW": [0, 40]})],
    "L5Q60": [
        ("c1ccc([*:1])c([*:2])c1", [["F", "Cl", "O", "N", "C"], ["C(=O)O", "C(=O)N", "F"]]),
        ("c1ccc([*:1])c([*:2])c1", [["F", "Cl"], ["O", "N"]]),
    ],
    "L5Q62": [(["CCO", "OCC"], ["CCN"]), (["CCO", "OCC", "CCN", "C1CC"], ["CCO"]), (LIB2, LIB)],
}
for q in (11, 12, 13, 14, 16, 19, 20):
    DIRECT[f"L5Q{q}"] = [(LIB + [HIGHPOLAR, "C" * 40, ASP],), (LIB2 + ["C" * 13, "C" * 12],)]


@lru_cache(None)
def _cases(key, seed):
    if key in DIRECT:
        return DIRECT[key]
    if key in ("L2Q63", "L4Q64"):
        from rdkit import Chem

        def sdf(items):
            return "".join(Chem.MolToMolBlock(Chem.MolFromSmiles(s)) + "$$$$\n" for s in items)

        if key == "L4Q64":
            return [(sdf(LIB + ["CC(=O)[O-].[Na+]", "C=C(O)C"]),), (sdf(LIB2 + ["CC[NH3+].[Cl-]"]),)]
        return [(sdf(LIB),), (sdf(LIB2),)]
    sampled = stratified_sample(5, seed=seed)
    configured = task_cases(path(key), sampled, 5)
    if configured is None:
        if key in {"L2Q2", "L2Q3", "L2Q6", "L3Q70"}:
            return [tuple(pair) for pair in MOLECULE_PAIRS[:5]]
        if key == "L2Q67":
            return [(pattern, MOLECULE_LIBRARY) for pattern in SUBSTRUCTURE_SMARTS[:5]]
        return [(smiles,) for smiles in sampled]
    result = []
    for args, kwargs in configured:
        if kwargs:
            raise ValueError(f"Unexpected fixture keywords {key}: {kwargs}")
        result.append(tuple(args))
    if len(result) == 1:
        args = result[0]
        if args and isinstance(args[0], list) and len(args[0]) > 3:
            # Keep row-wise labels paired with the input records.
            n = len(args[0])
            result.append(tuple(x[2:] if isinstance(x, list) and len(x) == n else x for x in args))
    return result


def cases(key, seed=42, stage=None):
    """Without a stage expose the full fixture bank for reference diagnostics."""
    if key in STEREO_TASKS:
        return stereo_pairs(stage)
    items = deepcopy(_cases(key, seed))
    if key == "L2Q19":
        # A tetrahedral carbon bonded to four heavy atoms cannot be drawn flat in 3D.
        items.append(("CC(C)(C)C",))
    if stage is not None:
        items.extend(extra_cases(key, stage))
    if stage in ("P1", "P2"):
        items.extend(
            {
                "L1Q57": [("C[Na]",)],
                "L1Q63": [("*C",)],
                "L2Q66": [("CCO", ["OCC", "CCO", "CCN"], 2)],
                "L3Q61": [("[NH3+]CCN=[N+]=[N-]", "C#C")],
                "L3Q72": [(["", "OCC", "CCO", "CCN"], ["CCO"])],
                "L4Q11": [("C" * 21,)],
                "L4Q17": [("CC(=O)Oc1ccccc1",)],
                "L5Q62": [(["", "OCC", "CCO", "CCN"], ["CCO"])],
            }.get(key, ())
        )
    if stage == "P0" and key in ("L2Q70", "L5Q38"):
        # Invalid records only enter the contract at P1. Retain duplicate structures.
        items = [a for a in items if "invalid" not in a[0]]
        items.append((["CCO", "OCC", AROM, AROM, AROM],) + ((0.5,) if key == "L2Q70" else ()))
    return items


DIRECT.update(
    {
        "L1Q42": singles("[Na+]", "[Fe+2]", "C[Si](C)(C)C", "CCO"),
        "L1Q43": singles(
            "CCO",
            "CC(=O)O",
            "OCC(=O)O",
            "CC(=O)C",
            "CC(=O)OC",
            "CC=O",
            "CN",
            "CP(C)C",
            "CS(=O)(=O)C",
            "Fc1ccccc1",
            "CC",
        ),
        "L2Q37": singles("CC(C)O", "CCO", "C"),
        "L2Q38": singles("CC(C)O", "CC(C)(C)C", "C1CCCCC1"),
        "L2Q39": singles("CCO", "CCCO", "CCC", "CCCN"),
        "L2Q40": singles("CCCO", "C=C", "C"),
        "L2Q46": singles("CCCO", "C[C@@H](O)F", AROM),
        "L2Q55": [("CCCCO", "CCCN"), ("CCO", "CCOC"), ("Cc1ccccc1", "Oc1ccccc1")],
        "L2Q62": [
            ("CCO", "[OH:7]>>[Cl:7]"),
            ("CC", "[OH:7]>>[Cl:7]"),
            ("OCC", "[CH2:8][OH:2]>>[CH:8]=[O:2]"),
        ],
        "L2Q66": [("CCO", LIB, 3), ("CCN", LIB2, 6), (AROM, LIB, 2)],
        "L2Q70": [(LIB, 0.6), (LIB2, 0.7), (["CCO", "invalid", "OCC", AROM], 0.5)],
        "L3Q53": singles("CCO>>CC=O", "CC=O>>CCO", "CCO.CC(=O)O>>CC(=O)OCC.O"),
        "L3Q57": [("Cc1ccccc1", "Oc1ccccc1"), ("CCCO", "CCCN"), ("CCO", "c1ccccc1")],
        "L4Q9": singles("CCC", AROM, "Cc1ccccc1"),
        "L4Q12": singles("CCN", "CCO", "CCC", "CCS"),
        "L4Q56": singles("CCO", "C" * 36, "NCCNCCNCCNCCNCCN"),
        "L4Q59": [(["CCO", "C1CC", "C C O", "N", "C(C"],), (["C(", "CCO", "CC(C(C", "CCC)", " "],)],
        "L4Q65": singles("CCO", AROM, "CC(C)C"),
        "L4Q69": singles("CCO", AROM, "Cc1ccccc1"),
        "L4Q74": [(LIB + [HIGHPOLAR, "C" * 40, "Oc1ccccc1O", "CC=O"],), (LIB2,)],
        "L5Q58": singles("CCO", "Cc1ccccc1", "CC(=O)Nc1ccccc1"),
        "L5Q63": [
            (MOLECULE_LIBRARY, MOLECULE_ACTIVITIES),
            (MOLECULE_LIBRARY[2:], MOLECULE_ACTIVITIES[2:]),
        ],
        "L5Q64": [
            ([[1, 1, 0, 0], [1, 0, 0, 0], [1, 1, 1, 0]], [[1, 1, 0, 0], [0, 0, 0, 1], [0, 1, 1, 0]]),
            ([[1, 0, 1], [0, 1, 1], [0, 0, 1]], [[1, 1, 0], [1, 0, 1]]),
        ],
    }
)
for q in (41, 42, 43):
    DIRECT[f"L2Q{q}"] = singles("CCO", AROM, "CC(F)C")
DIRECT.update(
    {
        "L3Q38": [("CC(=O)CC", "CC(O)=CC"), ("CCO", "CCN"), ("CCO", "OCC"), ("CCO", "COC")],
        "L4Q3": singles("CCN", "CCC", "CC(=O)NCCN", "CC(=O)NC", "NCCC(N)C"),
        "L3Q40": singles("CCO", "CCCN", "CC(C)C"),
        "L3Q41": singles("CCCC", "CC=C", "C"),
        "L3Q42": singles("CC(C)N", "CC(C)(C)C", "C1CCCCC1"),
        "L3Q43": singles("C1CCCCC1", "C1CCOC1", "CCC"),
    }
)
DIRECT["L4Q53"] = [(LIB + ["invalid", "Oc1ccccc1O"],), (["CCO", "CCN"],), (["invalid"],)]
DIRECT["L5Q38"].append((["CCO", "OCC", "invalid", AROM, AROM],))
DIRECT.update(
    {
        "L1Q25": singles("CCO", "CC(F)O", "C[C@H](F)O", "CC(O)C(O)C", "CC=CC"),
        "L1Q70": singles(AROM, "C1CCCCC1", "C1CCC2CCCCC2C1", "CCC"),
        "L3Q55": singles("CC(C)(C)OC(=O)Nc1ccccc1", "CNC(=O)OC(C)(C)C", "CN"),
        "L4Q52": singles("CCCCCCCCCC", "CCO", "Cc1ccccc1"),
        "L4Q54": singles("CCO", "CCCCCC", "CC(=O)Oc1ccccc1C(=O)O"),
        "L4Q71": [("CCO", LIB + ["Oc1ccccc1O", "CC=O"]), (AROM, LIB2)],
        "L4Q75": [("CO", LIB + ["OCCO", "CCO"]), ("N", LIB2), ("P", LIB)],
        "L5Q49": [(LIB + ["C" * 40],), (LIB2,)],
        "L5Q51": [(LIB + LIB2,), (LIB2,)],
    }
)

# The final edition supplies actual operands for unconditional transformations.
# Negative branches remain in conditional tasks instead of contradicting P1.
AROMATICS = singles(AROM, "Cc1ccccc1", "Fc1ccccc1", "COc1ccc(Cl)cc1")
CLASS_RULES = {
    "oxidation": "[CH2:1][OH:2]>>[CH:1]=[O:2]",
    "alcohol": "[C:1][OH:2]>>[C:1]=[O:2]",
    "substitution": "[C:1]Cl>>[C:1]O",
}
STEREO_PAIR = "C[C@H](F)Cl"
ACTIVES = [
    "CC(=O)Nc1ccc(OCCOc2ccccc2)cc1",
    "CCOC(=O)c1ccc(C(=O)Nc2ccccc2)cc1",
    "COc1ccc(C(=O)Nc2ccc(C)cc2)cc1",
]
DIRECT.update(
    {
        "L1Q14": singles(STEREO_PAIR, "C/C=C/C", ASP),
        "L1Q38": [("CCO", "[OH]"), ("CC", "[OH]"), ("CC", "[")],
        "L1Q42": singles("[Na+]", "C[Si](C)(C)C", "[Po]", "[Fe+2]", "CCO"),
        "L1Q52": singles("[Na+].[Cl-].CCO.CCCC", "[Na+].[Cl-]", "OCC.CCN.CCO.[Cl-]", "C.CC"),
        "L1Q62": singles("CCO", "CC=O", "CC[NH3+]", "C=C"),
        "L2Q7": AROMATICS,
        "L2Q8": AROMATICS + singles("Fc1cc(F)cc(F)c1"),
        "L2Q12": AROMATICS,
        "L2Q13": singles("Cc1ccccc1", "Cc1ccc(F)cc1", "Cc1ccccc1CC"),
        "L2Q14": singles("Oc1ccccc1", "Cc1ccc(O)cc1", "Oc1ccc(CCO)cc1"),
        "L2Q47": [(LIB,), (LIB2,)],
        "L2Q48": [(LIB,), (LIB2,)],
        "L2Q57": [("CCCO", "CCCN"), ("Cc1ccccc1", "Oc1ccccc1")],
        "L3Q4": AROMATICS,
        "L3Q5": AROMATICS,
        "L3Q7": singles("CCO", "CCCO", "CC(C)CO"),
        "L3Q8": singles("CC=O", "CCC=O", "CC(C)C=O"),
        "L3Q9": singles("CC(=O)O", "CCC(=O)O"),
        "L3Q10": singles("CC(=O)C", "CCC(=O)C"),
        "L3Q11": singles("CCO", "CCC(C)O", "CCCO"),
        "L3Q16": [(AROM, "CCl"), (AROM, "CCCl")],
        "L3Q17": [(AROM, "CC(=O)Cl"), (AROM, "CCC(=O)Cl")],
        "L3Q18": [("CCO", "CCBr"), ("CO", "CCBr")],
        "L3Q19": [("C=CC=C", "C=C"), ("C=CC=C", "CC=C")],
        "L3Q20": [("CC(=O)O", "CCO"), ("CCC(=O)O", "CO")],
        "L3Q21": [("CC(=O)O", "CCN"), ("CCC(=O)O", "CN")],
        "L3Q28": [("CC=O", "CN"), ("CCC=O", "CN")],
        "L3Q29": singles("CC(Br)CC", "CC(Br)C"),
        "L3Q42": singles("Cc1ccccc1", "COc1ccccc1", "CCc1ccncc1"),
        "L3Q52": [
            ("CCO", "CC=O", CLASS_RULES),
            ("CCCl", "CCO", CLASS_RULES),
            ("CCO", "CCN", CLASS_RULES),
        ],
        "L3Q56": [("CC(=O)Nc1ccccc1", "[*:1]c1ccncc1"), ("CCOc1ccccc1", "[*:1]C1CCCCC1")],
        "L3Q60": [("Brc1ccccc1", "OB(O)c1ccccc1"), ("Brc1ccccc1", "OB(O)c1ccc(C)cc1")],
        "L3Q61": [("c1ccc(N=[N+]=[N-])cc1", "C#Cc1ccccc1"), ("CCN=[N+]=[N-]", "C#CC")],
        "L3Q62": [("Brc1ccccc1", "CC(C)N"), ("Brc1ccccc1", "CCN")],
        "L3Q64": [("C=CC(=O)N", "NC(CS)C(=O)O"), ("C=CC(=O)NC", "NC(CS)C(=O)O")],
        "L3Q65": singles("CCO", "CC=O", "C=CC=O", "C" * 18),
        "L4Q13": singles(STEREO_PAIR, "CCO", "C[C@@H](O)CC"),
        "L4Q16": singles("CCN", "NC(=O)C", "NCCC(N)C", "CCC", "Nc1ccccc1"),
        "L4Q50": singles("CC(O)c1ccccc1", "CC(O)C(F)c1ccccc1", "Cc1ccccc1", "C[C@H](O)C(F)c1ccccc1"),
        "L4Q51": singles(
            "CCO", "CC(C)Cc1ccc(C(C)C(=O)Oc2ccc(Cl)cc2)cc1", "CCCCCCCCCCCCCCCCCCOC(=O)c1ccccc1"
        ),
        "L4Q55": singles("Cc1ccccc1", "CCOc1ccccc1", "COc1ccncc1"),
        "L4Q57": [(200.0, 250.0), (120.0, 135.0), (155.0, 165.0)],
        "L4Q61": [("CCOc1ccccc1", "CCc1ccncc1"), ("CNc1ccccc1", "OC1CCCCC1")],
        "L4Q62": [(LIB,), (LIB2,), (["CCO", "OCC", "CCN"],)],
        "L4Q66": [(["C", "CC", "O", "N", "CO"],), (["CC", "CCC", "C", "O", "CO"],)],
        "L4Q70": [
            ([ASP, "CCO", "C" * 30, "CC=O"],),
            (["CCO", "OCC", "CCN"],),
            (["CCOc1ccc(C(=O)NCC)cc1"],),
        ],
        "L4Q73": [(LIB,), (LIB2,)],
        "L5Q1": [(ACTIVES,), (ACTIVES[1:],)],
        "L5Q3": singles(AROM, "c1ccncc1", "C1CCCCC1"),
        "L5Q6": [("c1ccccc1[*:1]", ["[*:1]F", "[*:1]CC", "[*:1]O"]), ("CC[*:1]", ["N[*:1]", "C[*:1]"])],
        "L5Q7": singles("C1CCC1", "C=CCCC", "C1CCCCC1"),
        "L5Q21": singles("Cc1ccccc1", "CCc1ccccc1", "CCc1ccncc1"),
        "L5Q22": singles("Oc1ccccc1", "COc1ccccc1", "Cc1ccncc1"),
        "L5Q23": singles(AROM, "Oc1ccccc1", "Cc1ccccc1"),
        "L5Q24": singles("OCC(O)C(O)C(O)C(O)c1ccccc1", "OCC(O)C(O)C(O)C(O)c1ccncc1"),
        "L5Q26": singles("CCOc1ccccc1", "CCc1ccncc1"),
        "L5Q27": singles(ASP, "CC(=O)Nc1ccccc1", "CCOc1ccc(C(=O)NCC)cc1"),
        "L5Q28": singles("C[C@H](F)c1ccccc1", "C[C@@H](O)c1ccncc1", "COCCOc1ccccc1"),
        "L5Q29": singles("COc1ccc(C(=O)NCCOc2ccncc2)cc1", "CCOc1ccc(C(=O)NCCOc2ccncc2)cc1"),
        "L5Q30": singles(AROM, "Cc1ccccc1", "COc1ccccc1"),
        "L5Q35": [(LIB,), (LIB2,), (LIB[:3],), (["CCO", "OCC", "CCO", "OCC", "CCO", "CCO"],)],
        "L5Q39": [
            (["CCCCCCC", "CCCCCCCC", "CCO", "CCCO"],),
            (["CCO", AROM],),
            (["CCO", "OCC", "C" * 40],),
        ],
        "L5Q41": [([ASP, "CC(=O)Nc1ccccc1"],), (["CCOc1ccc(C(=O)NCC)cc1", "CN1CCC(CC1)Oc1ccccc1"],)],
        "L5Q43": singles("OC1CCCC1", "OC1CCCCC1", "OC1CCCCCC1"),
        "L5Q44": singles(AROM, "CCO", "C" * 34),
        "L5Q45": singles("O=C(O)c1ccccc1O", "CC(=O)Nc1ccccc1"),
        "L5Q46": [(["Cc1ccccc1", "Oc1ccccc1"],), (["CCCO", "CCCN"],)],
        "L5Q47": singles(AROM, "Cc1ccccc1", "CCO"),
        "L5Q52": [(["CCOc1ccccc1", "CCCOc1ccncc1"],), (["CCOc1ccccc1", "CCCOc1ccc(C)cc1"],)],
        "L5Q53": singles("CCOc1ccccc1", "CCNc1ccncc1"),
        "L5Q57": [(ACTIVES,), (ACTIVES[1:],)],
    }
)
for q in (12, 13):
    DIRECT[f"L3Q{q}"] = singles("C=C", "CC=C", "CC=CC")
for q in (14, 15):
    DIRECT[f"L3Q{q}"] = singles("C#C", "C#CC", "CC#CC")
