"""Small independently specified examples. Expectations never come from executing a reference."""
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from evaluate.executor import load_function_from_file

BENZENE = "c1ccccc1"
STEREO = ("C[C@H](F)O", "C[C@@H](F)O")
# One tuple per assertion. Literal strings here follow the benchmark's canonical spelling.
EXAMPLES = {
    1: [
        (2, ("CCO",), "C2H6O"), (4, ("CCO",), 1), (5, ("COC",), 1),
        (12, ("OCC",), "CCO"), (15, ("CCO",), 3), (16, ("CCO",), 2),
        (17, (BENZENE,), 1), (24, ("CCCC",), 1), (25, ("CC(F)O",), 1),
        (29, ("CCO",), [4,4,6]), (29, ("[NH4+].[Cl-]",), [4,8]),
        (31, ("CCO",), [[0,1,0],[1,0,1],[0,1,0]]),
        (34, ("OCC","CCO"), True), (34, ("CCO","COC"), False),
        (36, STEREO, False), (36, ("CCO","COC"), True),
        (38, ("CO","[#8]"), True), (38, ("C","[#8]"), False),
        (44, ("CC(=O)O",), 2), (45, ("NCCN",), 2), (46, ("CCO",), 2),
        (47, ("CSSC",), 2), (48, ("ClCCF",), 2), (49, ("CCO",), 6),
        (50, STEREO, True), (50, ("OCC","CCO"), False),
        (52, ("[Na+].[Cl-].CCO.CCCC",), "CCCC"), (52, ("[Na+].[Cl-]",), None),
        (56, ("Cc1ccccc1",), BENZENE), (67, ("CC=C",), 0.3333),
        (68, ("CCO",), 3), (69, (BENZENE,), 1.0),
        (70, ("C1CCCCC1",), 1), (71, ("C1CCCCC1",), 0),
        (74, ("CCO",), 1), (75, ("NCCO",), 2),
    ],
    2: [
        (7, (BENZENE,), ["Cc1ccccc1"]),
        (8, (BENZENE,), sorted(["Cc1ccccc1C", "Cc1cccc(C)c1", "Cc1ccc(C)cc1"])),
        (9, (BENZENE,), "Cc1ccc(C)cc1"), (10, (BENZENE,), "Cc1ccccc1C"),
        (11, (BENZENE,), "Cc1cccc(C)c1"), (12, (BENZENE,), "Clc1ccccc1"),
        (13, ("Cc1ccccc1",), "Oc1ccccc1"), (14, ("Oc1ccccc1",), "COc1ccccc1"),
        (45, ("OCC","CCO"), True), (45, ("CCO","COC"), False),
        (60, ("CC(=O)[O-].[Na+]",), "CC(=O)O"),
        (68, ("G",), "NCC(=O)O"), (68, ("GG",), "NCC(=O)NCC(=O)O"),
        (68, ("X",), None),
    ],
    3: [
        (24, (["CC(=O)O","CCO"], ["CC(=O)OCC","O"]), True),
        (24, (["CC(=O)O","CCO"], ["CC(=O)OCC"]), False),
        (35, STEREO, True), (36, STEREO, False),
        (38, ("CC(=O)C", "CC(O)=C"), True),
        (39, STEREO, False), (39, ("CCO","COC"), True),
        (52, ("CCBr.O>>CCO.Br",), "Nucleophilic substitution"),
        (52, ("C=C.BrBr>>BrCCBr",), "Electrophilic addition"),
        (52, ("CCBr>>C=C.Br",), "Elimination"), (52, ("C=CCO>>CCC=O",), "Rearrangement"),
    ],
    4: [(58, (["[3*]OC", "[16*]c1ccccc1", "[4*]CC"], target), target)
        for target in ("CCOC","COc1ccccc1")],
    5: [
        (12, (["C", "OCC(O)C(O)C(O)C(O)C(O)CO"],), [{"smiles":"C", "tpsa":0.0}]),
        (14, (["CCO","C"*40],), [{"smiles":"CCO", "mw":46.07}]),
        (15, (["C"*12, "C"*13],), [{"smiles":"C"*12,"rotatable_bonds":9}]),
    ],
}

for q, yes, no in [
    (6, BENZENE, "C1CCCCC1"), (7, "CO", "COC"), (8, "CC(=O)O", "CC(=O)OC"),
    (9, "CCN", "CC"), (10, "CCF", "CO"), (18, BENZENE, "C1CCCC1"),
    (19, "C1CCCC1", BENZENE), (20, "C1CCOC1", "C1CCCC1"),
    (23, "[NH4+]", "N"), (26, "CCO", "C"*40), (30, STEREO[0], "CCO"),
    (35, "CCO", "C1CC"), (39, "c1ccncc1", "CCN"), (40, "CS", "CC"),
    (41, "CP", "CS"), (42, "[Na+]", "N"),
    (60, "C1CCCCCCCCCCC1", "C1CCCCCCCCCC1"),
]:
    EXAMPLES[1].extend([(q, (yes,), True), (q, (no,), False)])


def check():
    rows = []
    for level, examples in EXAMPLES.items():
        for q, args, expected in sorted(examples, key=lambda x:x[0]):
            func = load_function_from_file(ROOT / f"solutions/level{level}/temp{q}.py")
            actual = func(*args)
            if type(actual) is not type(expected) or actual != expected:
                raise AssertionError((level, q, args, expected, actual))
            rows.append({"task_id":f"L{level}Q{q}", "args":json.dumps(args),
                         "expected":json.dumps(expected), "actual":json.dumps(actual)})
    return rows


if __name__ == "__main__":
    rows = check()
    with (HERE / "known_checks.csv").open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows), 'checks for', len({r["task_id"] for r in rows}), 'tasks')
