"""Construct supplementary test inputs for conditional operations and workflows."""

import json
import zlib
from pathlib import Path

from audit.v2.review_choices import signature
from audit.v2.review_service import encode

CACHE = Path(__file__).resolve().parents[2] / "runs/evaluation_v2/human/prior-execution" / "challenge-v1"
# Each pair has a positive example with a different scaffold or background,
# and a negative retaining a potential confounder but lacking the target.
PAIRS = {
    1: ("Cc1cccc(F)c1", "CC1CCCCC1"),
    2: ("CC(C)CC(=O)O", "CCOC(=O)C"),
    3: ("CC(C)CN", "CCNC(C)=O"),
    4: ("CC(C)CCl", "CC(C)CO"),
    5: ("COc1ccccc1", "C1CCCCC1"),
    6: ("CC(C)=CC", "COCCO"),
    7: ("CC(C)CO", "CCOC"),
    8: ("CCC(=O)CC", "COC(=O)CC"),
    9: ("COc1ccccc1", "C1CCCCC1"),
    10: ("CC1CCC1", "CC(C)CC"),
    13: ("N[C@@H](C)C(=O)O", "CC(C)CO"),
    14: ("COc1ccccc1", "C1CCCCC1"),
    15: ("CC(C)C(=O)O", "CCOC(=O)C"),
    16: ("CC(C)CN", "CCNCC"),
    17: ("CCOC(=O)CC", "CCC(=O)O"),
    18: ("CC#CCC", "CC=CCC"),
    19: ("Cc1ccncc1", "CN1CCCCC1"),
    20: ("CC(C)=CC", "CCC(=O)CC"),
    22: ("CC(C)CO", "CCOC"),
    23: ("COc1ccccc1", "C1CCCCC1"),
    24: ("CC(C)CN", "CC(=O)NC"),
    25: ("CC(C)CC(=O)O", "CCOC(=O)CC"),
    26: ("CC(C)C=O", "CCC(=O)CC"),
    27: ("CC(C)CCl", "CC(C)CO"),
    28: ("Cc1ccccc1", "C1CCCCC1"),
    29: ("CCOC(=O)CC", "CCC(=O)O"),
    30: ("CC(C)C#N", "CC#CC"),
    31: ("Cc1cccc(O)c1", "COc1ccccc1"),
    32: ("CC(C)=CC", "CCC(=O)CC"),
    33: ("CC(C)CO", "CCOC"),
    34: ("COc1ccccc1", "C1CCCCC1"),
    35: ("CC=CC(=O)C", "CCOCC"),
    36: ("Cc1ccncc1", "CN1CCCCC1"),
    37: ("CCC(=O)CC", "CCOC(=O)CC"),
    38: ("CC(C)CN", "CC(=O)NC"),
    39: ("CC(C)CO", "CCOC"),
    40: ("Cc1ccccc1", "C1CCCCC1"),
    41: ("CC(C)C=O", "CCC(=O)CC"),
    42: ("CC#CCC", "CC=CCC"),
    43: ("CC(C)C(=O)O", "CCOC(=O)C"),
    44: ("CCOc1cccc(C)c1", "CC1CCCCC1"),
    45: ("CCOC(=O)CC", "CCC(=O)O"),
    46: ("CC(C)CO", "CCOC"),
    47: ("CC(C)CN", "CC(=O)NC"),
    48: ("CC1CCOC1", "CC1CCCCC1"),
    49: ("Cc1ccncc1", "CN1CCCCC1"),
}
PANEL = [
    "CC(C)C(=O)O",
    "CCCCCCCCCCCCCC",
    "CCN(CC)CC",
    "COc1ccccc1OC",
    "OCC(O)C(O)C(O)C(O)C(O)CO",
    "Cc1ccc(O)c(O)c1",
    "NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)O",
    "O=C1C=CC(=O)C=C1",
    "C" * 37,
    "CCOC(=O)c1ccc(N)cc1",
    "O=C(O)c1ccc(F)cc1",
    "C" * 13,
    "C" * 12,
    "CC(C)Oc1ccc(C(=O)NCCO)cc1",
]
SMALL = ["CC(C)O", "COc1ccccc1", "CC#N", "CCOC(=O)C"]


def extras(k, s):
    q = int(k[3:])
    if k.startswith("L4"):
        if q == 36:
            return [(x,) for x in (*PAIRS[q], "C[NH2+]C", "C[N+](C)(C)C")]
        if q in PAIRS:
            return [(x,) for x in PAIRS[q]]
        if q == 67:
            return [(x,) for x in (PANEL[1], PANEL[4], PANEL[8], SMALL[0])]
        if q in {53, 62, 70, 74}:
            return [(PANEL,), (SMALL,)]
        if q == 71:
            return [("CC(C)O", PANEL), ("CCN", list(reversed(PANEL)))]
        if q == 75:
            return [("C", PANEL), ("CO", SMALL)]
        if q == 69:
            return [(x,) for x in ("CC(C)O", "CCOCC")]
        if q == 61:
            return [("CCOc1ccccc1", "CCC1CCCCC1"), ("CCc1ccncc1", "COc1ccccc1")]
        return []
    if q in (2, 9):
        return [(x,) for x in ("C#CCO", "Clc1ccncc1", "CC(C)(C)C", "CC(=O)N")]
    if q == 1:
        return [(["CCOC(=O)c1ccc(NC(=O)c2ccccc2)cc1", "CC(C)Oc1ccc(C(=O)Nc2cccc(F)c2)cc1"],)]
    if q == 3:
        return [("c1ccncc1",), ("C1CCCC1",)]
    if q == 5:
        return [(["Fc1ccc(N)cc1", "Oc1ccccc1", "c1ccccc1C"],), (["CCOc1ccncc1", "COc1ccncc1"],)]
    if q == 7:
        return [("C1CCCCC1",), ("CCC=C",)]
    if q == 34:
        return [(PANEL,), (SMALL,)]
    if q == 41:
        return [(["CC(C)c1ccccc1", "CCOc1ccncc1"],)]
    if q == 52:
        return [(["CCOC(=O)c1ccccc1", "CCCOc1ccccc1"],)]
    if q in (21, 22, 23, 24, 26, 27, 28, 29, 30, 43, 44, 47):
        return [
            (x,)
            for x in {
                21: ("CC(C)c1ccccc1", "CCCc1ccncc1"),
                22: ("CCOc1ccccc1", "CCc1ccncc1"),
                23: ("COc1ccccc1", "Cc1cccc(C)c1"),
                24: ("OCC(O)C(O)C(O)C(O)c1ccc(F)cc1",),
                26: ("CCCOc1ccccc1", "CCCOc1ccncc1"),
                27: ("CCOc1ccc(NC(C)=O)cc1",),
                28: ("C[C@H](O)c1ccc(F)cc1",),
                29: ("CCCOc1ccc(C(=O)NCCOc2ccncc2)cc1",),
                30: ("Fc1ccccc1", "CCc1ccccc1"),
                43: ("OC1CCC1",),
                # Contrast passing/rejected halogens on one parent and exercise
                # complexity terms that benzene and linear alcohols cannot expose.
                44: ("CCCO", "Clc1ccccc1", "Ic1cc(I)cc(Br)c1", "CC1CC2(CC2)CO1"),
                47: ("Fc1ccccc1",),
            }[q]
        ]
    if q == 18:
        return [
            (PANEL, {"amine": "[NX3]", "ring": "c1ccccc1"}),
            (SMALL, {"ester": "C(=O)O", "alcohol": "[OH]"}),
        ]
    if q == 19 and s == "P0":
        # Probe the declared CNS filter without assuming the later turn's thresholds.
        return [
            (PANEL,),
            (
                SMALL
                + [
                    "OCCOCCOCCOCCOCCO",
                    "C[N+](C)(C)CCOc1ccccc1",
                    "CCOc1ccc(NC(C)=O)cc1",
                    "NC(=O)c1cccnc1",
                    "CCCCCCCCCC",
                    "CCOCCOCCOCC",
                ],
            ),
        ]
    if q in {11, 12, 13, 14, 15, 16, 17, 19, 20, 33, 35, 36, 38, 39, 51}:
        if q == 33 and s == "P0":
            return []
        if q == 51:
            return [(PANEL + SMALL + ["C1CCC1", "CCCl", "CCBr", "CCF", "c1ccncc1", "CCO"],), (SMALL,)]
        if q == 15 and s == "P2":
            return [(PANEL,), (SMALL + SMALL,)]
        return [(PANEL,), (SMALL,)]
    return []


def path(i):
    return CACHE / (i + ".zlib")


def read(i, k, s, src, r):
    if not path(i).exists():
        return
    raw = json.loads(zlib.decompress(path(i).read_bytes()))
    if raw["src"] != signature(src) or encode(raw["added"]) != encode(extras(k, s)):
        return
    if len(raw["rows"]) != len(raw["added"]) + len(r["rows"]):
        return
    if all(
        "value" in item and "value" in row and encode(row["value"]) == encode(item["value"])
        for row, item in zip(raw["rows"], r["rows"])
    ):
        return raw
