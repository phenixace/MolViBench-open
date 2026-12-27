"""Fixed semantic probes for the checker. No archived answers or human annotations."""

import csv
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from rdkit import RDLogger
from evaluate.v2.catalog import prompt
from evaluate.v2.checks import judge
from evaluate.v2.references import reference


def probes():
    # The expected labels and candidate values below do not come from reference().
    mass = dict(value=46.04186, convention="exact", unit="Da")
    site = dict(value=True, convention="site")
    tie = ("CCO.CCN.[Na+]",)
    pair = ("CCCCCCO", "CCCCCCN")
    fp = dict(value=9 / 23, method="Morgan", radius=3, bits=2048, chirality=False)
    benzene = ("c1ccccc1",)
    frag = ("[5*]N[5*]", "[16*]c1ccccc1", "[1*]C(=O)C")
    amide = ("CC(=O)Nc1ccccc1",)
    cluster = (["CCO", "invalid", "OCC", "c1ccccc1"], 0.5)
    distance = "1 - Tanimoto, Morgan bit vector, radius 2, 2048 bits, no chirality"
    alcohol = ("CC(O)CC",)
    charge = (["[Na+]"], ["[Na]"])
    same = ("CCO", "OCC")
    product = dict(has_aromatic_ring=True, modified_smiles="c1ccccc1O", logp=1.3922)
    no_edit = dict(has_aromatic_ring=False, modified_smiles="CCC", logp=1.4163)
    library = (["C[C@H](F)Cl"], ["C[C@@H](F)Cl", "C[C@H](F)Cl", "C[C@@H](F)Cl"])
    method = "Morgan 2/2048 Tanimoto, no chirality"
    scaffolds = (["CCO", "OCC", "c1ccccc1", "c1ccccc1", "c1ccccc1"],)
    # Same candidate, different visible requirements.
    for k, a, v, early, late, description in [
        ("L1Q1", ("CCO",), mass, "P1", "P2", "exact mass"),
        ("L1Q23", ("[NH4+].[Cl-]",), site, "P1", "P2", "formal charge at any site"),
        ("L2Q1", pair, fp, "P1", "P2", "declared Morgan radius 3"),
        ("L3Q11", alcohol, ["C=CCC"], "P1", "P2", "one valid elimination"),
        ("L5Q38", scaffolds, 0.48, "P0", "P1", "Simpson scaffold diversity"),
    ]:
        yield k, early, a, v, "pass", description
        yield k, late, a, v, "fail", description
    yield "L1Q52", "P1", tie, "NCC", "pass", "other maximal component"
    yield "L1Q52", "P2", tie, ["OCC", "NCC"], "pass", "all ties in another notation"
    yield "L1Q52", "P2", tie, ["OCC"], "fail", "omitted tie"
    yield "L1Q52", "P2", tie, ["OCC", "CCO"], "fail", "duplicate in place of tie"
    yield "L2Q1", "P2", pair, dict(fp, radius=2), "fail", "radius 3 value labeled radius 2"
    yield "L2Q1", "P2", pair, dict(fp, radius=2, value=4 / 9), "pass", "radius 2 value"
    yield "L2Q8", "P2", benzene, ["Cc1ccccc1C"], "pass", "adjacent methyls"
    yield "L2Q8", "P2", benzene, ["Cc1ccc(C)cc1"], "fail", "nonadjacent methyls"
    yield "L2Q58", "P1", amide, list(frag), "pass", "reordered labeled fragments"
    yield "L2Q58", "P1", amide, [*frag, frag[0]], "fail", "duplicate fragment"
    yield "L2Q58", "P1", amide, [*frag[:2], "[2*]C(=O)C"], "fail", "wrong attachment label"
    for labels, state, name in [
        ([7, None, 7, 4], "pass", "renumbered partition"),
        ([7, 0, 7, 4], "fail", "wrong null mask"),
        ([7, None, 4, 4], "fail", "split identical molecules"),
        ([7, None, 7, 7], "fail", "collapsed clusters"),
    ]:
        yield "L2Q70", "P2", cluster, dict(method=distance, value=labels), state, name
    yield "L3Q7", "P1", ("CCO",), "O=CC", "pass", "alternate aldehyde SMILES"
    yield "L3Q7", "P1", ("CCO",), "CC(=O)O", "fail", "oxidation beyond aldehyde"
    yield "L3Q11", "P2", alcohol, ["C/C=C/C", "C=CCC"], "pass", "one E/Z form per connectivity"
    yield "L3Q11", "P2", alcohol, ["C/C=C/C", r"C/C=C\C", "C=CCC"], "fail", "double counted E/Z"
    yield "L3Q13", "P1", ("CC=C",), "C[C@H](Cl)CCl", "pass", "one stereoisomer of requested connectivity"
    yield "L3Q24", "P1", charge, True, "unverified", "charge convention unspecified"
    yield "L3Q24", "P2", charge, True, "fail", "charge not conserved"
    yield "L3Q38", "P0", same, True, "unverified", "same tautomer family"
    yield "L3Q38", "P1", same, True, "fail", "same structure excluded"
    yield "L4Q1", "P0", benzene, product, "pass", "alternate product field"
    yield "L4Q1", "P0", benzene, dict(product, product="CCO"), "fail", "conflicting product fields"
    yield "L4Q1", "P0", benzene, dict(product, logp=0), "fail", "incorrect property"
    yield "L4Q1", "P1", benzene, product, "unverified", "site unavailable"
    yield "L4Q1", "P1", benzene, dict(product, site=2), "pass", "symmetry equivalent site"
    yield "L4Q1", "P0", ("CCC",), no_edit, "pass", "unchanged negative branch"
    yield "L4Q1", "P0", ("CCC",), dict(no_edit, modified_smiles="CCO"), "fail", "unexpected edit"
    yield "L4Q1", "P0", ("CCC",), dict(no_edit, logp=12), "fail", "wrong unedited LogP"
    yield "L4Q7", "P0", ("CCO",), "C2H5Cl", "unverified", "formula alone lacks structure"
    yield (
        "L5Q10",
        "P2",
        library,
        dict(method=method, smiles=["C[C@@H](F)Cl"]),
        "pass",
        "retain enantiomer",
    )
    yield "L5Q10", "P2", library, dict(method=method, smiles=[]), "fail", "merged enantiomers"
    yield "L5Q38", "P1", scaffolds, 0.4, "pass", "duplicates in denominator"
    yield "L5Q38", "P1", scaffolds, 1.0, "fail", "deduplicated denominator"


def check():
    for k, stage, args, pred, expected, description in probes():
        prompt(k, stage=stage)
        result = judge(k, stage, args, pred, reference(k, args, stage))
        yield dict(
            task_id=k,
            stage=stage,
            probe=description,
            expected=expected,
            actual=result.state,
            reason=result.reason,
        )


if __name__ == "__main__":
    RDLogger.DisableLog("rdApp.*")
    rows = list(check())
    failed = [r for r in rows if r["expected"] != r["actual"]]
    if failed:
        raise SystemExit(failed)
    with (HERE / "challenge_checks.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(len({r["task_id"] for r in rows}), "tasks", Counter(r["actual"] for r in rows))
