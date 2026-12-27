"""P0 adjustable LogP/MW filters. Probe each supplied interface on identical ranges."""

import ast

from audit.v2.review_constraints import molecule, canonical, require, close, get
from audit.v2.review_casework import fields
from rdkit.Chem import Descriptors as D
from collections import Counter
import hashlib

TESTS = ((-3, 3, 18, 600), (-3, 1.15, 18, 600), (-3, 3, 18, 84), (0.18, 2.25, 56, 113))


def plan(src):
    tree = ast.parse(src)
    (f,) = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "level_function"]
    p = [n.arg for n in f.args.posonlyargs + f.args.args][1:]
    if p[:4] == ["logp_threshold", "mw_threshold", "logp_min", "mw_min"]:
        return [(hi, high, lo, low) for lo, hi, low, high in TESTS]
    if p[:2] in (["logp_range", "mw_range"], ["logp_range", "molwt_range"]):
        return [(x[:2], x[2:]) for x in TESTS]
    if p[:4] in (["logp_min", "logp_max", "mw_min", "mw_max"], ["min_logp", "max_logp", "min_mw", "max_mw"]):
        return TESTS


def verify(inputs, evidence, src):
    require(evidence["source"] == hashlib.sha256(src.encode()).hexdigest())
    require(plan(src) and len(inputs) >= 2 and [tuple(a) for a in evidence["ranges"]] == list(TESTS))
    require("MolLogP" in src and "MolWt" in src)
    mass = D.ExactMolWt if "ExactMolWt" in src else D.MolWt
    for ((lib,), bounds), out in zip(
        ((a, x) for a in inputs for x in TESTS), evidence["outputs"], strict=True
    ):
        lo, hi, low, high = bounds
        expected = Counter(
            canonical(s)
            for s in lib
            if lo <= D.MolLogP(molecule(s)) <= hi and low <= mass(molecule(s)) <= high
        )
        actual = Counter()
        require(isinstance(out, list))
        for v in out:
            if isinstance(v, dict):
                d = fields(v)
                s = get(d, "smiles", "molecule", "canonicalsmiles")
                require(close(d["logp"], D.MolLogP(molecule(s))))
                require(close(get(d, "mw", "molecularweight", "molwt"), mass(molecule(s))))
            else:
                s = v
            actual[canonical(s)] += 1
        require(expected == actual)
    return (
        "yes",
        'P0 leaves thresholds open. Tested four intervals per set across two sets by varying LogP, MW and joint limits. No extra or missing selections.',
    )
