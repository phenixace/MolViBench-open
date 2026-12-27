"""Sufficient P0 evidence for two interpretations of L5Q39."""

import ast
from collections import Counter

from rdkit import Chem, DataStructs

from audit.v2.review_assist import ERRORS, fp, prop
from audit.v2.review_casework import clean, fields
from audit.v2.review_constraints import canonical, close, molecule, require
from audit.v2.review_l5 import check_prop, smi


def fingerprint(src):
    (fn,) = [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == "level_function"]
    calls = [n for n in ast.walk(fn) if isinstance(n, ast.Call)]
    attrs = {getattr(c.func, "attr", "") for c in calls}
    require(attrs & {"BulkTanimotoSimilarity", "TanimotoSimilarity"})
    defaults = {a.arg: v for a, v in zip(reversed(fn.args.args), reversed(fn.args.defaults))}
    require(
        not any(
            isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store) and n.id in defaults
            for n in ast.walk(fn)
        )
    )

    def num(n):
        if isinstance(n, ast.Call) and getattr(n.func, "id", "") == "int" and len(n.args) == 1:
            n = n.args[0]
        return ast.literal_eval(defaults[n.id] if isinstance(n, ast.Name) else n)

    methods = set()
    for call in calls:
        name = getattr(call.func, "attr", "")
        if name == "RDKFingerprint":
            require(len(call.args) == 1 and not call.keywords)
            methods.add("RDK")
        if name in ("GetMorganGenerator", "GetMorganFingerprintAsBitVect"):
            kw = {x.arg: x.value for x in call.keywords}
            if name == "GetMorganGenerator":
                require(not call.args and set(kw) == {"radius", "fpSize"})
                require(num(kw["radius"]) == 2 and num(kw["fpSize"]) == 2048)
            else:
                require(
                    len(call.args) == 2
                    and num(call.args[1]) == 2
                    and set(kw) == {"nBits"}
                    and num(kw["nBits"]) == 2048
                )
            methods.add("Morgan")
    (method,) = methods
    return method


def verify(src, inputs, rows):
    try:
        method = fingerprint(src)
        counts, peaks, scopes = [], [], set()
        exclusions = rejected = 0
        for (lib,), row in zip(inputs, rows, strict=True):
            require(clean(row) and not row.get("preview") and not row.get("error"))
            v = row["value"]
            lib = list(map(canonical, lib))
            ok = [j for j, s in enumerate(lib) if prop(s, "lip") == 0]
            rejected += len(lib) - len(ok)
            bits = [
                fp(s, (2048, False)) if method == "Morgan" else Chem.RDKFingerprint(molecule(s)) for s in lib
            ]

            def sim(i, j, bits=bits):
                return DataStructs.TanimotoSimilarity(bits[i], bits[j])

            if isinstance(v, dict):
                h = fields(v)
                selected = []
                for j in ok:
                    if all(sim(j, k) < 0.4 for k in selected):
                        selected.append(j)
                require(h["selectedindices"] == selected)
                require([smi(x) for x in h["selectedsmiles"]] == [lib[j] for j in selected])
                require(
                    h["ninput"] == len(lib)
                    and h["nlipinskipass"] == len(ok)
                    and h["nselected"] == len(selected)
                )
                require(close(h["similaritythreshold"], 0.4, 1e-10))
                for j, properties in zip(selected, h["properties"], strict=True):
                    d = fields(properties)
                    for k in ("mw", "logp", "hbd", "hba"):
                        check_prop(d, lib[j], k, True)
                    require(d["violations"] == 0)
                scopes.add('Compare with previously selected members in input order')
            else:
                require(isinstance(v, list) and all(isinstance(x, str) for x in v))
                selected = [j for j in ok if all(j == k or sim(j, k) < 0.4 for k in ok)]
                require(Counter(map(smi, v)) == Counter(lib[j] for j in selected))
                scopes.add('Compare with all other Lipinski survivors')
            exclusions += len(ok) - len(selected)
            counts.append(len(selected))
            peaks.extend(sim(j, k) for n, j in enumerate(selected) for k in selected[:n])
        require(len(scopes) == 1 and rejected and exclusions and peaks and max(peaks) < 0.4)
        name = 'Morgan r=2, 2048 bits' if method == "Morgan" else 'RDKit path fingerprint'
        return "yes", (
            f"Recomputed all four Lipinski rules and {name} Tanimoto, {scopes.pop()}. Selected {', '.join(map(str, counts))} per set, with maximum within-set similarity {max(peaks):.4f} < 0.4."
        )
    except ERRORS:
        return None
