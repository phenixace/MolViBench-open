"""Reproduce L5Q10 P0 candidates, then test both similarity hits and exclusions."""

import ast
import math

from audit.v2 import review_library
from audit.v2.review_choices import signature
from audit.v2.review_constraints import canonical, require
from audit.v2.review_followup import sim

KEY = "L5Q10"
POOL = ["CCO", "OCC", "CCCO", "CCCCO", "c1ccccc1", "CCCCCO", "CCCCCCO"]


def threshold(src):
    (fn,) = [
        x
        for x in ast.parse(src).body
        if isinstance(x, ast.FunctionDef) and x.name == "level_function"
    ]
    pos = fn.args.args
    require(
        len(pos) > 1
        and len(pos) - len(fn.args.defaults) == 1
        and pos[1].arg == "similarity_threshold"
    )
    cutoff = ast.literal_eval(fn.args.defaults[0])
    require(type(cutoff) in (int, float) and 0 < cutoff < 1)
    defaults = {x.arg: y for x, y in zip(pos[1:], fn.args.defaults)}
    (call,) = [
        c
        for c in ast.walk(fn)
        if isinstance(c, ast.Call)
        and getattr(c.func, "attr", "") == "GetMorganGenerator"
    ]
    opts = {
        kw.arg: ast.literal_eval(
            defaults[kw.value.id] if isinstance(kw.value, ast.Name) else kw.value
        )
        for kw in call.keywords
    }
    require(
        opts == {"radius": 2, "fpSize": 2048}
        and not call.args
        and "BulkTanimotoSimilarity" in src
    )
    return cutoff


def check(lib, out, cutoff):
    names = list(dict.fromkeys(canonical(s) for s in lib))
    require(isinstance(out, dict) and set(out) == set(names))
    pairs = sim(names)
    hits = []
    for j, s in enumerate(names):
        expected = {
            names[b if a == j else a]: v
            for (a, b), v in pairs.items()
            if j in (a, b) and v >= cutoff - 1e-12
        }
        require(isinstance(out[s], list) and len(expected) == len(out[s]))
        last = 1.0
        for item in out[s]:
            t, score = (
                (item["smiles"], item["similarity"]) if isinstance(item, dict) else item
            )
            require(
                t in expected
                and type(score) in (float, int)
                and math.isfinite(score)
                and score <= last
                and abs(expected.pop(t) - score) <= 0.00000051
            )
            last = score
            if s < t:
                hits.append([s, t, round(score, 6)])
        require(not expected)
    return sorted(hits, key=lambda row: -row[2]), pairs


def assess(rec, src):
    try:
        probe = rec["neighbor_probe"]
        require(
            rec["source"] == "P0"
            and probe["source"] == signature(src)
            and probe["pool"] == POOL
        )
        require(
            rec.get("binding", {}).get("comparable", True) and len(rec["rows"]) == 3
        )
        if "mix" in probe:
            return review_library.report(rec, src, probe, POOL)
        cutoff = threshold(src)
        notes = []
        for (lib,), row in zip(rec["inputs"], rec["rows"], strict=True):
            hits, pairs = check(lib, row["value"], cutoff)
            require(not hits)
            if not pairs:
                notes.append('One molecule. Excluding itself leaves no candidates.')
            else:
                j, k = max(pairs, key=pairs.get)
                notes.append(
                    f'Of {len(pairs)} pairs, {lib[j]} and {lib[k]} have maximum similarity {pairs[j, k]:.5f}, below {cutoff:g}.'
                )
        hits, pairs = check(POOL, probe["value"], cutoff)
        require(0 < len(hits) < len(pairs))
        reason = (
            f'Input molecules are mutual candidates with Morgan radius 2, 2048 bits and Tanimoto ≥ {cutoff:g}. Each of the first two examples contains one molecule.'
            + notes[2]
            + f'Verified both directions, scores, deduplication and descending lists for {len(hits)} unordered extra pairs.'
        )
        return {"reason": reason, "rows": hits, "notes": notes, "cutoff": cutoff}
    except (
        ValueError,
        KeyError,
        IndexError,
        TypeError,
        SyntaxError,
        RuntimeError,
        AttributeError,
        ArithmeticError,
    ):
        return
