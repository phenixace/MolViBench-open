"""Replay applicability-domain submissions with the same bits, via declared interfaces."""

import ast

from audit.v2.review_choices import signature
from audit.v2 import review_outputs as base

KEY = "L5Q64"
MARK = "    if k not in ('L2Q28'"
BITS = """    from rdkit import DataStructs
    args=tuple([DataStructs.CreateFromBitString(''.join(map(str,row))) for row in batch] for batch in args)
"""
WIDTH = """    return func(*args,n_bits=len(args[0][0]))
"""


def plan(src):
    fn = next(f for f in ast.parse(src).body if isinstance(f, ast.FunctionDef) and f.name == "level_function")
    names = [x.arg for x in fn.args.args + fn.args.kwonlyargs]
    if len(names) == 1:
        for keys in (("train_smiles", "query_smiles"), ("train_molecules", "query_molecules")):
            if all(repr(k) in ast.unparse(fn) for k in keys):
                return "mapping", keys
    if len(names) >= 2 and "n_bits" in names and "arr.size == n_bits" in src:
        return "width", ()
    if "GetNumBits" in src and "GetOnBits" in src:
        return "bits", ()
    if names == ["fingerprints", "new_molecule", "training_set"]:
        uses = [
            n
            for n in ast.walk(fn)
            if isinstance(n, ast.Name) and n.id == "fingerprints" and isinstance(n.ctx, ast.Load)
        ]
        if len(uses) == 1 and "isinstance(fingerprints, list)" in src and "Chem.MolFromSmiles" in src:
            return "unused", ()
    if (
        names[0] == "training_set"
        and "Chem.MolFromSmiles(smiles)" in src
        and "for smiles in training_set:" in src
    ):
        return "smiles", ()
    return None, ()


def assess(r, src):
    import numpy as np

    from audit.v2.review_choices import table
    from audit.v2.review_constraints import require

    try:
        data = r["ad_checks"]
        method, keys = plan(src)
        require(
            r["source"] == "P0"
            and data["source"] == signature(src)
            and method == data["mode"]
            and list(keys) == data["keys"]
        )
        args = base.cases(KEY, 42, "P0")
        require(data["inputs"] == [[a, b] for a, b in args])
        results = data["results"]
        tables = []
        if method == "mapping":
            require(
                len(results) == len(args)
                and all(x.get("value", 1) is None for x in results)
                and "MolFromSmiles" in src
            )
            why = (
                "Packing the fingerprints under the function's "
                + " / ".join(keys)
                + ' key still yields None in both cases. This program requires training SMILES or Mol objects instead of the supplied fingerprints.'
            )
            tables = [
                table('Extra test · Single dictionary argument', ['Keys', 'Result'], [[", ".join(keys), "None"]])
                for _ in args
            ]
            return {"hint": why, "tables": tables}, ("no", why)
        if method == "unused":
            why = 'The program only checks that fingerprints is a list, then requires training SMILES to recompute them. The supplied fingerprints alone must suffice.'
            return {"hint": why, "tables": []}, ("no", why)
        if method == "smiles":
            require(all(x.get("value", 1) is None for x in r["rows"]))
            why = 'Training inputs are passed to MolFromSmiles, which cannot read binary fingerprints. Both examples return None.'
            return {"hint": why, "tables": []}, ("no", why)
        require(method in {"width", "bits"})
        for (lib, query), row in zip(args, results, strict=True):
            a = np.array(lib, dtype=float)
            b = np.array(query, dtype=float)
            v = row["value"]
            summary = []
            if method == "width":
                center = a.mean(axis=0)
                dist = np.linalg.norm(a - center, axis=1)
                radius = dist.mean() + 2 * dist.std()
                for j, (x, entry) in enumerate(zip(b, v, strict=True)):
                    d = np.linalg.norm(x - center)
                    inside = bool(d <= radius and np.all(x >= a.min(axis=0)) and np.all(x <= a.max(axis=0)))
                    require(
                        entry["input"] == query[j]
                        and entry["in_applicability_domain"] is inside
                        and abs(entry["threshold"] - radius) < 1e-6
                        and abs(entry["distance"] - d) < 1e-6
                    )
                    summary.append([j, entry["distance"], round(float(d), 6), 'In domain' if inside else 'Out of domain'])
                note = 'Distance to the centroid must be within the mean plus two population SDs and satisfy per-bit bounds.'
                title = f'Added n_bits={len(lib[0])}'
            else:

                def distance(x, y):
                    return 1 - (x @ y) / np.maximum(x, y).sum()

                loo = [min(distance(x, y) for j, y in enumerate(a) if j != i) for i, x in enumerate(a)]
                radius = float(np.quantile(loo, 0.95))
                require(abs(radius - v["distance_boundary"]) < 1e-7 and v["quantile"] == 0.95)
                for j, (x, entry) in enumerate(zip(b, v["results"], strict=True)):
                    d = min(distance(x, y) for y in a)
                    inside = bool(d <= radius + 1e-12)
                    require(
                        entry["index"] == j
                        and entry["within_domain"] is inside
                        and abs(entry["distance"] - d) < 1e-7
                    )
                    summary.append(
                        [j, round(entry["distance"], 6), round(float(d), 6), 'In domain' if inside else 'Out of domain']
                    )
                note = 'Nearest-neighbor Tanimoto distance with a cutoff at the 95th percentile of leave-one-out training distances.'
                title = 'Original bits converted to RDKit ExplicitBitVect'
            tables.append(
                table(
                    'Extra test · ' + title,
                    ['Query index', 'Reported distance', 'Recomputed', 'Decision'],
                    summary,
                    note + f'Boundary {radius:.6f}.',
                )
            )
        why = (
            (
                'Passed the original bit lengths (4 and 3) as n_bits.'
                if method == "width"
                else 'Converted each fingerprint to RDKit ExplicitBitVect without changing any bits.'
            )
            + note
            + 'All five distances and decisions match across both sets.'
        )
        return {"hint": why, "tables": tables}, ("yes", why)
    except (
        ValueError,
        TypeError,
        KeyError,
        IndexError,
        RuntimeError,
        AttributeError,
        StopIteration,
        SyntaxError,
    ):
        return None, None


def verify_vectors(stage, args, rows, src):
    """Check the declared AD convention against all original binary inputs."""
    import numpy as np

    from audit.v2.review_constraints import require

    require(stage in ("P0", "P1", "P2") and len(args) >= 2)
    definitions = set()
    for j, ((train, queries), out) in enumerate(zip(args, rows, strict=True), 1):
        t = np.asarray(train, dtype=float)
        q = np.asarray(queries, dtype=float)
        require(isinstance(out, dict) and t.shape[1] == q.shape[1] and len(t) > 1)
        require(all(set(x) <= {0, 1} and any(x) for x in train + queries))
        if stage != "P0":
            require("tanimoto" in str(out.get("distance_definition", "")).lower() and "boundary" in out)
        limits = out.get("boundary", out.get("domain", out))
        reported = (
            limits.get("threshold", limits.get("distance_threshold")) if isinstance(limits, dict) else limits
        )
        require(type(reported) in (int, float))
        use_box = False
        if stage == "P0" and limits.get("method") == "combined" and limits.get("k_sigma") == 2:
            train_d = np.linalg.norm(t - t.mean(axis=0), axis=1)
            distances = np.linalg.norm(q - t.mean(axis=0), axis=1)
            boundary = train_d.mean() + 2 * train_d.std()
            use_box = True
            definition = 'Euclidean distance to centroid within the mean plus two population SDs, with per-bit bounds'
        else:
            require("tanimoto" in str(out).lower() or "tanimoto" in src.lower())

            def distances_to(lib, x):
                return 1 - (lib @ x) / np.maximum(x, lib).sum(axis=1)

            matrix = np.array([distances_to(t, x) for x in t])
            np.fill_diagonal(matrix, np.inf)
            nn = matrix.min(axis=1)
            distances = [min(distances_to(t, x)) for x in q]
            if stage == "P2":
                require(
                    "leave-one-out" in str(out).lower()
                    and ("distance <= boundary" in src or "dist <= thr" in src)
                )
                boundary = max(nn)
                definition = 'Maximum leave-one-out nearest-neighbor Tanimoto distance, inclusive'
            elif "ddof=1" in src and "z_score=3.0" in src:
                boundary = min(1.0, nn.mean() + 3 * nn.std(ddof=1))
                definition = 'Mean plus three sample SDs of leave-one-out nearest-neighbor Tanimoto distances'
            elif limits.get("quantile") == 0.95 or "percentile=95.0" in src:
                boundary = np.quantile(nn, 0.95)
                definition = '95th percentile of leave-one-out nearest-neighbor Tanimoto distances'
            elif "max(leave_one_out_distances)" in src and "use_bounds=True" in src:
                boundary = max(nn)
                use_box = True
                definition = 'Maximum leave-one-out nearest-neighbor Tanimoto distance and per-bit bounds'
                if abs(reported - boundary) > 1e-7 and ")[:, 0]" in src:
                    first = max(np.delete(d, n)[0] for n, d in enumerate(matrix))
                    require(abs(reported - first) < 1e-7 and "queries @ reference.T" in src)
                    return (
                        "no",
                        f'Example {j} uses the maximum leave-one-out distance. Expected {boundary:.5f}, got {reported:.5f}. With one query per row, [:, 0] considers only the first training column.',
                    )
            else:
                return
        require(abs(reported - boundary) < 1e-7)
        definitions.add(definition)
        for n, (x, d, r) in enumerate(zip(q, distances, out["results"], strict=True)):
            inside = bool(
                d <= boundary + 1e-12 and (not use_box or np.all((x >= t.min(axis=0)) & (x <= t.max(axis=0))))
            )
            require(r.get("index", r.get("query_index", n)) == n and abs(r["distance"] - d) < 1e-7)
            flags = [
                r[f]
                for f in ("in_domain", "within_domain", "within_applicability_domain", "decision")
                if f in r
            ]
            require(flags and all(v is inside or v == ("inside" if inside else "outside") for v in flags))
            for f in ("decisions", "decision"):
                if f in out:
                    require(out[f][n] is inside or out[f][n] == ("inside" if inside else "outside"))
            if "distances" in out:
                require(abs(out["distances"][n] - d) < 1e-7)
    require(len(definitions) == 1)
    return "yes", 'Checked the stated method on two training sets and five queries.' + definitions.pop() + '. Distances and domain decisions agree.'
