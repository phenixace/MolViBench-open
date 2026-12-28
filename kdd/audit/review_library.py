"""Sufficient P0 witnesses for similarity-based libraries. No candidate imports."""

import ast
from itertools import combinations
from statistics import mean

from rdkit.Chem import rdFingerprintGenerator as FG

from .review_constraints import canonical, close, molecule, require
from .review_followup import sim

MIX = [
    "c1ccccc1",
    "CCCCCO",
    "CCO",
    "CCCCCCO",
    "CCCCO",
    "CCCO",
    "C1CCCCC1",
    "CCCCCCl",
    "CCCCCCCl",
    "CCCCCCCCl",
]
TOL = 0.000051


def cutoff(src):
    tree = ast.parse(src)
    (fn,) = [
        f
        for f in tree.body
        if isinstance(f, ast.FunctionDef) and f.name == "level_function"
    ]
    require(len(fn.args.args) - len(fn.args.defaults) == 1)
    opts = {
        a.arg: ast.literal_eval(d)
        for a, d in zip(fn.args.args[1:], fn.args.defaults, strict=True)
    }
    cut = opts.get("threshold", opts.get("similarity_threshold"))
    require(type(cut) in (int, float) and 0 < cut < 1)
    calls = {
        getattr(c.func, "attr", "") for c in ast.walk(tree) if isinstance(c, ast.Call)
    }
    require(calls & {"TanimotoSimilarity", "BulkTanimotoSimilarity"})
    require(calls & {"GetMorganGenerator", "GetMorganFingerprintAsBitVect"})
    require(
        opts.get("fp_radius", opts.get("radius", 2)) == 2
        and opts.get("fp_bits", opts.get("n_bits", 2048)) == 2048
    )
    return cut


def matrix_check(mat, names, grid):
    require(len(mat) == len(names))
    for line, expected in zip(mat, grid, strict=True):
        if isinstance(line, dict):
            require(set(line) == set(names))
            line = [line[s] for s in names]
        require(
            len(line) == len(names)
            and all(close(v, u, TOL) for v, u in zip(line, expected))
        )


def pair_check(rows, expected, keys):
    require(isinstance(rows, list) and len(rows) == len(expected))
    seen = set()
    for row in rows:
        a, b, val = [row[k] for k in keys]
        pair = tuple(sorted((a, b)))
        require(
            pair in expected and pair not in seen and close(val, expected[pair], TOL)
        )
        seen.add(pair)


def mode_for(out):
    if isinstance(out, dict):
        if "candidate_pairs" in out:
            return "pairs"
        if "representative_indices" in out:
            return "medoid"
        if "library_size" in out:
            return "diverse"
        if "cluster_centroids" in out:
            return "butina"
        if "library_smiles" in out:
            return "butina_check"
        if "query_similarity" in out:
            return "generated"
        if "representative_smiles" in out:
            return "index"
        if "representatives" in out and "library" in out:
            return "catalog"
        if "candidate_library" in out:
            return "unchanged"
        if out and all(isinstance(v, list) for v in out.values()):
            return "sparse"
    if isinstance(out, list) and out:
        if isinstance(out[0], dict):
            if "similar_candidates" in out[0]:
                return "nearest"
            if "Query" in out[0]:
                return "pair_rows"
        if isinstance(out[0], list):
            return "components"
        if isinstance(out[0], str):
            return "selection"
    raise ValueError("unrecognized output")


def graph(names, cut):
    pairs = sim(names)
    grid = [[float(i == j) for j in range(len(names))] for i in range(len(names))]
    for (i, j), v in pairs.items():
        grid[i][j] = grid[j][i] = v
    edges = {(i, j): v for (i, j), v in pairs.items() if v >= cut}
    return grid, edges


def components(grid, cut):
    remaining = set(range(len(grid)))
    parts = []
    while remaining:
        stack = [min(remaining)]
        group = set()
        while stack:
            j = stack.pop()
            if j not in remaining:
                continue
            remaining.remove(j)
            group.add(j)
            stack.extend(i for i in remaining if grid[i][j] >= cut)
        parts.append(sorted(group))
    return parts


def verify_clusters(kind, v, names, grid, cut):
    n = len(names)
    matrix_check(v["similarity_matrix"], names, grid)
    require(close(v.get("similarity_threshold", v.get("threshold", cut)), cut, 1e-9))
    require(v.get("valid_smiles", v.get("valid_molecules", names)) == names)
    if "fingerprints" in v:
        gen = FG.GetMorganGenerator(radius=2, fpSize=2048)
        require(
            v["fingerprints"]
            == [gen.GetFingerprint(molecule(s)).ToBitString() for s in names]
        )
    groups = v["clusters"]
    if isinstance(groups, dict):
        groups = [groups[str(j)] for j in range(len(groups))]
    require(v.get("num_clusters", v.get("n_clusters", len(groups))) == len(groups))
    require(sorted(j for g in groups for j in g) == list(range(n)) and all(groups))
    if kind == "index":
        require(sorted(sorted(g) for g in groups) == components(grid, cut))
        require(v["representative_smiles"] == [names[g[0]] for g in groups])
        require(len(v["library"]) == n)
        for i, row in enumerate(v["library"]):
            require(
                i == row["index"]
                and row["smiles"] == names[i]
                and i in groups[row["cluster_id"]]
            )
            expected = {j for j in range(n) if j != i and grid[i][j] >= cut}
            require(row["n_neighbors"] == len(row["neighbors"]) == len(expected))
            for nb in row["neighbors"]:
                j = nb["index"]
                require(
                    j in expected
                    and names[j] == nb["smiles"]
                    and close(nb["similarity"], grid[i][j], TOL)
                )
                expected.remove(j)
        return f'{len(groups)} connected components with verified memberships and neighbors'
    if kind == "butina":
        from rdkit.ML.Cluster import Butina

        dists = [1 - grid[i][j] for i in range(n) for j in range(i)]
        expected = Butina.ClusterData(dists, n, 1 - cut, isDistData=True)
        require(
            [list(g) for g in expected] == groups
            and v["cluster_centroids"] == [names[g[0]] for g in groups]
        )
        require(sorted(v["candidates"]) == sorted(names))
        require([row["smiles"] for row in v["candidate_records"]] == v["candidates"])
        require(len(v["library"]) == n and set(v["neighbors"]) == set(names))
        for i, row in enumerate(v["library"]):
            require(
                row["index"] == i
                and names[i] == row["smiles"]
                and i in groups[row["cluster"]]
            )
            check_list(v["neighbors"][names[i]], names, grid, i, cut)
            require(row["n_neighbors"] == len(v["neighbors"][names[i]]))
        return f'{len(groups)} Butina clusters with verified centers and neighbors'
    order = list(range(n))
    if kind != "medoid":
        order.sort(key=lambda i: -sum(v >= cut for v in grid[i]))
    available = set(order)
    rebuilt = []
    for i in order:
        if i not in available:
            continue
        g = [i] + [j for j in order if j in available and j != i and grid[i][j] >= cut]
        available.difference_update(g)
        rebuilt.append(g)
    require(
        len(groups) == len(rebuilt)
        and all(
            g[0] == h[0] and sorted(g) == sorted(h) for g, h in zip(groups, rebuilt)
        )
    )
    if kind == "diverse":
        reps = [names[g[0]] for g in groups]
        require(v["representative_smiles"] == reps)
        extra = []
        for g in groups:
            b = min(g, key=lambda i: grid[g[0]][i])
            if grid[g[0]][b] < 1:
                extra.append(names[b])
        require(
            v["library"] == reps + extra and v["library_size"] == len(reps) + len(extra)
        )
        return f"Centers and most distant members, {len(v['library'])} total"
    if kind == "catalog":
        require(sorted(r["original_index"] for r in v["library"]) == list(range(n)))
        reps = []
        for c, g in enumerate(groups):
            (j,) = [
                r["original_index"]
                for r in v["library"]
                if r["cluster_id"] == c and r["is_representative"]
            ]
            reps.append(j)
        for r in v["library"]:
            i = r["original_index"]
            require(i in groups[r["cluster_id"]] and names[i] == r["canonical_smiles"])
            require(
                close(
                    r["avg_similarity"],
                    (sum(grid[i]) - 1) / (n - 1) if n > 1 else 1.0,
                    TOL,
                )
            )
        require(v["representatives"] == [names[j] for j in reps])
    else:
        reps = v["representative_indices"]
        require(v["candidate_library"] == [names[j] for j in reps])
        diffs = [1 - grid[i][j] for i, j in combinations(reps, 2)]
        require(close(v["library_diversity"], mean(diffs) if diffs else 0, TOL))
    for g, j in zip(groups, reps, strict=True):
        require(
            j in g
            and sum(grid[j][i] for i in g)
            >= max(sum(grid[b][i] for i in g) for b in g) - 1e-9
        )
    return f'{len(reps)} clusters represented by their highest mean within-cluster similarity members'


def check_list(got, names, grid, i, cut):
    expected = {
        s: grid[i][j] for j, s in enumerate(names) if i != j and grid[i][j] >= cut
    }
    last = 1
    require(len(got) == len(expected))
    for item in got:
        name, val = (
            (item["smiles"], item["similarity"]) if isinstance(item, dict) else item
        )
        require(
            name in expected and close(val, expected.pop(name), TOL) and val <= last
        )
        last = val


def verify(kind, lib, v, cut):
    names = list(map(canonical, lib))
    if kind in ("sparse", "pair_rows"):
        names = list(lib)
    elif kind not in ("medoid", "catalog", "index", "components"):
        names = list(dict.fromkeys(names))
    grid, edges = graph(names, cut)
    hits = {
        tuple(sorted((names[i], names[j]))): score for (i, j), score in edges.items()
    }
    selected = {s for pair in hits for s in pair}
    n = len(names)
    if kind == "pairs":
        matrix_check(v["similarity_matrix"], names, grid)
        pair_check(
            v["candidate_pairs"], hits, ["mol_i", "mol_j", "tanimoto_similarity"]
        )
        require(sorted(v["candidate_smiles"]) == sorted(selected))
        note = f'{len(hits)} pairs covering {len(selected)} molecules'
    elif kind == "pair_rows":
        if n == 1:
            require(v is None or v == [])
        else:
            pair_check(v, hits, ["Query", "Candidate", "Similarity"])
        note = f'{len(hits)} unordered candidate pairs with original identifiers'
    elif kind == "sparse":
        if not hits:
            require(v is None or v == {})
        else:
            require(isinstance(v, dict) and set(v) == selected)
            for name, rows in v.items():
                check_list(rows, names, grid, names.index(name), cut)
        note = f'Queries with neighbors only, {len(hits)} pairs with original identifiers'
    elif kind == "nearest":
        require(sorted(x["smiles"] for x in v) == sorted(names))
        for item in v:
            i = names.index(item["smiles"])
            others = [j for j in range(n) if i != j]
            best = max((grid[i][j] for j in others), default=0)
            require(close(item["nearest_similarity"], best, TOL))
            require(
                item["nearest_neighbor"]
                in ([names[j] for j in others if grid[i][j] == best] or [None])
            )
            check_list(item["similar_candidates"], names, grid, i, cut)
            require(item["num_similar_candidates"] == len(item["similar_candidates"]))
        note = f'Verified nearest neighbors and neighbors within threshold, {len(hits)} hits'
    elif kind == "selection":
        require(sorted(v) == sorted(selected))
        note = f'Kept {len(v)} molecules with similar neighbors'
    elif kind == "prune":
        keep = []
        for i in range(n):
            if all(grid[i][j] < cut for j in keep):
                keep.append(i)
        require(v == [names[i] for i in keep])
        note = f'Removed redundancy in input order, retaining {len(v)} molecules'
    elif kind == "components":
        expected = components(grid, cut)
        require(
            sorted(sorted(g) for g in v)
            == sorted(sorted(names[i] for i in g) for g in expected)
        )
        note = f'{len(v)} threshold-connected components retaining duplicate inputs'
    elif kind in ("index", "medoid", "diverse", "catalog", "butina"):
        note = verify_clusters(kind, v, names, grid, cut)
    elif kind == "generated":
        require(names == v["query_smiles"] and v["n_queries"] == n)
        matrix_check(v["query_similarity"], names, grid)
        items = v["candidate_library"]
        require(
            v["n_candidates"] == len(items) > 0
            and v["candidate_smiles"]
            == v["candidate_mols"]
            == [u["smiles"] for u in items]
        )
        require(len(set(map(canonical, v["candidate_smiles"]))) == len(items))
        last = 1
        for rank, item in enumerate(items, 1):
            s = canonical(item["smiles"])
            require(s not in names and item["rank"] == rank)
            scores = sim(names + [s])
            vals = [scores[i, n] for i in range(n)]
            best = max(vals)
            require(
                best >= cut
                and best <= last + 1e-9
                and close(item["max_similarity"], best, TOL)
                and close(item["mean_similarity"], mean(vals), TOL)
            )
            require(vals[names.index(item["best_match_query"])] == best)
            last = best
        note = f'Verified closest queries and scores for {len(items)} new molecules'
    else:
        raise ValueError("ambiguous library")
    return note, grid, edges, names


def butina_error(v, cut, src):
    require("Butina.ClusterData" in src and "isDistData=True" in src.replace(" ", ""))
    names = list(v["valid_smiles"])
    require(
        names == list(dict.fromkeys(map(canonical, MIX)))
        and v["similarity_threshold"] == cut
    )
    grid, _ = graph(names, cut)
    matrix_check(v["similarity_matrix"], names, grid)
    for g in v["clusters"]:
        for i in g:
            require(0 <= i < len(names))
            if len(g) < 2:
                continue
            best = max(grid[i][j] for j in g if i != j)
            if best < cut - 1e-8:
                return f"In extra cluster {', '.join((names[j] for j in g))}, {names[i]} has maximum similarity {best:.4f} to other members, below {cut:g}. Check Butina distance ordering."
    return None


def report(rec, src, probe, pool):
    require(probe["mix"] == MIX and len(rec["inputs"]) == len(rec["rows"]) == 3)
    require(
        all(
            "value" in row
            and "error" not in row
            and not (row.get("cause") or {}).get("error")
            for row in rec["rows"]
        )
    )
    cut = cutoff(src)
    kind = mode_for(probe["value"])
    require(kind == mode_for(probe["other"]))
    if kind == "butina_check":
        reason = butina_error(probe["other"], cut, src)
        require(reason)
        return {"choice": "no", "reason": reason, "notes": [], "rows": []}
    examples = [
        (lib, row["value"])
        for (lib,), row in zip(rec["inputs"], rec["rows"], strict=True)
    ]
    examples.extend([(pool, probe["value"]), (MIX, probe["other"])])
    if kind == "selection" and examples[0][1]:
        kind = "prune"
    results = [verify(kind, lib, v, cut) for lib, v in examples]
    require(all(not x[2] for x in results[:3]))
    require(
        all(
            0 < len(edges) < len(names) * (len(names) - 1) // 2
            for note, grid, edges, names in results[3:]
        )
    )
    notes = []
    for note, grid, edges, names in results[:3]:
        top = max(
            (grid[i][j] for i, j in combinations(range(len(names)), 2)), default=None
        )
        notes.append(
            (
                'One molecule.'
                if top is None
                else f'Maximum between distinct inputs {top:.4f}, below {cut:g}.'
            )
            + note
            + "。"
        )
    rows = []
    for j, (_, _, edges, names) in enumerate(results[3:], 1):
        rows.extend(
            [
                [j, names[a], names[b], round(v, 6)]
                for (a, b), v in sorted(edges.items(), key=lambda z: -z[1])
            ]
        )
    reason = f'Morgan radius 2 with 2048 bits and Tanimoto cutoff {cut:g} gives no qualifying pairs in the original three examples. Extra set 1, {results[3][0]}. Extra set 2, {results[4][0]}.'
    return {"reason": reason, "notes": notes, "rows": rows, "cutoff": cut}


def execution_failure(rec, src):
    if (
        rec.get("source") != "P0"
        or not rec.get("binding", {}).get("comparable")
        or len(rec.get("rows", [])) != 3
    ):
        return
    for j, row in enumerate(rec["rows"], 1):
        err = (row.get("cause") or {}).get("error") or {}
        if row.get("value") is not None:
            continue
        if (
            err.get("type") == "NameError"
            and err.get("message") == "name 'pd' is not defined"
            and "pd." in src
        ):
            return "no", f'Example {j} used undefined pd and returned empty after catching NameError.'
        if (
            err.get("type") == "TypeError"
            and err.get("message")
            == "ClusterData() got an unexpected keyword argument 'threshold'"
            and "Butina.ClusterData" in src
        ):
            return (
                "no",
                f'Example {j} returned empty after catching TypeError. Butina.ClusterData rejects the threshold keyword.',
            )
