"""Evidence for L5Q57. Separate active-level coverage from properties of the selected set."""

import ast
import statistics
from itertools import combinations

from audit.v2.review_assist import ERRORS, canonical, fp_params, prop, sim, structure
from audit.v2.review_constraints import close, molecule, require, scaffold
from audit.v2.review_l5 import smi


def default(src, key):
    for fn in ast.parse(src).body:
        if isinstance(fn, ast.FunctionDef) and fn.name == "level_function":
            for arg, value in zip(reversed(fn.args.args), reversed(fn.args.defaults)):
                if arg.arg == key:
                    return ast.literal_eval(value)


def width(items, key):
    values = [prop(s, key) for s in items]
    return max(values) - min(values)


def coverage(stage, lib, v, src):
    require(isinstance(v, dict))
    lib = list(map(canonical, lib))
    raw = v.get("library", v.get("generated_candidates", v.get("candidates")))
    require(isinstance(raw, list))
    ps = [canonical(structure(57, x)) for x in raw]
    if not ps:
        return {"issue": 'The candidate library contains no new structures.'}
    if set(ps) <= set(lib):
        return {"issue": 'Only the original actives were returned.'}
    split = sum("." in s for s in ps)
    if split:
        return {"issue": f'Of {len(ps)} items, {split} are disconnected. Coverage alone cannot establish validity.'}
    require(len(ps) > 1 and len(set(ps)) == len(ps) and not set(ps) & set(lib))
    for s in ps:
        smi(s)
    method = (2048, False) if stage == "P2" else fp_params(src)
    if not method and "GetMorganFingerprintAsBitVect" in src and "candidate_scores" in v:
        method = (2048, False)
    require(method)
    sims = [[sim(x, y, method) for y in lib] for x in ps]
    peak = [max(col) for col in zip(*sims)]
    diversity = statistics.mean(1 - sim(a, b, method) for a, b in combinations(ps, 2))
    metrics = v.get("coverage_metrics", {})
    params = v.get("parameters", {})
    summary = v.get("summary", {})
    if not isinstance(summary, dict):
        summary = {}
    cov = v.get("coverage", metrics.get("coverage", {}))
    reported_div = v.get(
        "internal_diversity", v.get("diversity", metrics.get("internal_diversity", metrics.get("diversity")))
    )
    if isinstance(reported_div, dict):
        reported_div = next(
            (
                reported_div[k]
                for k in (
                    "mean_pairwise_candidate_distance",
                    "mean_pairwise_tanimoto_distance",
                    "value",
                    "mean_pairwise_distance",
                )
                if k in reported_div
            ),
            None,
        )
    if reported_div is None:
        reported_div = summary.get(
            "diversity_score_1_minus_mean_pairwise_tanimoto",
            v.get("diversity_metrics", {}).get("mean_internal_diversity"),
        )
    if reported_div is not None:
        require(close(reported_div, diversity, 0.00055))
    result = {"n": len(ps), "div": diversity, "peak": peak, "lib": lib, "floor": min(map(max, sims))}

    if "chemical_space_coverage" in metrics:
        if "similarity_coverage" in metrics:
            actual = statistics.mean(
                [
                    statistics.mean(peak),
                    *(min(1, width(ps, k) / max(1, width(lib, k))) for k in ("mw", "logp")),
                ]
            )
            kind = 'Nearest-neighbor similarity combined with MW and LogP spans'
        else:
            actual = statistics.mean(
                min(1, width(ps, k) / width(lib, k) / 2) if width(lib, k) > 0 else 0.5
                for k in ("mw", "logp", "tpsa")
            )
            kind = 'Ratios of MW, LogP and TPSA spans only'
        return dict(result, kind=kind, claimed=metrics["chemical_space_coverage"], actual=actual)
    if "scaffold_coverage" in v and "coverage" not in v and "coverage_fraction" not in v:
        a, b = ({scaffold(molecule(x)) for x in pool} for pool in [lib, ps])
        return dict(
            result, kind='Murcko scaffold coverage of known compounds', claimed=v["scaffold_coverage"], actual=len(a & b) / len(a)
        )
    if "coverage_at_threshold" in summary:
        threshold, reported = summary["coverage_similarity_threshold"], summary["coverage_at_threshold"]
    elif "coverage_fraction" in v:
        threshold, reported = (
            v.get("coverage_threshold", params.get("coverage_similarity")),
            v["coverage_fraction"],
        )
    elif isinstance(cov, dict) and "coverage_fraction" in cov and "sufficient_coverage" in cov:
        # This separate target is the desired fraction, not a pairwise similarity cutoff.
        threshold, reported = default(src, "similarity_threshold"), cov["coverage_fraction"]
    elif isinstance(cov, dict) and ("fraction_actives_covered" in cov or "active_coverage_fraction" in cov):
        threshold = cov.get(
            "similarity_threshold", cov.get("coverage_threshold", params.get("coverage_threshold"))
        )
        reported = cov.get("fraction_actives_covered", cov.get("active_coverage_fraction"))
    elif type(cov) in (float, int):
        threshold = (
            0.6 if stage == "P2" else v.get("similarity_threshold", params.get("similarity_threshold"))
        )
        reported = cov
    elif "property_ranges" in metrics and "mean_similarity_to_actives" in metrics:
        return dict(
            result, issue='Mean similarity to known molecules, property ranges and diversity are reported, but coverage of known compounds is missing.'
        )
    else:
        raise ValueError()
    require(type(threshold) in (float, int) and 0 < threshold <= 1)
    counts = [sum(z >= threshold for z in col) for col in zip(*sims)]
    n = sum(x > 0 for x in counts)
    result.update(
        kind=f'Known compounds covered · Tanimoto ≥ {threshold:g} · {n}/{len(lib)}',
        threshold=threshold,
        counts=counts,
        actual=n / len(lib),
        claimed=reported,
    )
    if isinstance(v.get("per_active"), dict) and stage == "P0":
        # Sufficient positive evidence for explicit, thresholded coverage with
        # per-active maxima, counts and status, tied to the final candidate list.
        details = {canonical(x): row for x, row in v["per_active"].items()}
        require(set(details) == set(lib) and list(map(canonical, v["actives"])) == lib)
        require(close(default(src, "similarity_threshold"), threshold, 1e-9) and method == fp_params(src))
        require(v["n_selected"] == len(ps) and v["n_actives"] == len(lib) and v["covered_actives"] == n)
        require(set(map(canonical, v["uncovered_actives"])) == {s for s, c in zip(lib, counts) if not c})
        require(close(v["mean_max_similarity"], statistics.mean(peak), 0.000051))
        require(close(reported_div, diversity, 0.000051) and close(reported, n / len(lib), 0.000051))
        require(result["floor"] >= threshold and diversity > 0)
        for s, c, hi in zip(lib, counts, peak, strict=True):
            row = details[s]
            require(
                close(row["max_similarity"], hi, 0.000051)
                and row["n_similar"] == c
                and row["covered"] is bool(c)
            )
        a, b = ({scaffold(molecule(x)) for x in pool} for pool in [lib, ps])
        require(a and close(v["scaffold_coverage"], len(a & b) / len(a), 0.000051))
        require(v["n_scaffolds"] == len(b) and v["novelty"] == 1)
        result["verified"] = True
    return result


def verify(inputs, rows, src):
    try:
        require(len(rows) == len(inputs) >= 2)
        checks = [coverage("P0", lib, r["value"], src) for (lib,), r in zip(inputs, rows, strict=True)]
        require(all(d.get("verified") for d in checks))
        return "yes", "。".join(
            f"Set {j} has {d['n']} new candidates, {d['kind']}, diversity {d['div']:.4f}"
            for j, d in enumerate(checks, 1)
        ) + '. Verified nearest similarity, hit count and coverage per active.'
    except ERRORS:
        return None


def summary(stage, lib, v, src):
    try:
        m = coverage(stage, lib, v, src)
        if "issue" in m:
            return m["issue"]
        return f"{m['kind']}, reported {m['claimed']:.4f}, recomputed {m['actual']:.4f}. Selected {m['n']} items with recomputed internal diversity {m['div']:.4f}."
    except ERRORS:
        return ""
