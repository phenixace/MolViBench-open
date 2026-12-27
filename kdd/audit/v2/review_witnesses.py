"""Additional sufficient conditions on stored executions. Unknown formats abstain."""

import ast
import re
from collections import Counter
from functools import lru_cache

import numpy as np
from rdkit import Chem
from rdkit.Chem import QED, Crippen

from . import review_fingerprints, review_random_checks, review_scaffolds
from .review_assist import ERRORS, fp_params, sim
from .review_casework import fields
from .review_constraints import canonical, close, get, molecule, require
from .review_l5 import smi


def atom_output(k, pred, ref):
    if k == "L1Q29":
        expected = Counter(str(v) for v in ref)
        return (
            isinstance(pred, dict) and all(type(x) is int for x in pred.values()) and pred == dict(expected)
        )
    if isinstance(pred, dict):
        require(set(pred) == set(ref))
        pred = [pred[str(i)] for i in range(len(ref))]
    require(isinstance(pred, list) and len(pred) == len(ref))
    for i, x in enumerate(pred):
        y = ref[str(i)]
        if k == "L1Q57":
            require((x is y is None) or close(x, y, 0.00005001))
        else:
            require((x is y is None) or isinstance(x, str) and x.upper() == y)
    return True


def random_edit(k, stage, rec, args):
    raw = rec["random_replay"]
    cases = raw["cases"]
    require(
        raw["seeds"] >= 60
        and cases
        and [c["input"] for c in cases if not c["probe"]] == [a[0] if a else None for a in args]
    )
    counts = Counter()
    for c in cases:
        require(sum(c["counts"].values()) == raw["seeds"])
        counts.update(c["counts"])
    require(dict(counts) == raw["counts"])
    if k not in set(review_random_checks.ADD) | {
        "L2Q35",
        "L2Q37",
        "L2Q38",
        "L2Q39",
        "L2Q40",
        "L3Q40",
        "L3Q41",
    }:
        return
    if counts["invalid"] and stage == "P0":
        return (
            "no",
            f"Of {sum(counts.values())} repetitions, {counts['invalid']} returned unparseable or chemically invalid structures",
            "random",
        )
    if stage != "P0":
        require(k in {"L2Q15", "L2Q16", "L2Q17", "L2Q18", "L2Q35"} and stage == "P1")
    feasible = [c for c in cases if not c["no_site"]]
    require(feasible and any(c["distinct"] > 1 for c in feasible))
    for c in cases:
        got = set(c["counts"])
        if c["no_site"]:
            require(got <= {"empty", "signal", "same"})
        elif k == "L2Q39" and stage == "P0":
            require("verified" in got and got <= {"same", "verified"})
        else:
            require(got == {"verified"})
    return (
        "yes",
        f"Verified valid edits across {raw['seeds']} seeds per input and observed multiple valid outcomes",
        "random",
    )


def scaffold(stage, rec, args):
    replay = rec["scaffold_review"]
    require(replay["keyword"] and len(args) == len(replay["explicit"]) == len(replay["repeats"]) == 2)
    require(all(replay["repeats"]) and replay["control_repeat"] and replay["distinct"] > 1)
    require(not replay["control_error"] and not replay["control_overlap"])
    for a, run in zip(args, replay["explicit"]):
        strings = a[0]
        require("error" not in run)
        parsed = review_scaffolds.partition(strings, [run["train"], run["test"]])
        require(not parsed["overlap"] and parsed["train"] and parsed["test"])
        if stage != "P0":
            require(run["indexed"])
            sizes = Counter(map(review_scaffolds.scaffold, strings)).values()
            best = review_scaffolds.closest_test(sizes)
            if len(parsed["test"]) not in best:
                if stage == "P2":
                    return (
                        "no",
                        'A nonempty test split closer to 20% is possible without splitting scaffolds',
                        "murcko",
                    )
                return
    return (
        "yes",
        'Verified seed reproducibility, variation across seeds, complete indices and disjoint scaffolds. Follow-up checked the closest split to 20%.',
        "murcko",
    )


def mirror(stage, args, rows, src):
    method = fp_params(src)
    require(method)
    if stage == "P2":
        require(method == (2048, True))
    both = set()
    for (s,), r in zip(args, rows, strict=True):
        m = Chem.MolFromSmiles(s)
        centers = Chem.FindMolChiralCenters(m, includeUnassigned=True)
        v = r["value"]
        d = fields(v)
        flag = get(
            d,
            "hascenter",
            "hasstereocenter",
            "haschiralcenter",
            "hastetrahedralstereocenter",
        )
        original = get(d, "original", "originalsmiles", "inputsmiles")
        other = get(d, "mirror", "enantiomer", "enantiomersmiles", "mirrorsmiles")
        score = get(d, "similarity", "tanimotosimilarity", "tanimoto")
        both.add(bool(centers))
        if not centers:
            require((flag is False and score is None and other is None) or (stage == "P0" and v is None))
            continue
        require(flag is not False and len(centers) == 1 and centers[0][1] in ("R", "S"))
        if stage != "P0" or original is not None:
            require(canonical(original) == canonical(s))
        m.GetAtomWithIdx(centers[0][0]).InvertChirality()
        target = Chem.MolToSmiles(m)
        require(canonical(other) == target and canonical(s) != target)
        description = " ".join(
            str(d.get(name, ""))
            for name in (
                "method",
                "similaritymethod",
                "measure",
                "similaritymeasure",
                "fingerprint",
                "similaritydefinition",
                "metric",
            )
        ).lower()
        require("tanimoto" in description and ("morgan" in description or "ecfp4" in description))
        require(close(score, sim(s, target, method), 0.00051))
    require(both == {True, False})
    return (
        "yes",
        f'Verified the parent, single-center inversion and achiral branch. Recomputed Morgan Tanimoto with chirality set to {method[1]}',
        "mirror",
    )


@lru_cache(2048)
def split_pairs(s):
    m = molecule(s)
    result = set()
    for b in m.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        a, c = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        rw = Chem.RWMol(m)
        rw.RemoveBond(a, c)
        for site in (a, c):
            atom = rw.GetAtomWithIdx(site)
            if atom.GetIsAromatic() and atom.GetAtomicNum() == 7:
                atom.SetNumExplicitHs(1)
        try:
            parts = Chem.GetMolFrags(rw.GetMol(), asMols=True)
        except (ValueError, RuntimeError):
            continue
        if len(parts) == 2:
            result.add(tuple(sorted(Chem.MolToSmiles(p) for p in parts)))
    return result


@lru_cache(1024)
def partner(s):
    if "*" not in s:
        return canonical(s)
    m = Chem.MolFromSmiles(s)
    require(sum(a.GetAtomicNum() == 0 for a in m.GetAtoms()) == 1)
    m = Chem.DeleteSubstructs(m, Chem.MolFromSmarts("[#0]"))
    Chem.SanitizeMol(m)
    return Chem.MolToSmiles(m)


def joined(parent, v):
    prod = get(v, "products", "all_products")
    kept = v["survivors"]
    require(isinstance(prod, list) and prod and isinstance(kept, list))
    observed = [smi(p) for p in prod]
    require(len(observed) == len(set(observed)) == v.get("n_products", len(prod)))
    expected = set()
    for s, t in zip(observed, prod):
        cuts = split_pairs(s)
        if isinstance(t, dict):
            sources = t.get("sources") or [(r["fragment"], r["other_fragment"]) for r in t["source_pairs"]]
            require(
                sources
                and all(
                    canonical(a) == canonical(parent) and tuple(sorted((canonical(a), partner(b)))) in cuts
                    for a, b in sources
                )
            )
        else:
            require(
                canonical(v["source_fragment"]) == canonical(parent)
                and any(
                    tuple(sorted((canonical(parent), partner(b)))) in cuts for b in v["partner_fragments"]
                )
            )
        logp = Crippen.MolLogP(molecule(s))
        if 2 <= logp <= 4:
            expected.add(s)
        if isinstance(t, dict):
            require(
                close(t.get("logp", logp), logp, 0.00051)
                and t.get("passes_logp", s in expected) is (s in expected)
            )
    selected = [smi(p) for p in kept]
    require(set(selected) == expected and len(selected) == len(expected) == v.get("n_survivors", len(kept)))
    for s, t in zip(selected, kept):
        m = molecule(s)
        require(close(t["logp"], Crippen.MolLogP(m), 0.00051) and close(t["qed"], QED.qed(m), 0.00051))
    return len(expected)


def greedy(lib, v, stage):
    indices = get(v, "selection_order", "input_indices", "selected_indices")
    require(
        isinstance(indices, list)
        and len(indices) == min(20, len(lib))
        and all(type(i) is int for i in indices)
    )
    require(
        indices
        and indices[0] == get(v, "starting_index", "starting_point")
        and (stage != "P2" or indices[0] == 0)
    )
    require(re.search(r"1\s*-\s*tanimoto", v["distance_measure"], re.IGNORECASE))
    remaining = set(range(len(lib)))
    taken = []
    for i in indices:
        require(i in remaining)
        if taken and len(lib) > 20:

            def closest(j):
                return max(sim(lib[j], lib[z], (2048, False)) for z in taken)

            require(closest(i) <= min(map(closest, remaining)) + 1e-8)
        taken.append(i)
        remaining.remove(i)
    if "selected_smiles" in v:
        require([canonical(lib[i]) for i in indices] == list(map(canonical, v["selected_smiles"])))
    if "starting_smiles" in v:
        require(canonical(v["starting_smiles"]) == canonical(lib[indices[0]]))


def maxmin(src, stage, args, values):
    tree = ast.parse(src)
    fn = next(f for f in tree.body if isinstance(f, ast.FunctionDef) and f.name == "level_function")
    defaults = {a.arg: x for a, x in zip(fn.args.args[::-1], fn.args.defaults[::-1])}
    seen = False
    for call in ast.walk(fn):
        if not isinstance(call, ast.Call):
            continue
        name = getattr(call.func, "attr", "")
        if name not in {"GetMorganFingerprintAsBitVect", "GetMorganGenerator"}:
            continue
        old = name.endswith("BitVect")
        kw = {x.arg: x.value for x in call.keywords}

        def val(key, pos, default, *, kwargs=kw, args=call.args):
            node = kwargs.get(key, args[pos] if pos < len(args) else None)
            if isinstance(node, ast.Name):
                node = defaults[node.id]
            return ast.literal_eval(node) if node is not None else default

        require(val("radius", int(old), None) == 2 and val("nBits" if old else "fpSize", 2, 2048) == 2048)
        require(val("useChirality" if old else "includeChirality", 4, False) is False)
        require(
            set(kw) <= {"radius", "nBits", "fpSize", "useChirality", "includeChirality"}
            and len(call.args) <= (3 if old else 1)
        )
        seen = True
    require(seen and any(len(a[0]) > 20 for a in args))
    for a, v in zip(args, values, strict=True):
        greedy(a[0], v, stage)
    return (
        "yes",
        'Verified distance, starting point and selection steps with achiral 2048-bit Morgan radius 2 MaxMin, allowing ties',
        "maxmin",
    )


def conformer(s, raw, run):
    require(run["meta"]["kind"] == "Mol" and canonical(s) == canonical(raw) == canonical(run["value"]))
    obj = run["meta"]["mols"][0]
    xyz = np.asarray(obj["xyz"], dtype=float)
    require(obj["three"] > 0 and xyz.shape == (obj["atoms"], 3) and np.isfinite(xyz).all())
    require(obj["bonds"] and all(0.65 < np.linalg.norm(xyz[i] - xyz[j]) < 2.5 for i, j in obj["bonds"]))
    return np.linalg.matrix_rank(xyz - xyz.mean(axis=0), tol=1.0e-4) == 3


def verify(k, stage, rec, card, source):
    if rec.get("source") != stage or not rec.get("rows") or rec.get("unbound") or rec.get("reason"):
        return
    args = rec.get("inputs", []) if card["pending"] else [a for a, _ in card["examples"]]
    rows = rec["rows"]
    if len(args) != len(rows) or len(rows) < 2:
        return
    if k.startswith("L5") and rec.get("control_rows"):
        from . import review_controls, review_pipeline

        try:
            return review_pipeline.verify(
                k, stage, source, args, rec["control_rows"], review_controls.controls(k)
            )
        except ERRORS:
            return
    if not rec.get("binding", {}).get("comparable", True) or any(
        (x or {}).get("unverified") for x in rec.get("return_meta", [])
    ):
        return
    if any("value" not in r or "error" in r or (r.get("cause") or {}).get("error") for r in rows):
        return
    values = [r["value"] for r in rows]
    try:
        if rec.get("random_replay"):
            return random_edit(k, stage, rec, args)
        if k == "L3Q71" and rec.get("scaffold_review"):
            return scaffold(stage, rec, args)
        if k in {"L1Q29", "L1Q57", "L1Q63"} and (stage == "P0" or (stage == "P1" and k != "L1Q29")):
            refs = [ref for _, ref in card["examples"]]
            require(all(atom_output(k, x, y) for x, y in zip(values, refs, strict=True)))
            return "yes", 'Verified atom properties in input order or the complete valence electron distribution', "atom_values"
        if k == "L1Q52" and stage == "P0":
            for (s,), v in zip(args, values):
                organic = {
                    canonical(z): molecule(z).GetNumHeavyAtoms()
                    for z in s.split(".")
                    if any(a.GetAtomicNum() == 6 for a in Chem.MolFromSmiles(z).GetAtoms())
                }
                if not organic:
                    if v not in (None, [], {}, ""):
                        if isinstance(v, str) and canonical(v) in set(map(canonical, s.split("."))):
                            return (
                                "no",
                                'An inorganic ion was returned as an organic fragment for a purely inorganic salt',
                                "organic",
                            )
                        return
                else:
                    require(organic[canonical(v)] == max(organic.values()))
            return (
                "yes",
                'Verified largest organic fragments, allowing heavy-atom ties and empty results without an organic fragment',
                "organic",
            )
        if k == "L2Q19" and stage == "P0":
            ranks = [
                conformer(a[0], v, replay)
                for a, v, replay in zip(args, values, rec["control_rows"], strict=True)
            ]
            require(any(ranks))
            return (
                "yes",
                f'All {len(ranks)} molecules returned Mol objects with finite 3D coordinates and plausible bond lengths. {sum(ranks)} conformers were nonplanar',
                "mol3d",
            )
        if k in {"L2Q4", "L2Q5", "L2Q53", "L2Q54", "L3Q53"} and stage == "P0":
            kinds = {review_fingerprints.check(k, stage, a, v) for a, v in zip(args, values)}
            require(len(kinds) == 1 and None not in kinds)
            return (
                "yes",
                'Verified vector length and all nonzero entries using the same encoding, ' + kinds.pop(),
                "sparse",
            )
        if k == "L4Q13" and rec.get("mirror_extra"):
            add, full = rec["mirror_extra"]
            return mirror(stage, args + add, full, source)
        if k == "L5Q47" and stage == "P1":
            survivors = [joined(a[0], v) for a, v in zip(args, values)]
            require(sum(survivors) > 0)
            return (
                "yes",
                f'Verified single-bond cuts, provenance, deduplication and complete selection with unrounded Crippen LogP and QED. Retained {survivors} per case',
                "logp_join",
            )
        if k == "L5Q51" and stage in ("P1", "P2"):
            return maxmin(source, stage, args, values)
    except ERRORS:
        return
