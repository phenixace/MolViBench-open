"""Task-wide stress witnesses for MMP ranking and Butina screening."""

import ast
import re
from functools import lru_cache

import numpy as np
from rdkit import Chem
from rdkit.Chem import QED, Crippen, Lipinski
from rdkit.Chem import Descriptors as D
from rdkit.Chem import rdMolDescriptors as RD
from rdkit.ML.Cluster import Butina

from evaluate.v2.chemistry import passes

from .review_assist import ERRORS, sim
from .review_casework import fields
from .review_constraints import canonical, close, get, molecule, require
from .review_l5 import fragments, smi


def mmp_gap(a):
    lib, y = a
    cuts = [list(fragments(s)) for s in lib]
    require(len(set(map(canonical, lib))) == len(lib) == len(y))
    return max(
        abs(y[i] - y[j])
        for i, left in enumerate(cuts)
        for j, right in enumerate(cuts[:i])
        for c, f in left
        for d, g in right
        if c == d and f != g
    )


def mmp_counterexample(args, rows):
    # Each transformation has just one pair in these isosteric controls. A
    # mean, absolute maximum and absolute signed change must therefore agree.
    observed = []
    for a, row in zip(args, rows, strict=True):
        d = fields(row["value"])
        if isinstance(d.get("besttransformation"), dict):
            d = fields(d["besttransformation"])
        value = get(
            d,
            "meanabsoluteactivitychange",
            "meanactivitydelta",
            "meanactivitychange",
            "meandelta",
            "deltaactivity",
            "activitychange",
            "activitydelta",
        )
        require(type(value) in (int, float))
        observed.append(abs(value))
    expected = [mmp_gap(a) for a in args]
    if not all(close(x, y, 1e-6) for x, y in zip(observed, expected)):
        return (
            "no",
            f'After rewriting SMILES, changing order and varying activities in a benzene monosubstitution series, expected maximum absolute difference {expected}, observed {observed}',
            "mmp_control",
        )


@lru_cache(512)
def descriptors(s):
    m = molecule(s)
    return (
        D.MolWt(m),
        Crippen.MolLogP(m),
        Lipinski.NumHDonors(m),
        Lipinski.NumHAcceptors(m),
        RD.CalcTPSA(m),
        RD.CalcNumRotatableBonds(m),
        RD.CalcNumRings(m),
        Chem.GetFormalCharge(m),
        QED.qed(m),
    )


def rescues(src):
    # Require an actual reassignment from the unfiltered hits in a branch.
    tree = ast.parse(src)
    for branch in ast.walk(tree):
        if not isinstance(branch, ast.If):
            continue
        for stmt in branch.body + branch.orelse:
            if not isinstance(stmt, ast.Assign):
                continue
            value = stmt.value.value if isinstance(stmt.value, ast.Subscript) else stmt.value
            if (
                isinstance(value, ast.Name)
                and value.id == "top_hits"
                and any(
                    isinstance(t, ast.Name) and ("passed" in t.id or "filtered" in t.id) for t in stmt.targets
                )
            ):
                return True
    return False


def bypasses(src, lib, result):
    if not isinstance(result, list) or not result or not rescues(src):
        return False
    code = ast.unparse(ast.parse(src)).lower()
    if not (
        re.search(r"mw(?:'\])? (?:>|<=) 500", code)
        and re.search(r"logp(?:'\])? (?:>|<=) 5\b", code)
        and ("violations <= 1" in code or "violations > 1" in code or "unfiltered" in code)
    ):
        return False
    require(all(descriptors(s)[0] > 500 and descriptors(s)[1] > 5 for s in lib))
    return all(smi(x) in lib for x in result)


def filters(profile, x):
    mw, lp, hd, ha, tp, rb, nr, chg, qed = descriptors(x)
    m = molecule(x)
    core = [mw <= 500, lp <= 5, hd <= 5, ha <= 10]
    veber = [tp <= 140, rb <= 10]
    if profile == "heavy":
        return [
            sum([D.ExactMolWt(m) > 500, lp > 5, hd > 5, ha > 10]) <= 1,
            *veber,
            nr <= 8,
            5 <= m.GetNumHeavyAtoms() <= 70,
        ]
    if profile == "charge":
        return [
            100 <= mw <= 500,
            -1 <= lp <= 5,
            hd <= 5,
            ha <= 10,
            *veber,
            abs(chg) <= 1,
        ]
    if profile == "mass":
        return [mw >= 150, *core]
    if profile == "alerts":
        return [sum(not ok for ok in core) <= 1, *veber, passes(x, "PAINS"), qed >= 0.4]
    if profile == "aromatic":
        return [
            150 <= mw <= 550,
            -1 <= lp <= 5,
            hd <= 5,
            ha <= 10,
            *veber,
            RD.CalcNumAromaticRings(m) <= 4,
            RD.CalcFractionCSP3(m) >= 0.1,
            qed >= 0.3,
        ]
    if profile == "pains":
        return [mw >= 150, *core, *veber, passes(x, "PAINS")]
    require(profile == "composite")
    return [*core, *veber, nr <= 6, all(core), qed >= 0.3, passes(x, "PAINS")]


def profiles(src, stage):
    # Only corroborate a policy supported by the submission. No shared ADMET
    # threshold or canonical answer list is imposed on an open P0 task.
    code = src.lower()
    if not all(token in code for token in ("butina", "clusterdata", "tanimoto", "morgan", "100", "logp")):
        return
    if "mw_min" in code and "formal_charge" in code:
        yield "charge"
    if stage == "P1":
        if "pains" in code and "qed" in code and "0.35" in code:
            yield "composite"
        return
    if "getnumheavyatoms" in code and "exactmolwt" in code and "70" in code:
        yield "heavy"
    if "pains" in code and "qed" in code and "0.65" in code:
        yield "alerts"
    if "550" in code and "fractioncsp3" in code:
        yield "aromatic"
    if "150" in code and "pains" in code:
        yield "pains"
    if "150" in code and "argsort" in code:
        yield "mass"


def check_screen(profile, stage, arg, row):
    query, lib, *_ = arg
    lib = list(map(canonical, lib))
    require(len(lib) == len(set(lib)) and lib)
    v = row["value"]
    d = v if isinstance(v, dict) else {}
    ch = profile == "charge"
    method = (2048, ch)
    similarity = {s: sim(query, s, method) for s in lib}
    rank = sorted(
        lib,
        key=lambda s: (
            -similarity[s],
            descriptors(s)[0] if profile == "composite" else lib.index(s),
        ),
    )
    top = rank[:100]
    if profile == "mass":
        top = [lib[i] for i in np.argsort([similarity[s] for s in lib])[::-1][:100] if similarity[lib[i]] > 0]
    if profile in ("alerts", "aromatic"):
        actual = list(map(smi, get(d, "top_similarity_hits", "top_hits")))
        require(
            len(set(actual)) == len(top) and [similarity[s] for s in actual] == [similarity[s] for s in top]
        )
        top = actual
    if "top_100" in d:
        require(list(map(smi, d["top_100"])) == top)
    stages = [[canonical(query)], lib] + ([rank] if ch else []) + [top]
    flags = {x: filters(profile, x) for x in top}
    keep = top
    for j in range(len(next(iter(flags.values()), []))):
        keep = [x for x in keep if flags[x][j]]
        stages.append(keep)
        if not keep and not ch:
            break
    stages.append(keep)
    cutoff = 0.35 if profile in {"aromatic", "composite"} else 0.40
    groups = [[0]] if keep else []
    if len(keep) > 1:
        distances = [1 - sim(t, u, method) for j, t in enumerate(keep) for u in keep[:j]]
        groups = list(
            map(
                list,
                Butina.ClusterData(
                    distances,
                    len(keep),
                    cutoff,
                    isDistData=True,
                    reordering=profile in {"alerts", "charge", "composite"},
                ),
            )
        )
        require([e[1] for e in row["events"] if e[0] == "ClusterData"] == [groups])
    batches = [[keep[j] for j in g] for g in groups]

    def key(s):
        score = similarity[s]
        qed = descriptors(s)[-1]
        if profile == "alerts":
            return (round(0.65 * round(score, 4) + 0.35 * qed, 4), round(score, 4), qed)
        if profile == "composite":
            return (0.6 * score + 0.4 * qed, score, -descriptors(s)[0])
        if profile in {"charge", "aromatic"}:
            return (score, qed)
        return (score,)

    selected = get(d, "selected", "selected_hits", "selected_per_cluster") if d else (v or [])
    chosen = list(map(smi, selected))
    require(len(groups) == len(chosen) == len(set(chosen)))
    for group in batches:
        (rep,) = set(chosen).intersection(group)
        require(key(rep) == max(map(key, group)))
    if stage == "P1":
        require(profile in {"charge", "composite"} and (d.get("method") or d.get("criteria")))
        if ch:
            require([list(map(smi, g["members"])) for g in d["clusters"]] == batches)
            reps = [smi(g["representative"]) for g in d["clusters"]]
        else:
            stages.extend(batches)
            reps = [canonical(g["representative_smiles"]) for g in d["clusters"]]
            require(all(close(t["score"], key(smi(t))[0], 0.000051) for t in selected))
        require(reps == [max(group, key=key) for group in batches])
        stages.append(sorted(reps, key=key, reverse=True))
        require(stages[-1] == chosen)
        for wanted, r in zip(stages, d["stages"], strict=True):
            members = get(r, "molecules", "retained_molecules")
            require(
                len(wanted) == get(r, "n_molecules", "retained_count") and list(map(smi, members)) == wanted
            )
            for s, t in zip(wanted, members):
                if "similarity" in t or "max_similarity" in t:
                    require(
                        close(
                            get(t, "similarity", "max_similarity"),
                            similarity[s],
                            0.000051,
                        )
                    )
    return len(keep), len(groups)


def verify(k, stage, src, args, rows, added):
    if k == "L5Q56":
        return mmp_counterexample(added, rows[-len(added) :])
    if bypasses(src, added[-1][1], rows[-1]["value"]):
        return (
            "no",
            "All long-chain controls exceed the program's MW and LogP limits. After filtering to an empty set it returned unfiltered top hits as representatives",
            "filter_bypass",
        )
    for profile in profiles(src, stage):
        try:
            stats = [
                check_screen(profile, stage, a, r) for a, r in zip(list(args) + added, rows, strict=True)
            ]
            require(all(n > c > 0 for n, c in stats[-3:-1]) and stats[-1] == (0, 0))
            return (
                "yes",
                f'Checked two 121-item sets, the empty set and original examples against the declared filters. Survivor and Butina cluster counts {stats}. Representatives agree',
                "butina",
            )
        except ERRORS:
            continue
