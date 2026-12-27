"""Additional L5 witnesses. Accept only verified complete examples, fail on counterexamples.
The verifier receives no human decision, judge score, candidate ID or model name.
"""

import math
import re
import statistics
from collections import Counter
from itertools import combinations, pairwise

from rdkit import Chem
from rdkit.Chem import Descriptors as D
from rdkit.Chem import rdFingerprintGenerator as FG

from audit.v2.review_assist import ERRORS, fp_params, prop, sim
from audit.v2.review_casework import clean, empty, fields
from audit.v2.review_choices import signature
from audit.v2.review_constraints import (
    canonical,
    close,
    get,
    molecule,
    require,
    scaffold,
)
from audit.v2.review_sources import extract_code


class Counterexample(ValueError):
    pass


def disprove(msg):
    raise Counterexample(msg)


def names(d, keys):
    return get(d, *keys.split())


def smi(x):
    if isinstance(x, dict):
        x = names(
            fields(x),
            "smiles canonicalsmiles molecule mol smilesstring structure derivativesmiles productsmiles newsmiles modifiedsmiles replacementsmiles morphedsmiles newmolecule optimizedsmiles outputsmiles candidatesmiles isomer",
        )
    elif isinstance(x, list):
        x = x[0]
    require(isinstance(x, str))
    v = canonical(x)
    molecule(v)
    return v


def items(v, keys):
    if isinstance(v, dict):
        v = names(fields(v), keys)
    require(isinstance(v, list))
    return v


def fold(v):
    if isinstance(v, dict):
        d = fields(v)
        for k in ("properties", "newproperties", "measurements", "descriptors", "after"):
            if isinstance(d.get(k), dict):
                d.update(fields(d[k]))
        return d
    return {}


NAMES = {
    "mw": "mw molweight molecularweight molwt averagemolecularweight averagemw",
    "tpsa": "tpsa",
    "logp": "logp clogp crippenlogp",
    "qed": "qed qedscore",
    "sa": "sascore sa score",
    "heavy": "heavyatoms heavyatomcount numheavyatoms",
    "rot": "rot rotb rotatablebonds numrotatablebonds",
    "hbd": "hbd numhdonors hdonors",
    "hba": "hba numhacceptors hacceptors",
}


def read(d, key, before=False):
    keys = NAMES[key].split()
    if before:
        return get(
            d,
            *[k + "before" for k in keys],
            *[p + k for k in keys for p in ("original", "parent", "input", "initial", "before")],
        )
    return get(
        d,
        *[k + "after" for k in keys],
        *[
            p + k
            for k in keys
            for p in ("new", "derivative", "product", "modified", "optimized", "output", "after")
        ],
        *keys,
    )


def check_prop(d, s, key, needed=False, tol=None):
    val = read(d, key)
    if val is not None or needed:
        require(close(val, prop(s, key), tol if tol else 0.00055 if key == "qed" else 0.0051))


def paired(parent, s, k, d, head):
    before = prop(parent, k)
    after = prop(s, k)
    pre = read(d, k, True)
    if pre is None:
        pre = read(head, k, True)
    if pre is None:
        pre = read(fields(head.get("before") or head.get("parent")), k)
    require(close(pre, before, 0.0051))
    check_prop(d, s, k, True)
    return before, after


def attachments(s, core):
    """Set of boundary patterns, including all symmetry-equivalent matches."""
    m = molecule(s)
    return {
        tuple(sum(n.GetIdx() not in match for n in m.GetAtomWithIdx(j).GetNeighbors()) for j in match)
        for match in m.GetSubstructMatches(molecule(core), uniquify=False)
    }


def optim(q, stage, a, v):
    (parent,) = a
    k = {21: "tpsa", 22: "logp", 23: "logp", 24: "tpsa", 26: "mw", 27: "heavy", 28: "sa"}[q]
    head = fields(v)
    rows = names(head, "derivatives candidates results") if head else v
    if not isinstance(rows, list):
        rows = [v]
    require(
        rows and (not head or head.get("nderivatives", head.get("numderivatives", len(rows))) == len(rows))
    )
    core = scaffold(molecule(parent))
    for x in rows:
        d = fold(x)
        s = smi(x)
        if q in (21, 22, 28) or stage != "P0":
            require(core and scaffold(molecule(s)) == core)
        if stage != "P0" and (q in (21, 22, 24, 28) or q == 23 and stage == "P2"):
            require(attachments(parent, core) & attachments(s, core))
        if q in (21, 22, 28):
            old, new = paired(parent, s, k, d, head)
            if new >= old if q == 28 else new <= old:
                # A search trajectory can include rejected alternatives alongside
                # an explicitly designated final solution.
                require(not any(key.startswith(("best", "selected", "final")) for key in head))
                disprove(f'For {s}, {k.upper()} changed from {old:.4f} to {new:.4f} in the wrong direction.')
            if stage == "P2" and q == 21:
                require(new - old >= 15 and prop(s, "mw") - prop(parent, "mw") <= 40)
            if stage == "P2" and q == 28:
                require(prop(s, "mw") <= prop(parent, "mw") and prop(s, "heavy") > prop(core, "heavy"))
        if q in (23, 24):
            old, new = paired(parent, s, k, d, head)
            require((2 <= new <= 3) if q == 23 else new < 100)
        if q in (26, 27):
            direction = -1 if q == 26 else 1
            require((prop(s, "heavy") - prop(parent, "heavy")) * direction > 0)
            if q == 26:
                require(
                    prop(s, "mw") < prop(parent, "mw") and molecule(parent).HasSubstructMatch(molecule(s))
                )
                check_prop(d, s, "mw")
            else:
                require(prop(s, "qed") > 0.5 and molecule(s).HasSubstructMatch(molecule(parent)))
                check_prop(d, s, "qed")
            if stage != "P0":
                for metric in ("heavy", "mw" if q == 26 else "qed"):
                    check_prop(d, s, metric, True)
                    prior = read(head, metric, True)
                    if prior is None:
                        prior = read(
                            fields(names(head, "parent before parentmeasurements") or d.get("before")), metric
                        )
                    require(close(prior, prop(parent, metric), 0.0051))
        if stage != "P0":
            require(
                re.search(
                    "edit|site|modif|change|atom.index|operation|position|fragment",
                    str(d) + str(list(head)),
                    re.IGNORECASE,
                )
            )
    return f'Verified {len(rows)} derivatives and target property {k.upper()}'


def isomers(stage, a, v):
    (parent,) = a
    d = fields(v)
    generated = names(d, "isomers isomerslist isomersmiles") if d else v[0]
    require(isinstance(generated, list))
    if not generated:
        disprove('No ring isomers or minimum-TPSA member returned.')
    seen = set()
    categories = set()
    for x in generated:
        s = smi(x)
        if s == canonical(parent):
            disprove(f'The parent {s} is listed as its own constitutional isomer.')
        if prop(s, "formula") != prop(parent, "formula"):
            disprove(f'{s} has a different formula from the parent.')
        rings = molecule(s).GetRingInfo().AtomRings()
        if not rings:
            require(stage != "P0")
            disprove(f'{s} lacks the required single ring.')
        require(len(rings) == 1 and s not in seen)
        if stage != "P0":
            require(prop(s, "ring") != prop(parent, "ring"))
            if any(molecule(s).GetAtomWithIdx(j).GetAtomicNum() == 8 for j in rings[0]):
                categories.add("ether")
            if D.NumHDonors(molecule(s)):
                categories.add("alcohol")
            require(fields(x).get("ringsize") == len(rings[0]))
            require(names(fields(x), "formula molecularformula") == prop(s, "formula"))
            check_prop(fields(x), s, "tpsa", True)
        elif prop(s, "ring") == prop(parent, "ring"):
            require(any(molecule(s).GetAtomWithIdx(j).GetAtomicNum() == 8 for j in rings[0]))
        for k in ("tpsa", "qed"):
            check_prop(fields(x), s, k)
        seen.add(s)
    require(len(seen) >= 2 and (stage == "P0" or len(categories) == 2))
    best = (
        names(d, "minimumtpsamember mintpsaisomer mintpsamember mintpsasmiles minimumtpsa mintpsa")
        if d
        else v[1]
    )
    s = smi(best)
    score = fields(best).get("qed", names(d, "qed mintpsaqed qedofmintpsa mintpsaisomerqed")) if d else v[-1]
    require(s in seen and close(score, prop(s, "qed"), 0.00055))
    target = min(prop(t, "tpsa") for t in seen)
    require(abs(prop(s, "tpsa") - target) < 1e-7)
    return f'{len(seen)} ring isomers of the same formula, minimum TPSA {target:.2f}, QED {score:.4f}'


def morph(stage, a, v):
    (parent,) = a
    rows = items(v, "analogs morphs replacements morphedmolecules variants results")
    old = scaffold(molecule(parent))
    cores = set()
    for row in rows:
        s = smi(row)
        if s == canonical(parent):
            continue
        core = scaffold(molecule(s))
        require(
            core
            and core != old
            and (
                molecule(s).HasSubstructMatch(Chem.MolFromSmarts("CCO[R]"))
                if "CCO" in parent
                else molecule(s).HasSubstructMatch(Chem.MolFromSmarts("CCN[R]"))
            )
        )
        cores.add(core)
        d = fold(row)
        delta = fields(names(d, "delta propertychanges changes deltas"))
        for key in ("qed", "logp", "tpsa"):
            value = read(d, key)
            diff = get(d, "delta" + key, key + "change", key + "delta", "change" + key)
            if diff is None:
                diff = get(delta, key, "delta" + key, key + "change")
            if value is not None:
                check_prop(d, s, key, True)
            if diff is not None:
                require(close(diff, prop(s, key) - prop(parent, key), 0.0051))
            else:
                base = read(d, key, True)
                if base is None:
                    base = read(
                        fields(
                            names(
                                fields(v),
                                "originalproperties parentproperties startingproperties baselineproperties",
                            )
                        ),
                        key,
                    )
                require(close(base, prop(parent, key), 0.0051) and value is not None)
        if stage != "P0":
            require(re.search("ring|scaffold", str(d), re.IGNORECASE))
    require(len(cores) >= 2)
    return f'Verified {len(cores)} new ring systems, side chains and changes in LogP, TPSA and QED'


def ranking(stage, lib, v, events, controls):
    def ranked(out, verify):
        batch = items(
            out, "top5 topmolecules top5molecules results selected rankedmolecules molecules ranking"
        )
        members = [smi(r) for r in batch]
        require(len(set(members)) == len(members) == min(5, len(lib)) and set(members) <= set(lib))
        if verify:
            for j, (s, row) in enumerate(zip(members, batch)):
                d = fields(row)
                if isinstance(row, list) and len(row) >= 3:
                    d = {"qed": row[1], "tpsa": row[2]}
                for k in ("qed", "tpsa"):
                    check_prop(d, s, k, stage == "P1")
                if "rank" in d:
                    require(d["rank"] == j + 1)
        return members

    lib = list(map(canonical, lib))
    members = ranked(v, True)
    require(stage in ("P0", "P1"))
    if len(lib) > 5:
        results = []
        for k, ops in (("qed", ("qed",)), ("tpsa", ("TPSA", "CalcTPSA"))):
            measured = {canonical(s): x for op, s, x in events if op in ops}
            require(set(measured) == set(lib) and all(close(measured[s], prop(s, k), 1e-7) for s in lib))
            updated = ranked(controls[k], False)
            results.append(set(updated) != set(members))
        if stage == "P1":
            for j, s in enumerate(members):
                for t in set(lib) - set(members[: j + 1]):
                    require(not (prop(t, "qed") > prop(s, "qed") and prop(t, "tpsa") < prop(s, "tpsa")))
        if stage == "P0" and not results[1] and len(lib) >= 10 and "tie0" in controls and "tie1" in controls:
            # With all QEDs equal, swap the two TPSA bands. Both runs must select
            # from the same band, so position-only tie-breaking cannot qualify.
            bands = [set(lib[::2]), set(lib[1::2])]
            tied = [set(ranked(controls[f"tie{p}"], False)) for p in (0, 1)]
            if bands[0].isdisjoint(bands[1]) and any(
                all(tied[p] <= bands[p ^ reverse] for p in (0, 1)) for reverse in (0, 1)
            ):
                # In the real examples, these secondary criteria should yield
                # the QED top five, including their order (ties are free).
                require(
                    [prop(s, "qed") for s in members]
                    == sorted((prop(s, "qed") for s in lib), reverse=True)[:5]
                )
                return [results[0], True, True]
        return results
    return None


def scaffold_split(q, stage, a, v, events):
    lib, y = a
    d = fields(v)
    require(len(set(lib)) == len(lib) == len(y))
    fits = [e for e in events if e[0] == "fit"]
    (fit,) = fits
    if q == 63:
        require(fit[1] == "RandomForestRegressor")
    else:
        require("Classifier" in fit[1])
    width = fit[2][1]
    require(width in (512, 1024, 2048, 4096))
    preds = [e for e in events if e[0] == "predict" and e[1] == fit[1] and e[2][0] == len(y) - fit[2][0]]
    (predict,) = preds
    require(fit[3] and predict[3] and events.index(fit) < events.index(predict))
    for chiral in (False, True):
        gen = FG.GetMorganGenerator(radius=2, fpSize=width, includeChirality=chiral)
        ids = {tuple(gen.GetFingerprint(molecule(s)).GetOnBits()): j for j, s in enumerate(lib)}
        if len(ids) == len(lib) and all(tuple(bits) in ids for bits in fit[3] + predict[3]):
            break
    else:
        raise ValueError()
    train, test = ([ids[tuple(b)] for b in z[3]] for z in (fit, predict))
    require(sorted(train + test) == list(range(len(lib))))
    require(all(close(value, y[j], 1e-6) for j, value in zip(train, fit[4], strict=True)))
    if q == 63 or stage == "P2":
        sc = [scaffold(molecule(s)) for s in lib]
        shared = {sc[j] for j in train} & {sc[j] for j in test}
        if shared:
            # Prove leakage independently of stereochemical scaffold conventions.
            both = next(
                (
                    (i, j)
                    for i in train
                    for j in test
                    if sc[i] == sc[j] and sc[i] and not any(z in (lib[i] + lib[j]) for z in "@/\\")
                ),
                None,
            )
            if both:
                disprove(
                    f'Training and test fingerprints map to inputs {both[0]} and {both[1]} (zero-based) with shared scaffold {sc[both[0]]}.'
                )
            raise ValueError()
    if stage != "P0":
        for part, idx in [("train", train), ("test", test)]:
            require(sorted(get(d, part + "indices", part + "originalindices")) == sorted(idx))
    truth = [y[j] for j in test]
    if q == 55 and stage == "P2":
        sizes = {0}
        for n in Counter(sc).values():
            sizes |= {x + n for x in sizes}
        require(abs(5 * len(test) - len(y)) == min(abs(5 * n - len(y)) for n in sizes if 0 < n < len(y)))
    hit = predict[4]
    require(len(test) == len(hit) >= 2)
    if q == 63:
        ss = sum((a - b) ** 2 for a, b in zip(truth, hit))
        r2 = 1 - ss / sum((z - statistics.mean(truth)) ** 2 for z in truth)
        rmse = math.sqrt(ss / len(test))
        require(
            close(names(d, "r2test testr2 r2 rsquared"), r2, 0.00051)
            and close(names(d, "rmsetest testrmse rmse"), rmse, 0.00051)
        )
        if stage != "P0":
            values = names(d, "testpredictions ypred predictions")
            require(all(close(z, p, 0.00051) for z, p in zip(values, hit, strict=True)))
        return f'Recovered {len(train)} training and {len(test)} test records from Morgan fingerprints. Scaffolds are disjoint. Recomputed R² {r2:.4f} and RMSE {rmse:.4f}'
    records = names(d, "testrecords testdetails")
    require(len(records) == len(test))
    require({names(fields(z), "index originalindex") for z in records} == set(test))
    for row in records:
        z = fields(row)
        idx = names(z, "index originalindex")
        require(y[idx] == z["truelabel"] and hit[test.index(idx)] == z["predictedlabel"])
    acc = sum(a == b for a, b in zip(truth, hit)) / len(hit)
    require(close(d["accuracy"], acc, 0.00051))
    return f'Verified {len(train)} training and {len(test)} test records, labels and predictions. Accuracy {acc:.2%}'


def condition_stat(row, arr):
    data = fields(row)
    if isinstance(row, list):
        require(len(arr) == len(row) and all(close(a, b, 0.00055) for a, b in zip(sorted(row), sorted(arr))))
        return
    d = fields(data["stats"]) if "stats" in data else data
    require(close(d["mean"], statistics.mean(arr), 0.00055))
    if "count" in d:
        require(d["count"] == len(arr))
    if "values" in data:
        condition_stat(data["values"], arr)
    require("values" in data or ("min" in d and "max" in d) or "std" in d)
    for k, fn in (("min", min), ("max", max), ("median", statistics.median)):
        if k in d:
            require(close(d[k], fn(arr), 0.00055))
    if "std" in d:
        require(
            close(d["std"], statistics.pstdev(arr), 0.00055)
            or len(arr) > 1
            and close(d["std"], statistics.stdev(arr), 0.00055)
        )


def quality(stage, a, v, src):
    lib, ref = a
    d = fields(v)
    valid = [canonical(s) for s in lib if s.strip() and Chem.MolFromSmiles(s)]
    unique = list(dict.fromkeys(valid))
    if not valid:
        raise ValueError()
    refs = {canonical(s) for s in ref if Chem.MolFromSmiles(s)}
    m = fields(names(d, "metrics qualitymetrics summary")) or d
    for k, val in [
        ("validity", len(valid) / len(lib)),
        ("uniqueness", len(unique) / len(valid)),
        ("novelty", len(set(unique) - refs) / len(unique)),
    ]:
        number = get(m, k, k + "rate")
        if not close(number, val, 0.00051):
            if stage != "P0" and type(number) in (float, int) and 0 <= number <= 1:
                disprove(f'{k} equals {val:.5g} with the required denominator. Reported {number:.5g}.')
            raise ValueError()
    method = fp_params(src)
    require(method and (stage != "P2" or method == (2048, False)))
    div = names(m, "internaldiversity intdiv diversity")

    def diversity(batch):
        return (
            statistics.mean(1 - sim(s, t, method) for s, t in combinations(batch, 2))
            if len(batch) > 1
            else 0.0
        )

    if stage == "P2":
        require(close(div, diversity(unique), 0.00051))
    else:
        require(
            (len(unique) < 2 and div is None)
            or any(close(div, diversity(batch), 0.00051) for batch in (valid, unique))
        )
    props = fields(
        names(
            d,
            "generatedpropertydistributions generatedproperties propertydistributions properties propertystats",
        )
    )
    for name in ("generated", "distributions"):
        if name in props:
            props = fields(props[name])
    for subset in [unique] if stage == "P2" else [valid, unique]:
        try:
            for k in ("mw", "logp", "qed"):
                condition_stat(names(props, NAMES[k]), [prop(s, k) for s in subset])
            break
        except ERRORS:
            pass
    else:
        raise ValueError()
    return f'Inputs {len(lib)}, valid {len(valid)}, unique {len(unique)}, novel {len(set(unique) - refs)}. Verified diversity and three property distributions'


def actual_groups(events):
    for event in events:
        if event[0] not in ("ClusterData", "fit_predict"):
            continue
        raw = event[1]
        yield (
            raw
            if event[0] == "ClusterData"
            else [[i for i, x in enumerate(raw) if x == label] for label in set(raw)]
        )


def partition(groups):
    return sorted(sorted(g) for g in groups)


def retained_groups(previous, rec):
    if not previous or not previous.get("l5_trace"):
        return False
    try:
        for old, new, events in zip(
            previous["rows"], rec["rows"], previous["l5_trace"]["events"], strict=True
        ):
            value = fields(new["value"])
            reps = names(value, "representatives selectedsmiles")
            require(Counter(map(smi, old["value"])) == Counter(map(smi, reps)))
            groups = [fields(g)["memberindices"] for g in value["clusters"]]
            require(any(partition(g) == partition(groups) for g in actual_groups(events)))
        return True
    except ERRORS:
        return False


def clustering(q, stage, lib, v, src, events):
    d = fields(v)
    lib = [canonical(s) for s in lib]
    require(re.search("Morgan|Fingerprint|MACCS", src))
    if q == 37:
        groups = []
        reps = []
        for row in d["clusters"]:
            r = fields(row)
            group = r["memberindices"]
            idx = names(r, "representativeindex selectedindex bestindex")
            require(
                idx in group
                and all(lib[j] == canonical(s) for j, s in zip(group, r["membersmiles"], strict=True))
            )
            require(
                all(
                    close(x, prop(lib[j], "qed"), 0.00051)
                    for j, x in zip(group, names(r, "memberqed memberqeds"), strict=True)
                )
            )
            groups.append(group)
            reps.append(idx)
        require(sorted(i for g in groups for i in g) == list(range(len(lib))))
        require([lib[j] for j in reps] == list(map(canonical, names(d, "representatives selectedsmiles"))))
        require(names(d, "method clustering"))
        require(any(partition(g) == partition(groups) for g in actual_groups(events)))
        if stage == "P2":
            require(
                re.search(r"random_state\s*=\s*\d+\b|AgglomerativeClustering\(|Butina\.ClusterData\(", src)
            )
    else:
        kept = [s for s in lib if prop(s, "lip") == 0]
        require(all(any(e[0] == key for e in events) for key in ["MolWt", "MolLogP"]))
        if stage != "P0":
            rows = names(d, "molecules ro5passed")
            require(Counter(smi(w) for w in rows) == Counter(kept))
            groupset = {}
            for obj in rows:
                s = smi(obj)
                r = fold(obj)
                for k in ("mw", "logp", "hba", "hbd", "qed"):
                    check_prop(r, s, k)
                cluster = names(r, "cluster groupid clusterid group")
                require(cluster is not None)
                groupset.setdefault(cluster, []).append((lib.index(s), r["isrepresentative"]))
            groups = []
            reps = []
            for g in groupset.values():
                (rep,) = [idx for idx, flag in g if flag is True]
                groups.append([idx for idx, _ in g])
                reps.append(rep)
            require(d.get("selectionprinciple"))
            require(len(set(lib)) == len(lib))
            require(
                any(
                    partition([[lib.index(kept[j]) for j in g] for g in measured]) == partition(groups)
                    for measured in actual_groups(events)
                )
            )
        else:
            (groups,) = actual_groups(events)
            require(all(groups) and sorted(j for g in groups for j in g) == list(range(len(kept))))
            selected = Counter(smi(x) for x in items(v, "representatives selectedsmiles"))
            require(len(groups) == sum(selected.values()))
            for g in groups:
                (rep,) = [kept[i] for i in g if selected[kept[i]]]
                selected[rep] -= 1
            require(not any(selected.values()))
            return f'The four strict rules kept {len(kept)} molecules. Verified {len(groups)} representatives against actual clusters'
    if stage == "P2":
        require(len(groups) == 3)
    if stage == "P2" or q == 37:
        for cluster, rep in zip(groups, reps, strict=True):
            top = max(prop(lib[j], "qed") for j in cluster)
            if prop(lib[rep], "qed") < top - 1e-6:
                disprove(f'Representative {lib[rep]} has QED below the cluster maximum {top:.5f}.')
    return f'Verified coverage and representatives for {len(groups)} groups' + (
        ', including maximum QED in each group' if q == 37 or stage == "P2" else ""
    )


def geometry(a, v, events):
    (lib,) = a
    d = fields(v)
    pattern = names(d, "mcssmarts commonsubstructuresmarts")
    if not pattern and isinstance(v, list) and v:
        pattern = fields(v[0]).get("mcs")
    query = Chem.MolFromSmarts(pattern)
    require(query and query.GetNumBonds() and all(molecule(s).HasSubstructMatch(query) for s in lib))
    rows = items(v, "keptmolecules convergedmolecules retainedmolecules molecules generatedmolecules")
    opts = [e for e in events if e[0] == "opt"]
    retained = {
        canonical(s)
        for _, s, n, ff, codes, three in opts
        if n <= 200 and ff == "MMFF94" and 0 in codes and three
    }
    require(opts)
    if not rows:
        raise ValueError()
    for item in rows:
        s = smi(item)
        if s in set(map(canonical, lib)):
            disprove(f'Retained input {s} as a new molecule.')
        if not molecule(s).HasSubstructMatch(query):
            disprove(f'Selected {s} lacks the reported common substructure.')
        require(s in retained)
        status = fields(item)
        if status:
            require(status.get("converged", True) is not False)
            require(re.search("converg|optim|status|return.code", str(status), re.IGNORECASE))
        else:
            require(re.search("optim|status|converged", str(v), re.IGNORECASE))
    return f'Verified the shared substructure. All {len(rows)} retained molecules are new and MMFF94 converged within 200 steps'


def maxmin(stage, lib, v, src):
    method = fp_params(src)
    require(method and (stage != "P2" or method == (2048, False)))
    d = fields(v)
    seq = names(d, "inputindices indices selectionorder selectedindices selectedsmiles smiles") if d else v
    require(isinstance(seq, list))
    if stage != "P0":
        require("distance" in str(d).lower() or "distance" in src.lower())
        require(all(type(i) == int or isinstance(i, dict) for i in seq))
    lib = list(map(canonical, lib))
    remaining = set(range(len(lib)))
    order = []
    for obj in seq:
        if type(obj) == dict:
            obj = names(fields(obj), "inputindex index selectedindex")
        if type(obj) == int:
            i = obj
        else:
            i = next(i for i in remaining if lib[i] == smi(obj))
        require(i in remaining)
        order.append(i)
        remaining.remove(i)
    require(len(order) == min(20, len(lib)))
    if stage == "P2":
        require(order[0] == 0)
    if len(lib) > 20:
        taken = set()
        for i in order:
            if taken:

                def nearest(j):
                    return max(sim(lib[j], lib[b], method) for b in taken)

                require(nearest(i) <= min(nearest(j) for j in range(len(lib)) if j not in taken) + 1e-8)
            taken.add(i)
    return f'Verified {len(order)} MaxMin selections, starting index {order[0]}'


def hetero(stage, parent, v, src):
    from audit.v2.review_five import replaced

    d = fields(v)
    rows = names(d, "analogs replacements alternatives") or (v if isinstance(v, list) else [v])
    require(rows)
    method = fp_params(src)
    require(method and (stage != "P2" or method == (2048, False)))
    hits = 0
    for r in rows:
        s = smi(r)
        if s == canonical(parent):
            if r == v and d.get("corereplaced") is True:
                disprove('The proposed heterocycle replacement is identical to the canonical parent.')
            raise ValueError()
        score = sim(s, parent, method)
        val = names(fields(r), "similarity tanimotosimilarity tanimoto")
        if val is None and isinstance(r, list) and len(r) == 2:
            val = r[1]
        require(close(val, score, 0.00055))
        if score <= 0.6:
            if fields(r).get("abovethreshold") is False:
                continue
            if stage == "P2":
                disprove(f'{s} has Morgan Tanimoto {score:.5f}, which does not exceed 0.6.')
            raise ValueError()
        require(replaced(parent, s))
        if stage != "P0":
            require(re.search("ring|core", str(r), re.IGNORECASE))
        hits += 1
    require(hits)
    return f'Verified heterocycle changes, retained side chains and attachment sites. {hits} similarities exceed 0.6'


def check_null(q, stage, a, row, src, events):
    err = (row.get("cause") or {}).get("error") or {}
    if any(
        e[0] == "caught"
        and e[1] in ("AttributeError", "ValueError", "TypeError")
        and re.search(
            "truth value of|invalid format specifier|not supported between instances|missing 1 required positional argument: 'distThresh'",
            e[2],
            re.IGNORECASE,
        )
        for e in events
    ) or re.search(
        "truth value of|invalid format specifier|not supported between instances of 'Atom'|missing 1 required positional argument: 'distThresh'|has no attribute 'FilterCatalog'|has no attribute 'decode'",
        err.get("message", ""),
        re.IGNORECASE,
    ):
        disprove(
            'Internal exception with no result.'
            + (err.get("message") or next(e[2] for e in events if e[0] == "caught"))[:110]
        )
    if not clean(row) or re.search(r"\b(print|savefig|to_csv|write)\s*\(", src):
        return
    if q == 51 and (len(a[0]) > 20 or stage != "P0") and "MolFromSmiles" in src:
        disprove(f'The input has {len(a[0])} valid molecules. No MaxMin subset was returned.')
    if q == 32 and len(a[0]) >= 5 and any(e[0] == "qed" for e in events):
        disprove('QED was called on enough valid molecules, but the top five were missing.')
    if q == 46 and any(e[0] == "opt" for e in events):
        disprove('A 3D optimization ran, but no new structure or optimization status was returned.')
    if q == 63 and any(e[0] == "fit" for e in events):
        disprove('The model was fitted but test R² and RMSE are missing.')


def examine(q, stage, rec, card, source):
    if rec.get("source") != stage or rec.get("reason") or rec.get("unbound"):
        return
    src = source if stage == "P0" else extract_code(source)
    trace = rec.get("l5_trace", {})
    if trace and trace["signature"] != signature(src):
        return
    rows = rec["rows"]
    args = rec.get("inputs", []) if card["pending"] else [a for a, _ in card["examples"]]
    if len(rows) != len(args) or len(rows) < 2:
        return
    if not rec.get("binding", {}).get("comparable", True) and q not in {54, 55, 59, 61, 63}:
        return
    if q == 57 and stage == "P0" and all("value" in row and clean(row) for row in rows):
        from audit.v2.review_coverage import verify

        return verify(args, rows, src)
    if q in {58, 60} and stage == "P0" and all("value" in row and row["value"] is None for row in rows):
        errors = [(row.get("cause") or {}).get("error") or {} for row in rows]
        if q == 60 and all(
            "getNumImplicitHs() called without preceding" in err.get("message", "") for err in errors
        ):
            return "no", 'Each case caught an RDKit implicit-hydrogen precondition failure and returned no library.'
        if q == 60 and all(
            "'EnumerateLibrary' object has no attribute 'Init'" in err.get("message", "") for err in errors
        ):
            return "no", 'EnumerateLibrary has no Init method in this RDKit version. All inputs stopped at that call.'
        if q == 58 and all(
            err.get("type") == "DecoderError" and "invalid symbol" in err.get("message", "") for err in errors
        ):
            return "no", 'Every case caught an invalid generated SELFIES symbol during decoding and returned no optimization result.'
        if q == 58 and all(
            err.get("type") == "IndexError"
            and 0 < err.get("line", 0) <= len(src.splitlines())
            and "fronts[current_front]" in src.splitlines()[err["line"] - 1]
            for err in errors
        ):
            return "no", 'Every case caught an out-of-range index in the nondominated front and returned no result.'
    results = []
    for j, (a, row) in enumerate(zip(args, rows), 1):
        try:
            require("value" in row and not row.get("error") and not row.get("preview"))
            v = row["value"]
            events = trace["events"][j - 1] if trace else []
            if empty(v):
                check_null(q, stage, a, row, src, events)
                raise ValueError()
            require(clean(row))
            if q in {21, 22, 23, 24, 26, 27, 28}:
                result = optim(q, stage, a, v)
            elif q == 29:
                result = hetero(stage, a[0], v, src)
            elif q == 32:
                result = ranking(stage, a[0], v, events, trace["controls"][j - 1])
            elif q in {37, 49}:
                result = clustering(q, stage, a[0], v, src, events)
            elif q == 43:
                result = isomers(stage, a, v)
            elif q == 46 and stage == "P0":
                result = geometry(a, v, events)
            elif q == 51:
                result = maxmin(stage, a[0], v, src)
            elif q == 52:
                result = brics(stage, a[0], v, src, card["examples"][j - 1][1])
            elif q == 53:
                result = morph(stage, a, v)
            elif q in {55, 63}:
                result = scaffold_split(q, stage, a, v, events)
            elif q == 56:
                result = mmp(stage, a, v, src)
            elif q == 57:
                result = focus(stage, a[0], v, src)
            elif q in (59, 61):
                result = screening(q, stage, a, v, src, events)
            elif q == 60:
                result = combinatorial(stage, a, v, src, card["examples"][j - 1][1])
            elif q == 62:
                result = quality(stage, a, v, src)
            else:
                return
            results.append(result)
        except Counterexample as error:
            return "no", f'Example {j} {error}'
        except ERRORS:
            pass
    if len(results) != len(rows):
        return
    if q == 32:
        valid = [r for r in results if r]
        if not valid or not all(any(row[j] for row in valid) for j in range(2)):
            return
        if stage == "P1" and not re.search(
            "trade.off|weight|score|rank|pareto|normaliz", source, re.IGNORECASE
        ):
            return
        if any(len(row) == 3 for row in valid):
            if not all(len(row) == 3 and row[0] for row in valid):
                return
            return (
                "yes",
                (
                    'Verified the top five, reported properties and short lists. Permuting QED changed the selection. Swapping TPSA values under tied QED changed it too. P0 leaves the TPSA direction open.'
                ),
            )
        return (
            "yes",
            'Verified selected structures, counts and values. Independently permuting either QED or TPSA changed the selection.',
        )
    return "yes", "。".join(f'Set {j} {result}' for j, result in enumerate(results, 1)) + "。"


def brics(stage, lib, v, src, ref):
    from audit.v2.review_casework import recombinations

    require("BRICS" in src)
    rows = items(v, "newmolecules generatedmolecules molecules products generated results")
    if not rows:
        if stage != "P0" and ref:
            disprove(f"No new products reported, but fragments from different sources can form {ref[0]['product']}.")
        if stage == "P0" and recombinations(tuple(lib)):
            disprove('No new molecules returned despite valid new products from independent BRICS enumeration.')
        raise ValueError()
    got = set()
    allowed = recombinations(tuple(lib)) if stage == "P0" else {canonical(x["product"]) for x in ref}
    for row in rows:
        raw = (
            names(fields(row), "smiles productsmiles product")
            if isinstance(row, dict)
            else row[0]
            if isinstance(row, list)
            else row
        )
        if isinstance(raw, str) and ("*" in raw or "." in raw):
            disprove(f'Final candidate {raw[:70]} contains an attachment marker or disconnected fragments.')
        s = smi(row)
        if s in set(map(canonical, lib)):
            disprove(f'Input {s} was retained as a new structure.')
        require(s in allowed)
        score = read(fields(row), "qed") if isinstance(row, dict) else row[1]
        require(close(score, prop(s, "qed"), 0.00055))
        if stage != "P0":
            require(s not in got)
            sources = next(z for z in ref if canonical(z["product"]) == s)
            expected = sorted(zip(sources["indices"], sources["fragments"], strict=True))
            require(row["derivations"])
            for proof in row["derivations"]:
                observed = []
                for part in proof["fragments"]:
                    j = part["source_index"]
                    require(canonical(part["source_smiles"]) == canonical(lib[j]))
                    observed.append((j, part["fragment_smiles"]))
                require(sorted(observed) == expected)
        got.add(s)
    if stage != "P0":
        require(got == allowed)
    return f'Reassembled the supplied fragments and verified {len(got)} new connected products and QED'


def combinatorial(stage, a, v, src, ref):
    batch = items(v, "selected candidates finalcandidates molecules")
    require(batch)
    expected = [smi(x) for x in ref["selected"]]
    require(len(expected) < 50)
    got = []
    for item in batch:
        s = names(fields(item), "smiles canonicalsmiles molecule")
        require(isinstance(s, str))
        if "*" in s:
            disprove(f'Output {s} still contains an R-group attachment marker.')
        got.append(smi(item))
    if stage == "P2" and Counter(got) != Counter(expected):
        disprove(f'The supplied sites and four filters yield {len(expected)} survivors. The returned set of {len(got)} differs.')
    require(Counter(got) == Counter(expected) and re.search("maxmin|max_min", src, re.IGNORECASE))
    for s, z in zip(got, batch):
        for k in ("mw", "logp", "tpsa", "qed", "hbd", "hba"):
            check_prop(fold(z), s, k, k in ("mw", "logp"))
    if stage != "P0":
        stages = fields(v)["stagecounts"]
        counts = [x["retained"] for x in stages]
        require(counts[:6] == [ref["stages"][0][1]] + [x[1] for x in ref["stages"]])
        if stage == "P2":
            require(got[0] == min(expected))
            for j, s in enumerate(got[1:], 1):

                def near(w, selected=got[:j]):
                    return max(sim(w, b, (2048, False)) for b in selected)

                require(near(s) <= min(near(w) for w in got[j:]) + 1e-8)
    return f'After enumeration, deduplication and four filters, verified {len(expected)} structures and properties'


def fragments(s):
    m = molecule(s)
    for b in m.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        parts = Chem.GetMolFrags(Chem.FragmentOnBonds(m, [b.GetIdx()], dummyLabels=[(0, 0)]), asMols=True)
        if len(parts) != 2:
            continue
        for core, frag in [parts, parts[::-1]]:
            if core.GetNumHeavyAtoms() > frag.GetNumHeavyAtoms():
                yield Chem.MolToSmiles(core), Chem.MolToSmiles(frag)


def mmp(stage, a, v, src):
    lib, y = a
    cuts = [list(fragments(s)) for s in lib]
    valid = {
        (i, j, core, frag, other)
        for i, j in combinations(range(len(lib)), 2)
        for core, frag in cuts[i]
        for core2, other in cuts[j]
        if core == core2 and frag != other
    }
    top = max(abs(y[j] - y[i]) for i, j, *_ in valid)
    require(top == max(y) - min(y))
    d = fields(v)
    if type(d.get("besttransformation")) == dict:
        d = fields(d["besttransformation"])
    change = names(
        d,
        "activitychange deltaactivity activitydifference meanactivitychange meandelta meanactivitydelta impact",
    )
    frm = names(d, "fromfragment fragmentfrom fromsubstituent")
    to = names(d, "tofragment fragmentto tosubstituent")
    if not frm and isinstance(d.get("transformation"), dict):
        frm, to = d["transformation"]["from"], d["transformation"]["to"]

    def norm(x):
        m = Chem.MolFromSmiles(x)
        require(m)
        for atom in m.GetAtoms():
            if atom.GetAtomicNum() == 0:
                atom.SetIsotope(0)
                atom.SetAtomMapNum(0)
        return Chem.MolToSmiles(m)

    raw = norm(frm), norm(to)
    for i, j, core, aa, bb in valid:
        if abs(y[j] - y[i]) != top:
            continue
        if (bb, aa) == raw and stage != "P2":
            i, j, aa, bb = j, i, bb, aa
        if raw != (aa, bb):
            continue
        if not close(change, y[j] - y[i], 0.00001):
            continue
        if stage != "P0":
            require(norm(d["sharedcore"]) == core)
            for idx, key, key2 in [(i, "molecule1", "indexfrom"), (j, "molecule2", "indexto")]:
                require(d.get(key2, fields(d.get(key)).get("index")) == idx)
            require("crit" in str(d).lower() or "cut" in src.lower())
        return f'Independent non-ring single-bond cuts give a maximum activity gap of {top:g}. Verified direction {aa} → {bb}'
    raise ValueError()


def focus(stage, lib, v, src):
    d = fields(v)
    batch = items(v, "candidates generatedcandidates library")
    require(len(batch) >= 2 and stage == "P2")
    gen = list(map(smi, batch))
    require(len(gen) == len(set(gen)) and not set(gen).intersection(map(canonical, lib)))
    method = (2048, False)
    covered = set()
    for j, s in enumerate(gen):
        hits = [i for i, t in enumerate(lib) if sim(s, t, method) >= 0.6]
        if not hits:
            disprove(f'Maximum similarity of {s} to a known compound is {max((sim(s, t, method) for t in lib)):.4f}, below 0.6.')
        if "similarityscores" in d:
            observed = {canonical(t): x for t, x in d["similarityscores"][j].items()}
        else:
            observed = {
                canonical(item["active_smiles"]): item["tanimoto_similarity"]
                for item in batch[j]["relationships_to_known_actives"]
            }
        require(
            set(observed) == set(map(canonical, lib))
            and all(close(observed[canonical(t)], sim(s, t, method), 0.00055) for t in lib)
        )
        covered.update(hits)
    diversity = statistics.mean(1 - sim(x, y, method) for x, y in combinations(gen, 2))
    reported = d["diversity"]
    if isinstance(reported, dict):
        reported = names(fields(reported), "meanpairwisedistance value meandistance")
    require(close(reported, diversity, 0.00055) and close(d["coverage"], len(covered) / len(lib), 0.00055))
    return f'Verified matches for {len(gen)} new molecules, coverage {len(covered)}/{len(lib)} and diversity {diversity:.5f}'


def screening(q, stage, a, v, src, events):
    require(stage == "P0" and q in (59, 61))
    lib, query = a[:2] if q == 59 else (a[1], a[0])
    method = fp_params(src)
    require(method and isinstance(query, str))
    lib = list(map(canonical, lib))
    sims = {s: sim(query, s, method) for s in lib}
    fields(v)
    batch = items(
        v,
        "top10 top10report topmolecules report results top10molecules rankedhits"
        if q == 59
        else "selected selectedcompounds finalselection bestpercluster selectedpercluster representatives",
    )
    require(batch)
    chosen = list(map(smi, batch))
    require(len(set(chosen)) == len(chosen) and set(chosen) <= set(lib))
    seen = [val for e in events if e[0] == "sim" for val in (e[1] if isinstance(e[1], list) else [e[1]])]
    require(all(any(close(y, z, 1e-6) for z in seen) for y in sims.values()))
    for alternatives in (
        ("MolWt",),
        ("MolLogP",),
        ("NumHDonors", "CalcNumHBD"),
        ("NumHAcceptors", "CalcNumHBA"),
    ):
        require(set(chosen) <= {canonical(e[1]) for e in events if e[0] in alternatives})
    scores = []
    for j, (s, item) in enumerate(zip(chosen, batch), 1):
        r = fold(item)
        for k in ["mw", "logp", "tpsa", "qed", "hbd", "hba"]:
            check_prop(r, s, k)
        val = names(
            r,
            "similarity similarities similarityscore maxsimilarity tanimoto tanimotosimilarity maxsimilaritytoquery",
        )
        require(close(val, sims[s], 0.0051))
        if "rank" in r:
            require(r["rank"] == j)
        score = names(r, "score finalscore compositescore totalscore combinedscore")
        if score is not None:
            scores.append(score)
    if q == 59:
        require(
            len(chosen) <= 10
            and len(scores) == len(chosen)
            and all(x >= y - 0.0001 for x, y in pairwise(scores))
        )
        require(re.search("admet|lipinski|rule.?of.?five", src, re.IGNORECASE))
        require(
            re.search(
                r"(?:sim(?:ilarity)?|tanimoto)(?:_score)?[^\n]{0,45}(?:[<>]=?|threshold)", src, re.IGNORECASE
            )
        )
        require(
            re.search(
                r"(?:mw|mol_?wt|molweight|molecular_weight|logp|log_p|hbd|hba|tpsa)[^\n]{0,25}[<>]",
                src,
                re.IGNORECASE,
            )
        )
        require(all(prop(s, "lip") == 0 for s in chosen))
        # Strong witness: no higher-similarity record was discarded, and the
        # observable ranking equals the reported score order.
        require(min(sims[s] for s in chosen) >= max([x for s, x in sims.items() if s not in chosen] or [0]))
        return f'Verified query similarity, four descriptor calls, {len(chosen)} survivors and descending scores'
    # An all-singleton run proves little about ranking within clusters.
    raise ValueError()
