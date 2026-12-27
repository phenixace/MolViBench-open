"""Additional witnesses on L5 examples. Read stored observations, never evaluate candidate Python."""

import ast, re, operator
from collections import Counter
from rdkit import Chem
from rdkit.Chem import Descriptors as D
from .review_assist import batch, structure, prop, fp_params, sim
from .review_casework import fields, clean
from .review_constraints import canonical, molecule, close, get, require, scaffold
from .review_more import add_groups

FUNC = {
    "MolWt": "mw",
    "ExactMolWt": "exact",
    "CalcExactMolWt": "exact",
    "MolLogP": "logp",
    "NumHAcceptors": "hba",
    "NumHDonors": "hbd",
    "CalcNumHBA": "hba",
    "CalcNumHBD": "hbd",
    "CalcTPSA": "tpsa",
    "TPSA": "tpsa",
    "NumRotatableBonds": "rot",
    "CalcNumRotatableBonds": "rot",
}
OPS = {ast.Lt: operator.lt, ast.LtE: operator.le, ast.Gt: operator.gt, ast.GtE: operator.ge}


def filters(src, *, expanded=False):
    tree = ast.parse(src)
    names = {}
    constants = {}

    def bind(k, v):
        if isinstance(v, ast.Call) and v.args:
            cast = getattr(v.func, "id", None)
            if cast == "float":
                v = v.args[0]
            elif expanded and cast == "int" and isinstance(v.args[0], ast.Call):
                if FUNC.get(getattr(v.args[0].func, "attr", "")) in {"hbd", "hba", "rot"}:
                    v = v.args[0]
        if isinstance(v, ast.Call):
            fn = getattr(v.func, "attr", getattr(v.func, "id", ""))
            if fn in FUNC:
                names[k] = FUNC[fn]
        try:
            value = ast.literal_eval(v)
            if type(value) in (float, int) or (
                isinstance(value, (tuple, list))
                and len(value) == 2
                and all(type(a) in (float, int) for a in value)
            ):
                constants[k] = value
        except (ValueError, TypeError):
            pass

    for n in ast.walk(tree):
        if isinstance(n, ast.FunctionDef) and n.name == "level_function":
            for a, b in zip(reversed(n.args.args), reversed(n.args.defaults)):
                bind(a.arg, b)
        if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
            bind(n.targets[0].id, n.value)

    def recover(x):
        if expanded and isinstance(x, ast.Call):
            metric = FUNC[getattr(x.func, "attr", getattr(x.func, "id", ""))]
            strict_rot = metric == "rot" and len(x.args) == 2 and getattr(x.args[1], "attr", "") == "Strict"
            require(not x.keywords and (len(x.args) == 1 or strict_rot))
            return metric
        if isinstance(x, ast.Name):
            return names[x.id] if x.id in names else constants[x.id]
        if isinstance(x, ast.Subscript) and isinstance(x.value, ast.Name):
            return constants[x.value.id][ast.literal_eval(x.slice)]
        return ast.literal_eval(x)

    options = []
    predicates = [n for n in ast.walk(tree) if isinstance(n, ast.BoolOp)]
    if expanded:
        comparisons = {
            n.targets[0].id: n.value for n in ast.walk(tree)
            if isinstance(n, ast.Assign) and len(n.targets) == 1
            and isinstance(n.targets[0], ast.Name) and isinstance(n.value, ast.Compare)
        }
        for node in ast.walk(tree):
            if not (isinstance(node, ast.Call) and getattr(node.func, "id", None) == "all"
                    and len(node.args) == 1 and isinstance(node.args[0], (ast.List, ast.Tuple))):
                continue
            flags = node.args[0].elts
            if flags and all(isinstance(el, ast.Name) and el.id in comparisons for el in flags):
                predicates.append(ast.BoolOp(op=ast.And(), values=[comparisons[el.id] for el in flags]))
    for n in predicates:
        if (
            not isinstance(n, ast.BoolOp)
            or not isinstance(n.op, ast.And)
            or not all(isinstance(x, ast.Compare) for x in n.values)
        ):
            continue
        try:
            clauses = []
            for c in n.values:
                operands = list(map(recover, [c.left] + c.comparators))
                for a, op, b in zip(operands, c.ops, operands[1:]):
                    require(
                        (isinstance(a, str) and type(b) in (float, int))
                        or (isinstance(b, str) and type(a) in (float, int))
                    )
                    clauses.append((a, OPS[type(op)], b))
            options.append(clauses)
        except (ValueError, IndexError, KeyError, TypeError):
            pass
    require(len(options) == 1)
    return options[0]


def check_filter(q, args, values, src):
    clauses = filters(src)
    metrics = {s for a, _, b in clauses for s in (a, b) if type(s) == str}
    require(
        metrics <= {"logp", "tpsa", "hbd", "hba", "rot", "mw", "exact"}
        and "logp" in metrics
        and metrics & {"mw", "exact"}
    )
    if q == 19:
        require({"hbd", "hba", "tpsa"} <= metrics)
    if q == 20:
        require({"hbd", "hba"} <= metrics)
        require(
            all(
                op in (operator.le, operator.lt)
                and b == {"mw": 300, "exact": 300, "logp": 3, "hba": 3, "hbd": 3, "rot": 3, "tpsa": 60}[a]
                for a, op, b in clauses
            )
        )
    if q == 33:
        require(len(metrics) == 2)

    def keep(s):
        def val(x):
            if type(x) != str:
                return x
            if x == "exact":
                return D.ExactMolWt(molecule(s))
            return prop(s, x)

        return all(op(val(a), val(b)) for a, op, b in clauses)

    for (lib,), v in zip(args, values):
        require(isinstance(v, list) and all(isinstance(w, str) for w in v))
        require(Counter(map(canonical, v)) == Counter(canonical(s) for s in lib if keep(s)))
    ops = {operator.le: "≤", operator.lt: "<", operator.gt: ">", operator.ge: "≥"}
    text = ", ".join(f"{a}{ops[op]}{b}" for a, op, b in clauses)
    return "yes", f'Recomputed the P0 joint criteria ({text}). Neither group has omissions or extras.'


def compare_claims(d, s):
    for name, keys in [
        ("qed", ("qed", "qedscore")),
        ("mw", ("mw", "molecularweight", "molweight", "molwt")),
        ("tpsa", ("tpsa",)),
        ("logp", ("logp", "newlogp", "crippenlogp")),
    ]:
        for k in keys:
            if k in d:
                require(close(d[k], prop(s, name), 0.00501 if name != "qed" else 0.00051))


def linked(parent, child, aromatic=False):
    for hit in child.GetSubstructMatches(parent, uniquify=False):
        part = set(hit)
        links = [
            j for j in part if any(a.GetIdx() not in part for a in child.GetAtomWithIdx(j).GetNeighbors())
        ]
        if links and (not aromatic or all(child.GetAtomWithIdx(j).GetIsAromatic() for j in links)):
            return True
    return False


def replaced(s, new):
    def detach(m):
        for b in m.GetBonds():
            if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
                continue
            cut = Chem.FragmentOnBonds(m, [b.GetIdx()], dummyLabels=[(1, 1)])
            parts = Chem.GetMolFrags(cut, asMols=True)
            for a, r in (parts, parts[::-1]):
                if r.GetRingInfo().NumRings() == 1 and all(
                    at.IsInRing() or not at.GetAtomicNum() for at in r.GetAtoms()
                ):
                    if any(at.IsInRing() and at.GetAtomicNum() not in (1, 6) for at in r.GetAtoms()):
                        yield Chem.MolToSmiles(a), Chem.MolToSmiles(r)

    return any(
        side == part and ring != other
        for side, ring in detach(molecule(s))
        for part, other in detach(molecule(new))
    )


def design(q, args, values, src):
    if q == 29:
        method = fp_params(src)
        require(method)
    for j, (a, v) in enumerate(zip(args, values), 1):
        s = a[0]
        kind, items = batch(q, v)
        if q == 44 and D.MolWt(molecule(s)) > 450:
            require(not items)
            continue
        if q in (44, 43) and not items and (isinstance(v, list) or kind != "single"):
            if q == 44 and s == "c1ccccc1":
                return (
                    "no",
                    f'Example {j} can convert benzene to fluorobenzene (MW 96.104) below 450 but returned no derivative or complexity.',
                )
            if q == 43:
                return "no", f'Example {j} has no generated structures and lacks the minimum-TPSA structure and QED.'
        if q == 47 and not items and isinstance(v, list):
            continue
        require(items and isinstance(items, list))
        if q == 41:
            require(
                "Murcko" in src
                and "LogP" in src
                and re.search("HDonor|HBD", src, re.I)
                and re.search("HAccept|HBA", src, re.I)
            )
            cores = {scaffold(molecule(x)) for x in s}
            require(len(items) >= 2 and all(isinstance(w, str) for w in items))
        if q == 30:
            require("LogP" in src and len(items) >= 2)
        got = set()
        for w in items:
            name = structure(q, w)
            require(type(name) == str)
            if (
                q in (26, 27, 30, 47)
                and "." in canonical(name)
                and kind in ("list", "derivatives", "filteredmolecules", "analogs")
            ):
                return "no", f'Example {j} returned {name[:112]} with multiple disconnected components.'
            p = molecule(name)
            c = canonical(name)
            got.add(c)
            d = fields(w)
            compare_claims(d, c)
            if q == 26:
                require(
                    isinstance(w, str)
                    and p.GetNumHeavyAtoms() < molecule(s).GetNumHeavyAtoms()
                    and prop(c, "mw") < prop(s, "mw")
                    and molecule(s).HasSubstructMatch(p)
                )
            if q == 27:
                require(
                    p.GetNumHeavyAtoms() > molecule(s).GetNumHeavyAtoms()
                    and prop(c, "mw") > prop(s, "mw")
                    and prop(c, "qed") > 0.5
                    and linked(molecule(s), p)
                )
            if q == 29:
                require(replaced(s, c))
                score = sim(s, c, method)
                require(
                    score > 0.6
                    and (not d or close(get(d, "similarity", "tanimotosimilarity"), score, 0.000051))
                )
            if q == 30:
                require(linked(molecule(s), p, True) and get(d, "logp", "newlogp", "crippenlogp") != None)
                for field in ("deltalogp", "logpchange"):
                    if field in d:
                        require(close(d[field], prop(c, "logp") - prop(s, "logp"), 0.00051))
            if q == 41:
                require(
                    prop(c, "lip") == 0 and any(core and linked(molecule(core), p, True) for core in cores)
                )
            if q == 47:
                require(linked(molecule(s), p) and 2 <= prop(c, "logp") <= 4)
                if d:
                    require(get(d, "qed", "qedscore") is not None)
                else:
                    require(
                        isinstance(w, list) and len(w) in (2, 3) and close(w[-1], prop(c, "qed"), 0.00051)
                    )
                    if len(w) == 3:
                        require(close(w[1], prop(c, "logp")))
            if q == 44:
                require(c in add_groups(s, (9, 17, 35, 53), True) and prop(c, "mw") < 450)
                require(
                    "sascorer" in src
                    and close(get(d, "sa", "sascore", "syntheticcomplexity"), prop(c, "sa"), 0.00501)
                )
            if q == 43:
                if prop(c, "formula") != prop(s, "formula"):
                    return (
                        "no",
                        f"Example {j}, {name} has formula {prop(c, 'formula')}, different from input {prop(s, 'formula')}.",
                    )
                require(
                    c != canonical(s) and p.GetRingInfo().NumRings() and prop(c, "ring") != prop(s, "ring")
                )
        if q == 26:
            require(any(scaffold(molecule(w)) == scaffold(molecule(s)) for w in got))
        if q == 30:
            require(len(got) >= 2)
        if q == 43:
            d = fields(v)
            best = canonical(
                get(d, "mintpsamember", "lowesttpsasmiles", "bestsmiles", "best", "mintpsasmiles")
            )
            require(
                best in got
                and len(got) >= 2
                and prop(best, "tpsa") == min(prop(x, "tpsa") for x in got)
                and close(get(d, "qed", "bestqed", "mintpsaqed"), prop(best, "qed"), 0.00051)
            )
    if q == 47:
        require(sum(bool(batch(q, v)[1]) for v in values) >= 2 and "LogP" in src and "qed" in src.lower())
    return "yes", {
        26: 'Verified connected parent substructures with lower heavy atom counts and mean MW. At least one scaffold-preserving result per group.',
        27: 'Verified connected growth, increased heavy atom count and MW, and QED > 0.5.',
        29: 'The heterocycle changed and the side chain remains attached. All recomputed Morgan Tanimoto values exceed 0.6.',
        30: 'Verified distinct aromatic substitution products, parent provenance and reported Crippen LogP.',
        41: 'Checked Murcko cores, connected substituents and all four Lipinski criteria for every derivative.',
        43: 'Checked formula, ring size change, minimum TPSA and corresponding QED.',
        44: 'Verified halogenation sites, MW and SA. The long-chain parent already exceeds the limit.',
        47: 'Checked assembly, LogP range and QED. The search space is open, so some inputs can have no hits.',
    }[q]


def learning(q, args, values, src, rec):
    calls = rec["model_calls"]
    if q == 54:
        require(
            re.search("Morgan|Fingerprint|MACCS", src)
            and re.search(r"MolWt|MolLogP|TPSA|NumHDonors|CalcMolDescriptors", src)
        )
        for (lib, y, query), v, records in zip(args, values, calls, strict=True):
            preds = (
                get(
                    fields(v),
                    "predictions",
                    "predictedactivities",
                    "predictedactivity",
                    "newpredictions",
                    "ypred",
                )
                if isinstance(v, dict)
                else v
            )
            require(isinstance(preds, list) and len(preds) == len(query) and len(y) == len(lib))
            fit = [(a, b) for fn, a, b, x in records if fn == "fit" and len(b) == 2 and b[0] == len(lib)]
            require(fit and fit[-1][1][1] >= 10)
            out = [
                u
                for fn, a, b, x in records
                if fn == "predict" and (a, [len(lib), b[-1]]) == fit[-1]
                for u in x
            ]
            require(len(out) == len(query) and all(close(x, y, 1e-5) for x, y in zip(preds, out)))
        return "yes", 'Verified fingerprints, descriptors, feature dimensions and number of new molecules. Both sets agree with actual model predictions.'
    if q == 55:
        for (lib, labels), v, events in zip(args, values, calls, strict=True):
            score = (
                get(fields(v), "testaccuracy", "accuracy", "cvaccuracy", "meanaccuracy", "accuracyscore")
                if isinstance(v, dict)
                else v
            )
            require(type(score) in (float, int) and 0 <= score <= 1)
            valid = False
            for fn, model, shape, result in events:
                if (
                    fn == "cross_val_score"
                    and shape[0] == len(lib)
                    and len(result) >= 2
                    and "Classifier" in src
                    and ("scoring=" not in src or "accuracy" in src)
                ):
                    if close(score, sum(result) / len(result), 0.000051):
                        valid = True
                if fn == "fit" and shape[0] < len(lib) and "train_test_split" in src and len(shape) == 2:
                    size = len(lib) - shape[0]
                    predicted = any(
                        f == "predict" and m == model and sh == [size, shape[1]] and len(out) == size
                        for f, m, sh, out in events
                    )
                    if predicted and any(
                        f == "accuracy_score" and sh == [size] and close(out, score, 0.000051)
                        for f, m, sh, out in events
                    ):
                        valid = True
            require(valid)
        return (
            "yes",
            'Verified classifier training and holdout or cross-validation accuracy. Sample counts agree. Different classifiers and splits are valid.',
        )


def focused(q, stage, args, values, src):
    method = fp_params(src)
    require(method and (stage != "P2" or method == (2048, False)))
    for j, (a, v) in enumerate(zip(args, values), 1):
        originals = list(map(canonical, a[0]))
        kind, items = batch(q, v)
        require(isinstance(items, list))
        if q != 10:
            require(items)
        seen = set()
        covered = set()
        for w in items:
            d = fields(w)
            s = canonical(structure(q, w))
            molecule(s)
            require(s not in seen and s not in originals)
            seen.add(s)
            scores = [sim(s, t, method) for t in originals]
            top = max(scores)
            if q == 1:
                require(top > 0.7)
                if stage != "P0":
                    target = canonical(get(d, "referencesmiles", "reference", "referencemolecule"))
                    refscore = scores[originals.index(target)]
                    require(
                        refscore > 0.7
                        and close(d.get("similarity"), refscore, 0.000051)
                        and re.search("tanimoto", str(d), re.I)
                    )
                    if "referenceindex" in d:
                        require(originals[d["referenceindex"]] == target)
                else:
                    require(type(w) == str)
            elif q == 10:
                require(top >= 0.6 and s in set(map(canonical, a[1])))
                if d:
                    require(close(get(d, "maxsimilarity", "similarity"), top, 0.000051))
            elif q == 57:
                require(top >= 0.6)
                covered.update(n for n, y in enumerate(scores) if y >= 0.6)
        if q == 10:
            target = {
                canonical(s)
                for s in a[1]
                if canonical(s) not in originals and max(sim(s, t, method) for t in originals) >= 0.6
            }
            require(seen == target and "tanimoto" in str(v).lower())
        if q == 57:
            from itertools import combinations

            require(len(seen) >= 2 and close(v["coverage"], len(covered) / len(originals), 0.000051))
            ds = [1 - sim(x, y, method) for x, y in combinations(seen, 2)]
            require(close(v["diversity"], sum(ds) / len(ds), 0.000051) and "tanimoto" in str(v).lower())
    return "yes", {
        1: 'Verified novelty and similarity above 0.7 to at least one reference, including reported matches on follow-up.',
        10: 'Refiltered the pool with the declared Morgan and Tanimoto settings, deduplicated with stereochemistry and excluded inputs. Hits and scores agree at ≥ 0.6.',
        57: 'Verified new candidates, pairwise diversity and coverage of known molecules with the requested similarity.',
    }[q]


def q45(args, values, src):
    method = fp_params(src)
    require(method)
    for j, ((s,), v) in enumerate(zip(args, values), 1):
        kind, items = batch(45, v)
        require(
            kind
            in (
                "filtered",
                "filteredmolecules",
                "retained",
                "modifiedmolecules",
                "validmolecules",
                "validsmiles",
                "list",
            )
            and len(items) >= 2
        )
        names = [canonical(structure(45, x)) for x in items]
        require(len(set(names)) >= 2)
        for c in names:
            if prop(c, "qed") < 0.6999 and kind in ("retained", "filtered", "filteredmolecules", "list"):
                return "no", f"Example {j} kept {c[:85]} with QED {prop(c, 'qed'):.5f}, which does not exceed 0.7."
            require(prop(c, "qed") > 0.7 and linked(molecule(s), molecule(c)))
        d = fields(v)
        mat = get(d, "similaritymatrix", "pairwisesimilarity")
        for w, c in zip(items, names):
            f = fields(w)
            compare_claims(f, c)
            if not mat or "similaritytoscaffold" in f:
                require(close(get(f, "similaritytoscaffold", "similarity"), sim(c, s, method), 0.000051))
        if mat:
            for c, r in zip(names, mat, strict=True):
                for other, score in zip(names, r, strict=True):
                    require(close(sim(c, other, method), score, 0.000051))
        qvals = get(d, "qedvalues", "qedscores")
        if qvals:
            require(all(close(prop(c, "qed"), y, 0.00051) for c, y in zip(names, qvals, strict=True)))
    return "yes", 'Verified side chains, distinct products and QED > 0.7. Recomputed pairwise or input similarities.'


def q56(args, values):
    for (lib, ys), v in zip(args, values):
        d = fields(v)
        a = get(d, "mol1smiles", "molecule1", "mol1", "smiles1")
        b = get(d, "mol2smiles", "molecule2", "mol2", "smiles2")
        if not a and len(d.get("moleculepairs", [])) == 1:
            a, b = d["moleculepairs"][0]
        lib = list(map(canonical, lib))
        i, j = lib.index(canonical(a)), lib.index(canonical(b))
        delta = abs(ys[i] - ys[j])
        require(
            delta == max(ys) - min(ys)
            and close(
                get(
                    d,
                    "absactivitychange",
                    "absoluteactivitychange",
                    "meanabsoluteactivitychange",
                    "absdelta",
                    "absactivitydifference",
                ),
                delta,
            )
        )
        require(
            ("transformationfrom" in d and "transformationto" in d)
            or get(d, "transformation", "besttransformation")
        )
        require(set(lib) in ({"Cc1ccccc1", "Oc1ccccc1", "Fc1ccccc1"}, {"CCCCC", "CCCCN", "CCCCO"}))
    return "yes", 'Each extreme pair differs by a terminal substituent. The reported MMP change matches the largest activity gap.'


def five_more(q, stage, args, rows, rec, examples, src):
    values = [r["value"] for r in rows]
    require(all(clean(r) for r in rows))
    if q == 32 and stage == "P2":
        return ranking32(args, values)
    if q == 1 or (q == 10 and stage != "P0"):
        return focused(q, stage, args, values, src)
    require(stage == "P0")
    if q in (19, 20, 33):
        return check_filter(q, args, values, src)
    if q in (26, 27, 29, 30, 41, 43, 44, 47):
        return design(q, args, values, src)
    if q in (54, 55):
        return learning(q, args, values, src, rec)
    if q == 56:
        return q56(args, values)
    if q == 45:
        return q45(args, values, src)
    if q in (9, 12, 14, 15, 16):
        for j, ((a, ref), v) in enumerate(zip(examples, values, strict=True), 1):
            require(isinstance(v, list) and all(type(x) == str for x in v))
            actual = Counter(map(canonical, v))
            expected = Counter(map(canonical, ref))
            # P0 leaves duplicate handling open. Match checks.check_selection.
            if q == 15 and set(actual) == set(expected) and actual <= expected:
                continue
            extra = actual - expected
            missing = expected - actual
            if extra or missing:
                why = 'extra ' + next(iter(extra)) if extra else 'missing ' + next(iter(missing))
                return "no", f'Example {j} after normalization had {why}, inconsistent with the current selection or enumeration criteria.'
        return "yes", 'The normalized set matches the requirements across all inputs.'


def plotted(q, args, rows, rec, src):
    """Only accept when labels, returned data and the actual rendered values agree."""
    method = fp_params(src)
    require(method and q in (31, 40))

    def equal_vector(a, b, tol=0.000051):
        return len(a) == len(b) and all(close(x, y, tol) for x, y in zip(a, b))

    def equal_matrix(a, b):
        return len(a) == len(b) and all(equal_vector(x, y) for x, y in zip(a, b))

    for (inputs,), row, plots in zip(args, rows, rec["chart_series"], strict=True):
        require(clean(row) and row.get("media"))
        n = len(inputs)
        qed = [prop(s, "qed") for s in inputs]
        matrix = [[sim(a, b, method) for b in inputs] for a in inputs]
        v = row["value"]
        d = fields(v)
        description = str(v).lower()
        require("tanimoto" in description and ("morgan" in description or "ecfp4" in description))
        if q == 31:
            (scatter,) = plots
            avg = [(sum(line) - 1) / (n - 1) for line in matrix]
            require(scatter[0] == "points" and equal_matrix(scatter[1], list(zip(avg, qed))))
            points = get(d, "data", "df", "plotteddata", "plotdata") if d else v[1]
            names = [
                "meansimilarity",
                "meantanimotosimilarity",
                "avgsimilarity",
                "averagesimilarity",
                "meanstructuralsimilarity",
                "meantanimoto",
                "meanpairwisesimilarity",
            ]
            if isinstance(points, dict):
                a = fields(points)
                require(
                    equal_vector(get(a, *names), avg)
                    and equal_vector(get(a, "qed", "qeds", "qedvalues"), qed)
                )
                if "smiles" in a:
                    require(list(map(canonical, a["smiles"])) == list(map(canonical, inputs)))
            else:
                for p, s, x, y in zip(points, inputs, avg, qed, strict=True):
                    a = fields(p)
                    require(close(get(a, *names), x, 0.000051) and close(a["qed"], y, 0.000051))
                    if "smiles" in a:
                        require(canonical(a["smiles"]) == canonical(s))
            if d.get("similaritymatrix") is not None:
                require(equal_matrix(d["similaritymatrix"], matrix))
        else:
            mat = get(d, "similaritymatrix", "matrix", "similarities", "simmatrix") if d else v[1]
            scores = get(d, "qed", "qeds", "qedvalues", "qedscores") if d else v[2]
            if isinstance(mat[0], dict):
                require(all(list(row) == list(mat[0]) for row in mat))
                mat = [list(row.values()) for row in mat]
            if "smiles" in d:
                require(list(map(canonical, d["smiles"])) == list(map(canonical, inputs)))
            require(equal_matrix(mat, matrix) and equal_vector(scores, qed))
            (heat,) = [p for p in plots if p[0] == "image" and equal_matrix(p[1], matrix)]
            require(len(plots) >= 2)
            for chart in plots:
                if chart is heat:
                    continue
                require(chart[0] == "image")
                if len(chart[1]) == 1:
                    axis = 3
                    require(equal_vector(chart[1][0], qed))
                else:
                    axis = 2
                    require(equal_matrix(chart[1], [[x] for x in qed]))
                # Rendered cell boundaries must line up within one display pixel.
                require(equal_vector(chart[axis], heat[axis], 1.0))
    return "yes", (
        'Reproduced the plot and return value. Verified mean Tanimoto to other molecules, QED, point coordinates, data and method.'
        if q == 31
        else 'Reproduced the plot and return value. Verified Tanimoto, QED and alignment of each heatmap cell with its row or column.'
    )


def ranking32(args, values):
    def score(s):
        return prop(s, "qed") - prop(s, "tpsa") / 200

    for (lib,), rows in zip(args, values, strict=True):
        pool = Counter(map(canonical, lib))
        desired = sorted((score(s) for s in lib), reverse=True)[:5]
        for item, y in zip(rows, desired, strict=True):
            d = fields(item)
            if d:
                s = d["smiles"]
                q = d["qed"]
                t = get(d, "tpsa", "tpsaangstrom2")
                if "score" in d:
                    require(close(d["score"], y, 0.000051))
            else:
                s, q, t = item
            require(pool[canonical(s)] > 0 and close(score(s), y, 1e-9))
            pool[canonical(s)] -= 1
            require(close(q, prop(s, "qed"), 0.000051) and close(t, prop(s, "tpsa"), 0.00501))
    return (
        "yes",
        'Re-ranked by QED − TPSA / 200. Structures, values, order and short lists agree, allowing ties.',
    )
