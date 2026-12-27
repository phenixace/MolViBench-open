"""Additional observed-output rules. No changes to the reference release or user events."""

import ast, re
from collections import Counter
from functools import lru_cache
from itertools import combinations
from rdkit import Chem
from rdkit.Chem import Descriptors as D
from evaluate.v2.chemistry import apply_template
from .review_constraints import get, require, molecule, canonical, close
from .review_casework import fields, clean, lipinski


@lru_cache(maxsize=128)
def add_groups(s, elements, carbon_only=False, aromatic=False):
    m = molecule(s)
    result = set()
    for a in m.GetAtoms():
        if (
            a.GetTotalNumHs() == 0
            or (carbon_only and a.GetAtomicNum() != 6)
            or (aromatic and not a.GetIsAromatic())
        ):
            continue
        for e in elements:
            rw = Chem.RWMol(m)
            rw.AddBond(a.GetIdx(), rw.AddAtom(Chem.Atom(e)), Chem.BondType.SINGLE)
            Chem.SanitizeMol(rw)
            result.add(Chem.MolToSmiles(rw))
    return result


@lru_cache(maxsize=128)
def disub(s, element=35, cross=False):
    m = molecule(s)
    rings = m.GetSubstructMatches(Chem.MolFromSmarts("c1ccccc1"))
    products = set()
    for ring in [set().union(*rings)] if cross else rings:
        for pair in combinations([u for u in ring if m.GetAtomWithIdx(u).GetTotalNumHs()], 2):
            rw = Chem.RWMol(m)
            for idx in pair:
                if element:
                    rw.AddBond(idx, rw.AddAtom(Chem.Atom(element)), Chem.BondType.SINGLE)
                else:
                    rw.GetAtomWithIdx(idx).SetAtomMapNum(1)
            Chem.SanitizeMol(rw)
            products.add(Chem.MolToSmiles(rw))
    return products


def check23(args, rows, trace):
    cross = rows[-1]["value"] == 12
    choices = {0, 9, 17, 35, 53}
    for n, ((s,), row) in enumerate(zip(args, rows)):
        value = row["value"]
        if not disub(s):
            require(clean(row) and value in (None, False, 0))
            continue
        if value is None:
            why = row.get("cause") or {}
            if any(a.get("type") == "AtomValenceException" for a in why.get("earlier", [])):
                return "no", f'Example {n + 1} has a substitutable benzene ring. A valence error during construction prevented a count.'
            if why.get("kind") in ("none", "bare", "implicit") and not why.get("error"):
                return "no", f'Example {n + 1} has a substitutable benzene ring but no product count.'
        require(type(value) == int and value == len(disub(s, 35, cross)) and trace)
        measured = {canonical(e[1]) for e in trace[n] if e[0] == "MolToSmiles"}
        choices = {el for el in choices if measured == disub(s, el, cross)}
        require(choices)
    return "yes", 'Verified all unique site combinations. Zero or empty is valid without benzene.' + (
        'Biphenyl gives 12 products when both rings are allowed, six within one ring and six across rings. P0 permits both.'
        if cross
        else 'Same-ring disubstitution gives 3, 6 and 6 products for benzene, toluene and biphenyl.'
    )


def check52(args, values, trace):
    for (s,), v, events in zip(args, values, trace, strict=True):
        path = [(canonical(e[1]), e[2]) for e in events if e[0] == "MolLogP"]
        old = D.MolLogP(molecule(s))
        require(close(path[0][1], old, 1e-6) and path[0][0] == canonical(s))
        valid = add_groups(s, (8,)) if old > 3 else add_groups(s, (6,)) if old < 0 else {canonical(s)}
        p, y = path[-1]
        require(p in valid and close(y, D.MolLogP(molecule(p)), 1e-6))
        flag = v
        if isinstance(v, dict):
            d = fields(v)
            flag = get(d, "inrange", "withinrange", "intargetrange", "inrange1to3")
            require(canonical(get(d, "modifiedsmiles", "finalsmiles", "smiles")) == p)
            require(
                close(get(d, "originallogp", "initiallogp"), old)
                and close(get(d, "newlogp", "modifiedlogp", "finallogp"), y)
            )
        require(flag is (1 <= y <= 3))
    return (
        "yes",
        'Verified structures used for LogP. Added hydroxyl above 3, methyl below 0 and otherwise kept the input. Recomputed range decisions agree across valid sites.',
    )


def check59(args, rows, trace):
    for j, ((batch,), v, events) in enumerate(zip(args, rows, trace, strict=True), 1):
        d = fields(v)
        if d:
            failed = get(d, "failed", "failure", "failedcount", "failurecount", "invalidcount", "numfailed")
        else:
            _, failed = v
        require(type(failed) == int)
        parsed = [(e[1], e[2]) for e in events if e[0] == "parse"]
        if "C(C" in batch and failed >= 2 and not any(a == "C(C)" and b == "CC" for a, b in parsed):
            return (
                "no",
                f'In example {j} only C1CC is irreparable. Closing C(C gives C(C) and removing spaces in C C O gives CCO. Reported {failed} failures.',
            )
        if " " in batch and ("", "") in parsed and failed < 3:
            # A successful parse of zero atoms is not a repaired molecule.
            if not any(a in ("C", "CCC") and b for a, b in parsed) or failed <= 1:
                return "no", f'Example {j} counted an empty string after space removal as a success. RDKit returned a zero-atom object.'
        if "CC(C(C" in batch and failed >= 4 and not any(b == "CCCC" for _, b in parsed):
            return "no", f'In example {j}, closing CC(C(C gives CC(C(C)). Together with CCO, at least two inputs should succeed.'


def check60(args, values, trace):
    for j, ((s, templates), v, events) in enumerate(zip(args, values, trace, strict=True), 1):
        expected = []
        missed = []
        for rx in templates:
            prods = apply_template([s], rx)
            if not prods:
                missed.append(rx)
            expected.extend(canonical(p) for group in prods for p in group)
        if isinstance(v, dict):
            if "skipped" in v:
                require(all(sm in str(v["skipped"]) for sm in missed) and len(v["skipped"]) == len(missed))
            v = v["products"]
        require(isinstance(v, list))
        if not v and expected:
            return "no", f"In example {j} the supplied SMARTS yield {', '.join(expected)}. No products were returned."
        require(sorted(map(canonical, v)) == sorted(expected))
        require(
            len(missed) == 1
            and any(
                e[0] in ("info", "print", "_log", "warning", "append")
                and re.search(r"no (?:valid )?(?:reaction )?products?|skip|no match", e[1], re.I)
                for e in events
            )
        )
    return "yes", 'Verified products independently with the supplied templates. Unmatched templates were recorded by print, log or list.'


def check67(args, values):
    for (s,), v in zip(args, values):
        if type(v) == str and v.lower() in ("pass", "fail"):
            return "no", 'Example 1 reports only the overall decision. Four descriptor values and individual checks are missing.'
        d = fields(v)
        stats = fields(get(d, "descriptors", "properties") or v)
        flags = fields(get(d, "conditions", "rules") or v)
        formatted = {}
        for key, names, op, limit in [
            ("mw", ["mw", "molecularweight", "molecularweightmw"], "<", 500),
            ("logp", ["logp"], "<", 5),
            ("hbd", ["hbd", "hydrogenbonddonorshbd"], "<=", 5),
            ("hba", ["hba", "hydrogenbondacceptorshba"], "<=", 10),
        ]:
            a = get(flags, *names, key + str(limit), key + "pass")
            f = fields(a)
            value = f.get("value", get(stats, *names))
            flag = (
                get(f, "pass", "passes", "passed", "status", "result")
                if f
                else a
                if type(a) in (str, bool)
                else get(d, key + "pass")
            )
            if type(flag) == str:
                flag = {"pass": True, "fail": False, "passed": True, "failed": False}.get(flag.lower())
            if "threshold" in f:
                threshold = str(f["threshold"]).lower().replace(" ", "").replace("≤", "<=")
                require(threshold in {str(limit), op + str(limit), key + op + str(limit)})
            for name in names:
                if name in stats and type(stats[name]) in (int, float):
                    require(close(stats[name], value))
            formatted[key] = {"value": value, "pass": flag}
        lipinski(s, formatted)
        for key in ("overallpass", "overall", "lipinskipass"):
            if key in d:
                require(
                    d[key] is all(x["pass"] for x in formatted.values())
                    or str(d[key]).lower()
                    == ("pass" if all(x["pass"] for x in formatted.values()) else "fail")
                )
    return "yes", 'Recomputed MW, LogP, HBD and HBA for five sets. Checked all four inequalities and Boolean or textual decisions.'


def check74(examples, values, src):
    require(
        all(a in src for a in ("BRENK", "PAINS", "LogP", "TPSA", "Rotatable", "FilterCatalog"))
        and re.search("HDonor|HBD", src, re.I)
        and re.search("HAccept|HBA", src, re.I)
    )
    for (_, ref), v in zip(examples, values, strict=True):
        expected = [r["count"] for r in ref["stages"]]
        d = fields(v)
        counts = [get(d, t, "after" + t) for t in ("lipinski", "veber", "pains", "brenk")] if d else v
        require(all(type(n) == int for n in counts) and counts == expected)
    return (
        "yes",
        'Verified the survivor counts in both sets through Lipinski, Veber, PAINS and Brenk in order, requiring all four.',
    )


def check65(args, values, trace):
    modes = {(carbon, els) for carbon in (True, False) for els in ((9, 17, 35), (9, 17, 35, 53))}
    for (s,), v, events in zip(args, values, trace, strict=True):
        scored = {
            canonical(e[1]) for e in events if e[0] == "qed" and close(e[2], D.qed(molecule(e[1])), 1e-7)
        }

        def ok(carbon, els):
            paths = [(canonical(s), set())]
            for elements in ((6,), (8,), els):
                next_paths = []
                for parent, history in paths:
                    generation = add_groups(parent, elements, carbon)
                    if not generation <= scored:
                        continue
                    scores = {p: D.qed(molecule(p)) for p in generation}
                    best = max(scores.values())
                    next_paths.extend(
                        (p, history | generation) for p in generation if abs(scores[p] - best) < 1e-10
                    )
                paths = next_paths
            return any(canonical(v) == p and scored <= history | {canonical(s)} for p, history in paths)

        modes = {m for m in modes if ok(*m)}
        require(modes)
    return (
        "yes",
        'Enumerated methyl, hydroxyl and halogen substitutions using consistent sites and halogens. Verified QED inputs and winners by round.',
    )


def check66(args, values, trace):
    for j, ((lib,), v, events) in enumerate(zip(args, values, trace, strict=True), 1):
        weight = [e for e in events if e[0] in ("MolWt", "ExactMolWt", "CalcExactMolWt")]
        d = fields(v)
        curve = get(d, "mwcurve", "mwgrowthcurve", "mwhistory", "molecularweights") if d else v
        if isinstance(curve, list) and curve and all(isinstance(a, dict) for a in curve):
            curve = [get(a, "mw", "MW") for a in curve]
        require(isinstance(curve, list) and len(curve) in (3, 4))
        if len(curve) == 4 and all(any("." in s and close(x, y) for _, s, x in weight) for y in curve[1:]):
            return "no", f'Example {j} used dot-separated fragments in all three MW calculations without joining them.'
        require(
            len(curve) == 4 and len(weight) == 4 and all(close(y, x) for y, (_, p, x) in zip(curve, weight))
        )
        seq = [canonical(p) for _, p, _ in weight]
        require(seq[0] in set(map(canonical, lib)))
        for name in ("smileshistory", "smilescurve", "productsmiles", "smiles", "molecules"):
            if name in d and isinstance(d[name], list):
                require(list(map(canonical, d[name])) == seq)
        if "finalsmiles" in d:
            require(canonical(d["finalsmiles"]) == seq[-1])
        for a, b in zip(seq, seq[1:]):
            m = molecule(b)
            require(
                any(
                    sorted([a, canonical(f)])
                    == sorted(
                        Chem.MolToSmiles(Chem.FragmentOnBonds(m, [bond.GetIdx()], addDummies=False)).split(
                            "."
                        )
                    )
                    for bond in m.GetBonds()
                    for f in lib
                )
            )
        if "mwchanges" in d:
            require(
                len(d["mwchanges"]) == 3
                and all(close(delta, y - x, 0.011) for delta, x, y in zip(d["mwchanges"], curve, curve[1:]))
            )
    return (
        "yes",
        'Verified starting MW and three growth steps. Cutting each new bond restores the previous molecule and a library fragment. The curve matches actual MW.',
    )


def four(q, stage, args, rows, rec, examples, src):
    require(stage == "P0")
    trace = rec.get("observations")
    values = [r["value"] for r in rows]
    if q == 23:
        return check23(args, rows, trace)
    if q == 50:
        return pairs50(examples, rows, src)
    if q in (38, 45):
        return review_amine_ester(q, args, rows, rec)
    if q == 36 and type(values[1]) == int and values[1] == 0 and "GetFormalCharge" in src:
        # A direct return 0 may intentionally mean no site. Do not reject such sentinels.
        tree = ast.parse(src)
        if (
            not any(
                isinstance(x, ast.Return) and isinstance(x.value, ast.Constant) and x.value.value == 0
                for x in ast.walk(tree)
            )
            and "GetAtoms" in src
        ):
            return "no", 'Propane in example 2 has no aromatic nitrogen. The program returned only charge 0 without a no-match signal.'
    require(all(clean(r) for r in rows))
    if q == 52:
        return check52(args, values, trace)
    if q == 59:
        return check59(args, values, trace)
    if q == 60:
        return check60(args, values, trace)
    if q == 65:
        return check65(args, values, trace)
    if q == 66:
        return check66(args, values, trace)
    if q == 67:
        return check67(args, values)
    if q == 74:
        return check74(examples, values, src)


def review_amine_ester(q, args, rows, rec):
    if q == 38:
        for n, ((s,), r, obs) in enumerate(zip(args, rows, rec.get("descriptor_trace", [])), 1):
            events = [(canonical(e[1]), e[2]) for e in obs if e[0] in ("TPSA", "CalcTPSA")]
            if not events or not close(events[-1][1], r["value"]):
                continue
            p = events[-1][0]
            if s == "CCN" and p == s:
                return "no", f'Example {n} computed TPSA on CCN rather than the sulfonylated product.'
            if s == "CC(=O)Nc1ccccc1" and p != canonical(s) and "S" in p:
                return "no", f'Example {n} added a sulfur group to an amide nitrogen before computing TPSA.'
        return
    require(q == 45)
    modes = {'Hydrolysis', 'hydrogen capping', 'cut sites'}
    methods = set()
    n = 0

    def numbers(x):
        if type(x) in (float, int):
            yield x
        elif isinstance(x, (list, dict)):
            for v in x.values() if isinstance(x, dict) else x:
                yield from numbers(v)

    for j, ((s,), r, events) in enumerate(zip(args, rows, rec["descriptor_trace"], strict=True), 1):
        v = r["value"]
        require(clean(r))
        if s not in ("CC(=O)OCC", "CC(=O)OC"):
            require(
                v is None
                or v == []
                or v == [False, []]
                or get(fields(v), "hasester", "containsester") is False
            )
            continue
        n += 1
        if s == "CC(=O)OCC" and fields(v).get("fragments", []) in (["CC=O", "CCOO"], ["CCOO", "CC=O"]):
            return "no", f'Example {j} reversed the caps. Ethyl acetate gave acetaldehyde and ethyl hydroperoxide instead of acid and alcohol.'
        fragments = [
            (name, canonical(t), x)
            for name, t, x in events
            if name in ("MolWt", "ExactMolWt", "CalcExactMolWt") and canonical(t) != canonical(s)
        ]
        require(len(fragments) == 2)
        structures = {re.sub(r"\[\d+\*\]", "*", t) for name, t, x in fragments}
        alcohol = "CCO" if s.endswith("OCC") else "CO"
        if structures in (
            {"O", "CCOCC" if s.endswith("OCC") else "CCOC"},
            {"*=O", "*=C(C)OCC" if s.endswith("OCC") else "*=C(C)OC"},
        ):
            return "no", f'Example {j} removed the carbonyl oxygen, leaving the ester sides joined by C–O–C.'
        pairs = {
            'Hydrolysis': {"CC(=O)O", alcohol},
            'hydrogen capping': {"CC=O", alcohol},
            'cut sites': {"*C(C)=O", "*OCC" if alcohol == "CCO" else "*OC"},
        }
        modes = {mode for mode in modes if pairs[mode] == structures}
        for name, t, x in fragments:
            metric = D.MolWt if name == "MolWt" else D.ExactMolWt
            require(close(metric(Chem.MolFromSmiles(t)), x, 0.00001) and any(close(y, x) for y in numbers(v)))
            methods.add('Mean molecular weight' if name == "MolWt" else 'Exact mass')
    require(len(modes) == len(methods) == 1 and n >= 2)
    return (
        "yes",
        f'P0 allows alternative cleavage conventions. Verified both esters using {next(iter(modes))} and checked {next(iter(methods))}. Nonmatches gave no fragments or an explicit signal.',
    )


def pairs50(examples, rows, src):
    """The matrix indexes the paired structures, not the pairs or all stereoisomers."""
    from .review_assist import fp_params, sim

    require(all(clean(r) for r in rows))
    method = fp_params(src)
    dual = "similarity_matrix_with_chirality" in src and "include_chirality=False" in src
    if dual:
        method = (2048, False)
    if (
        method is None
        and "GetMorganFingerprintAsBitVect" in src
        and "useChirality=True" in src
        and "2048" in src
    ):
        method = (2048, True)
    rdk = "RDKFingerprint(" in src and "TanimotoSimilarity" in src

    def matrix(v):
        if isinstance(v, dict):
            return v.get("similarity_matrix")
        if isinstance(v, list) and v:
            if isinstance(v[0], dict):
                return v
            if isinstance(v[0], list) and v[0] and isinstance(v[0][0], list):
                return v[0]

    for j in reversed(range(len(rows))):
        _, ref = examples[j]
        mat = matrix(rows[j]["value"])
        if mat and mat != [[]] and not ref["pairs"] and isinstance(mat, list) and len(mat[0]) > 0:
            why = (
                'preserve the assigned center. Inverting only the other one gives a diastereomer'
                if len(ref["isomers"]) == 2
                else 'no enantiomer pairs exist'
            )
            return "no", f'Example {j + 1}, {why}. No paired structures exist, but an {len(mat)}×{len(mat[0])} matrix was returned.'
    require(method or rdk)
    for (_, ref), row in zip(examples, rows, strict=True):
        v = row["value"]
        mat = matrix(v)
        if not ref["pairs"]:
            require(
                v is None
                or (
                    mat in ([], [[]])
                    and get(fields(v), "enantiomericpairs", "enantiomerpairs", "pairs") == []
                    and not get(fields(v), "order", "roworder", "pairedsmiles")
                )
            )
            continue
        d = fields(v)
        data_frame = bool(mat and isinstance(mat[0], dict))
        order = get(
            d,
            "rowsmilesorder",
            "roworder",
            "order",
            "pairedstructureorder",
            "pairedsmiles",
            "pairedstructures",
        )
        if data_frame and not order:
            order = list(mat[0])
        expected = Counter(map(canonical, ref["order"]))
        require(Counter(map(canonical, order)) == expected)
        col = get(d, "columnsmilesorder", "columnorder") or order
        require(Counter(map(canonical, col)) == expected)
        pairs = get(d, "enantiomericpairs", "enantiomerpairs", "pairs")
        index = get(d, "stereoisomers", "enumeratedisomersorder", "configurations", "isomersmiles")
        if pairs is None and data_frame and isinstance(v, list):
            require(
                (
                    "paired_indices.append(i)" in src
                    and "paired_indices.append(j)" in src
                    or "paired_smiles.append(s1)" in src
                    and "paired_smiles.append(s2)" in src
                )
                and "DataFrame(" in src
            )
            pairs = list(zip(order[::2], order[1::2]))

        def canonical_pair(p):
            if isinstance(p, dict):
                p = get(p, "smiles_pair", "smiles") or [p["smiles_1"], p["smiles_2"]]
            require(len(p) == 2)
            return tuple(sorted(canonical(index[a] if isinstance(a, int) else a) for a in p))

        require(Counter(map(canonical_pair, pairs)) == Counter(map(canonical_pair, ref["pairs"])))
        if index and all(type(a) == str for a in index):
            require(Counter(map(canonical, index)) == Counter(map(canonical, ref["isomers"])))
        if data_frame:
            require(all(list(r) == col for r in mat))
            mat = [list(r.values()) for r in mat]
        for a, values in zip(order, mat, strict=True):
            for b, x in zip(col, values, strict=True):
                # RDKFingerprint on these stereoisomers is independent of tetrahedral labels.
                require(close(x, 1.0 if rdk else sim(a, b, method), 0.000051))
        if dual:
            for a, values in zip(order, v["similarity_matrix_with_chirality"], strict=True):
                for b, x in zip(col, values, strict=True):
                    require(close(x, sim(a, b, (2048, True)), 0.000051))
    note = (
        'Checked matrices with and without chirality separately.'
        if dual
        else 'An all-ones matrix is valid when chirality is ignored.'
        if rdk or not method[1]
        else 'Recomputed chiral Morgan similarities in the reported order.'
    )
    if any(matrix(row["value"]) == [[]] for row in rows):
        note += 'Accepted [[]] as empty when no pairs exist.'
    return (
        "yes",
        'Verified pairs, labels, row and column order and matrix in four examples. Adjacent labeled pairs and empty results for no pairs are valid.' + note,
    )


def csv63(examples, rows, stage):
    """Distinguish an actual empty file from a failed attempt to read a missing artifact."""
    require(len(examples) == len(rows) >= 2)
    for j, (((lib,), ref), row) in enumerate(zip(examples, rows, strict=True), 1):
        status = row.get("artifact_status", {})
        if (
            status.get("csv_written") is False
            and f"result{j - 1}.csv" in row.get("error", "")
            and row["error"].startswith("FileNotFoundError")
        ):
            # Prior to P2 the exact empty header schema was unspecified.
            if lib or stage == "P2":
                why = 'input records exist but no valid structures survive' if lib and not ref["rows"] else 'an output path was supplied'
                return (
                    "no",
                    f'Example {j}, {why}. The function returned without writing a CSV. An empty table would still require a file.',
                )
            return
        v = row.get("value")
        if v and v.get("rows"):
            strings = [canonical(r["SMILES"]) for r in v["rows"]]
            if len(strings) != len(set(strings)):
                return "no", f'Example {j} repeats a structure in the output CSV. Deduplication failed.'
