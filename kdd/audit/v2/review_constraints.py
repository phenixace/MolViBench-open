"""Constraint checks of observed P0 results. Ambiguity, runtime errors and missing
evidence stay in review. Never import candidate code, consult a score or infer a label.
"""

import ast
from collections import defaultdict
from functools import lru_cache
import math
import re
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import Descriptors as D, rdMolDescriptors as RD, rdFingerprintGenerator as FG
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
from evaluate.v2 import conditional, final_tasks
from evaluate.v2.checks import judge
from .review_hydrogens import canonical

# These are sufficient witnesses, not restrictions on other acceptable answers.
FIVE = {1, 3, 6, 7, 21, 22, 23, 24, 26, 27, 28, 35, 36, 47, 51}
FOUR = {
    16,
    18,
    19,
    20,
    22,
    24,
    25,
    26,
    27,
    28,
    29,
    30,
    31,
    32,
    33,
    34,
    36,
    37,
    38,
    39,
    40,
    41,
    42,
    43,
    44,
    46,
    47,
    48,
    49,
    61,
}
TASKS = {f"L5Q{n}" for n in FIVE} | {f"L4Q{n}" for n in FOUR}


def require(condition):
    if not condition:
        raise ValueError("not established")


def close(v, target, tol=0.00501):
    return type(v) in (float, int) and math.isfinite(v) and abs(v - target) <= tol


@lru_cache(maxsize=12000)
def molecule(s):
    require(isinstance(s, str) and 0 < len(s) <= 1024 and not any(c in s for c in ".*>"))
    m = Chem.MolFromSmiles(canonical(s))
    require(
        m
        and all(
            a.GetAtomicNum() and not a.GetAtomMapNum() and not a.GetNumRadicalElectrons()
            for a in m.GetAtoms()
        )
    )
    return m


def get(d, *names):
    return next((d[k] for k in names if k in d), None)


def one(x):
    if isinstance(x, str):
        return x
    require(isinstance(x, dict))
    return get(
        x, "product", "smiles", "derivative_smiles", "modified_smiles", "product_smiles", "extended_smiles"
    )


def as_list(x):
    return x if isinstance(x, list) else [x]


def morgan_params(src):
    """Require a known radius, bit count and chirality option."""
    require("TanimotoSimilarity" in src)
    sizes = set()
    tree = ast.parse(src)
    defaults = {}
    for fn in ast.walk(tree):
        if isinstance(fn, ast.FunctionDef) and fn.name == "_fp":
            if all(
                len(c.args) == 1 and not c.keywords
                for c in ast.walk(tree)
                if isinstance(c, ast.Call) and getattr(c.func, "id", None) == fn.name
            ):
                defaults = {a.arg: v for a, v in zip(reversed(fn.args.args), reversed(fn.args.defaults))}
    for f in ast.walk(tree):
        if not isinstance(f, ast.Call):
            continue
        name = getattr(f.func, "attr", getattr(f.func, "id", ""))
        if name not in ("GetMorganFingerprintAsBitVect", "GetMorganGenerator"):
            continue
        old = name.endswith("BitVect")
        kw = {a.arg: a.value for a in f.keywords}

        def literal(k, n, default=None):
            a = kw.get(k, f.args[n] if n < len(f.args) else None)
            if isinstance(a, ast.Name) and a.id in defaults:
                a = defaults[a.id]
            return ast.literal_eval(a) if a is not None else default

        require(literal("radius", int(old)) == 2)
        require(len(f.args) <= (3 if old else 1))
        chirality = literal("useChirality" if old else "includeChirality", 4, False)
        require(type(chirality) is bool)
        require(not literal("useFeatures", 6, False) if old else "atomInvariantsGenerator" not in kw)
        sizes.add((literal("nBits" if old else "fpSize", 2, 2048), chirality))
    require(len(sizes) == 1 and all(size in {1024, 2048} for size, _ in sizes))
    return sizes.pop()


def focus(inputs, values, size, chirality):
    gen = FG.GetMorganGenerator(radius=2, fpSize=size, includeChirality=chirality)
    totals = []
    for (refs,), batch in zip(inputs, values, strict=True):
        require(isinstance(batch, list) and 0 < len(batch) <= 1000)
        orig = list(map(canonical, refs))
        fps = [gen.GetFingerprint(molecule(s)) for s in refs]
        seen = set()
        scores = []
        for r in batch:
            s = one(r)
            smi = canonical(s)
            require(smi not in orig and smi not in seen)
            seen.add(smi)
            sim = DataStructs.BulkTanimotoSimilarity(gen.GetFingerprint(molecule(s)), fps)
            best = max(sim)
            require(best > 0.7)
            if isinstance(r, dict):
                require(set(r) <= {"smiles", "product", "similarity", "max_similarity", "reference"})
                if "reference" in r:
                    origin = r["reference"]
                    idx = orig.index(canonical(origin)) if isinstance(origin, str) else origin
                    require(type(idx) is int and 0 <= idx < len(orig) and sim[idx] > 0.7)
                else:
                    idx = sim.index(best)
                if "similarity" in r:
                    require(close(r["similarity"], sim[idx], 0.000051))
                if "max_similarity" in r:
                    require(close(r["max_similarity"], best, 0.000051))
            scores.append(best)
        totals.append(f'{len(scores)} items, minimum {min(scores):.5f}')
    return (
        f'Candidates are valid, connected, unique and new. With radius 2 and {size} Morgan bits, maximum Tanimoto to an input exceeds 0.7 for each.'
        + "。".join(totals)
        + "。"
    )


def scaffold(m):
    return MurckoScaffoldSmiles(mol=m)


def metric_pair(q, parent, value):
    tag, fn = {
        21: ("tpsa", D.TPSA),
        22: ("logp", D.MolLogP),
        28: ("sa_score", lambda m: final_tasks.score_sa(Chem.MolToSmiles(m))),
    }[q]

    def keys(d):
        return {k.lower(): x for k, x in d.items()}

    head = keys(value) if isinstance(value, dict) else {}
    rows = as_list(get(head, "derivatives", "candidates", "results") or value)
    require(rows)
    for name in ("num_derivatives", "n_derivatives"):
        if name in head:
            require(head[name] == len(rows))
    base = fn(parent)
    for row in rows:
        require(isinstance(row, dict))
        r = keys(row)
        p = molecule(one(r))
        require(scaffold(parent) and scaffold(parent) == scaffold(p))
        y = fn(p)
        require(y < base if q == 28 else y > base)
        tags = [tag] if q != 28 else ["sa", "sa_score", "sascore"]
        before = [
            d[x]
            for d in (head, r)
            for t in tags
            for x in (f"original_{t}", f"parent_{t}", f"{t}_before", f"initial_{t}")
            if x in d
        ]
        after = [r[x] for t in tags for x in (f"new_{t}", f"derivative_{t}", f"{t}_after", t) if x in r]
        require(before and after and all(close(v, base) for v in before) and all(close(v, y) for v in after))
        for t in tags:
            for field in ("delta_" + t, t + "_increase", t + "_change"):
                if field in r:
                    require(close(r[field], y - base))
    return f'All products retain the Murcko core. Recomputed {tag.upper()}, its direction and both reported values.'


def five(q, args, v, ref):
    s = args[0]
    if q == 35:
        require(isinstance(v, list))
        pairs = []
        for x in v:
            if isinstance(x, dict):
                smi, sa = get(x, "smiles", "molecule"), get(x, "SA", "sa_score", "score")
            else:
                smi, sa = x
            pairs.append(dict(smiles=smi, SA=sa))
        require(judge("L5Q35", "P0", args, pairs, ref).state == "pass")
        return 'Recomputed RDKit Contrib SA. Verified sources, scores, ranks and top five with flexible tie order.'
    if q in (36, 51):
        count = 20 if q == 51 else 10
        require(isinstance(v, list) and len(v) == min(count, len(s)))
        if all(type(x) is int for x in v):
            indices = v
        else:
            lookup = defaultdict(list)
            for j, x in enumerate(s):
                lookup[canonical(x)].append(j)
            indices = [lookup[canonical(x)].pop() for x in v]
        require(all(0 <= j < len(s) for j in indices) and len(set(indices)) == len(indices))
        if len(s) > count:
            gen = FG.GetMorganGenerator(radius=2, fpSize=2048)
            fps = [gen.GetFingerprint(molecule(x)) for x in s]
            remaining = set(range(len(s)))
            nearest = [0.0] * len(s)
            for j in indices:
                require(nearest[j] <= min(nearest[x] for x in remaining) + 1e-10)
                remaining.remove(j)
                for m, a in enumerate(DataStructs.BulkTanimotoSimilarity(fps[j], fps)):
                    nearest[m] = max(nearest[m], a)
        return 'Checked MaxMin steps on Morgan bits allowing ties. Verified unique indices and all items when undersized.'
    if q == 6:
        if isinstance(v, dict):
            products = get(v, "extended_molecules", "extended_smiles", "products", "extensions")
            origins = get(v, "fragments_used", "used_fragments")
            require(isinstance(products, list) and isinstance(origins, list))
            for field in ("original_fragment", "base_fragment"):
                if field in v:
                    require(canonical(v[field]) == canonical(s))
            require(v.get("num_extensions", len(products)) == len(products))
            v = list(zip(products, origins, strict=True))
        elif isinstance(v, list) and len(v) == 2 and all(isinstance(r, list) for r in v):
            if v[0] and all(isinstance(a, str) and "*" not in a for a in v[0]):
                v = list(zip(*v, strict=True))
        require(isinstance(v, list) and v)
        expected = {canonical(f): canonical(final_tasks.attach(s, f)) for f in args[1]}
        seen = set()
        for row in v:
            if isinstance(row, dict):
                product = one(row)
                origin = get(
                    row,
                    "fragment_used",
                    "fragment_used_smiles",
                    "used_fragment",
                    "library_fragment",
                    "fragment",
                    "fragment_smiles",
                )
                if origin is None and "fragments_used" in row:
                    (origin,) = row["fragments_used"]
                for name in ("fragment_id", "fragment_used_id", "fragment_index", "library_index"):
                    if name in row:
                        idx = row[name]
                        require(
                            type(idx) is int
                            and 0 <= idx < len(args[1])
                            and canonical(args[1][idx]) == canonical(origin)
                        )
            else:
                product, origin = row
                if type(origin) is int:
                    require(0 <= origin < len(args[1]))
                    origin = args[1][origin]
            key = canonical(origin)
            require(key in expected and expected[key] == canonical(product) and key not in seen)
            seen.add(key)
        return 'Reassembled the declared fragments and checked each product and source against the input library.'
    parent = molecule(s)
    if q in (21, 22, 28):
        return metric_pair(q, parent, v)
    if q == 3:
        require(isinstance(v, list) and len(v) == 10 and all(isinstance(x, str) for x in v))
        require(len(set(map(canonical, v))) == 10)
        for x in v:
            m = molecule(x)
            require(
                m.GetNumHeavyAtoms() > parent.GetNumHeavyAtoms()
                and m.HasSubstructMatch(parent)
                and scaffold(m) == scaffold(parent)
            )
        return 'Each case has ten distinct valid molecules retaining the ring scaffold with added side chains.'
    if q == 7:
        require(as_list(v))
        for x in as_list(v):
            require(isinstance(x, str))
            m = molecule(x)
            require(
                RD.CalcMolFormula(m) == RD.CalcMolFormula(parent)
                and abs(D.RingCount(m) - D.RingCount(parent)) == 1
            )
        return 'Each product has unchanged formula, one component and a change of one ring.'
    if q in (23, 24):
        m = molecule(v)
        require(scaffold(m) == scaffold(parent) and scaffold(parent))
        if q == 23:
            require(2 <= D.MolLogP(m) <= 3 and (2 <= D.MolLogP(parent) <= 3 or canonical(s) != canonical(v)))
            return 'All retain the core with recomputed Crippen LogP in [2, 3].'
        require(D.TPSA(m) < 100 and D.TPSA(m) < D.TPSA(parent))
        return 'All retain the core and reduce TPSA below 100 Å².'
    if q in (26, 27):
        require(isinstance(v, list) and v)
        for x in v:
            require(isinstance(x, str))
            m = molecule(x)
            if q == 26:
                require(
                    m.GetNumHeavyAtoms() < parent.GetNumHeavyAtoms()
                    and D.MolWt(m) < D.MolWt(parent)
                    and parent.HasSubstructMatch(m)
                    and scaffold(m) == scaffold(parent)
                )
            else:
                require(
                    m.GetNumHeavyAtoms() > parent.GetNumHeavyAtoms()
                    and D.MolWt(m) > D.MolWt(parent)
                    and m.HasSubstructMatch(parent)
                    and D.qed(m) > 0.5
                )
        return (
            'Products are parent substructures retaining the ring core with fewer heavy atoms and lower MW.'
            if q == 26
            else 'All products contain the parent, increase heavy atoms and MW, and have QED > 0.5.'
        )
    if q == 47:
        require(isinstance(v, list) and v)
        for x in v:
            if isinstance(x, dict):
                d = {k.lower(): y for k, y in x.items()}
                p, logp, qed = d["smiles"], d["logp"], d["qed"]
            else:
                p, logp, qed = x
            m = molecule(p)
            require(
                m.HasSubstructMatch(parent)
                and m.GetNumHeavyAtoms() > parent.GetNumHeavyAtoms()
                and 2 <= D.MolLogP(m) <= 4
                and close(logp, D.MolLogP(m))
                and close(qed, D.qed(m))
            )
        return 'Verified connected fragment growth, LogP in [2, 4], and reported LogP and QED.'
    raise ValueError()


def side_chains(examples, values, src):
    size, chiral = morgan_params(src)
    gen = FG.GetMorganGenerator(radius=2, fpSize=size, includeChirality=chiral)

    def fp(s):
        return gen.GetFingerprint(molecule(s))

    for (args, ref), v in zip(examples, values, strict=True):
        if isinstance(v, dict):
            if "new_molecules" in v:
                pairs = list(zip(v["new_molecules"], v["similarities_to_scaffold_donors"], strict=True))
            else:
                pairs = [(v[f"new_molecule_{n}"], v[f"similarity_to_scaffold_donor_{n}"]) for n in (1, 2)]
        elif isinstance(v, list) and len(v) == 4:
            a, b, c, d = v
            pairs = [(a, c), (b, d)] if isinstance(b, str) else [(a, b), (c, d)]
        else:
            pairs = v
        for donor, row, (s, similarity) in zip(args, ref["rows"], pairs, strict=True):
            require(canonical(s) == canonical(row["product"]))
            require(close(similarity, DataStructs.TanimotoSimilarity(fp(s), fp(donor)), 0.000051))
    return 'Verified both side chains, orientation and scaffold source. Recomputed Tanimoto with the declared Morgan settings.'


def propose(k, stage, rec, card, src):
    """Return (choice, reason) or abstain. Only a verifiable branch violation fails."""
    if (
        k not in TASKS
        or stage != "P0"
        or rec.get("source") != stage
        or rec.get("unbound")
        or rec.get("reason")
    ):
        return
    if not rec.get("binding", {}).get("comparable", True) or any(
        (m or {}).get("unverified") for m in rec.get("return_meta", [])
    ):
        return
    if any(
        "value" not in row or "error" in row or (row.get("cause") or {}).get("error") for row in rec["rows"]
    ):
        return
    examples = card["examples"]
    inputs = rec.get("inputs", []) if card["pending"] else [a for a, _ in examples]
    values = [x.get("value") for x in rec["rows"]]
    if len(inputs) < 2 or len(values) != len(inputs):
        return
    q = int(k[3:])
    with rdBase.BlockLogs():
        try:
            if k.startswith("L4"):
                if q == 61:
                    require(not card["pending"])
                    return "yes", side_chains(examples, values, src)
                issue = bare_property(q, inputs, values, src, rec.get("snapshots"))
                if issue:
                    return "no", issue
                return "yes", four(q, inputs, rec, src)
            require((not card["pending"] or q == 36) and all(x is not None for x in values))
            if q == 1:
                return "yes", focus(inputs, values, *morgan_params(src))
            if q == 36:
                examples = [(a, None) for a in inputs]
            if q == 51:
                require("MaxMin" in src or "maxmin" in src.lower())
            notes = [five(q, a, v, r) for (a, r), v in zip(examples, values, strict=True)]
            require(len(set(notes)) == 1)
            return "yes", notes[0]
        except (
            KeyError,
            TypeError,
            IndexError,
            ValueError,
            ArithmeticError,
            RuntimeError,
            AttributeError,
            SyntaxError,
        ):
            return


@lru_cache(maxsize=512)
def properties_for(q, s):
    field = conditional.RULES[q][1] if q != 48 else "molecular_weight"
    products = conditional.allowed(q, s, "P0")
    if q in (20, 42, 46) and products:
        # Other single additions and substitutions with the same atom balance.
        original = "Cl" if q == 46 else "Br"
        products |= {x.replace(original, el) for el in ("F", "Cl", "Br", "I") for x in products}
    calc = conditional.COMPUTE[field]

    def targets(x):
        m = molecule(x)
        choices = {calc(m)}
        if field == "molecular_weight" and q != 16:
            choices.add(D.ExactMolWt(m))
        return choices

    return field, {canonical(p): targets(p) for p in products}, targets(s)


def descriptor_returns(src, field):
    """Trace every non-None return to descriptor calls. Abstain on a possible sentinel."""
    names = {
        "total_charge": {"GetFormalCharge"},
        "molecular_weight": {"MolWt", "ExactMolWt", "CalcExactMolWt"},
        "tpsa": {"TPSA", "CalcTPSA"},
        "qed": {"qed"},
    }[field]
    (fn,) = [
        n for n in ast.walk(ast.parse(src)) if isinstance(n, ast.FunctionDef) and n.name == "level_function"
    ]
    assignments = defaultdict(list)
    writes = defaultdict(int)
    outputs = []
    for node in ast.walk(fn):
        if node is not fn and isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            return set()
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
            writes[node.id] += 1
        if isinstance(node, ast.Assign):
            for a in node.targets:
                if isinstance(a, ast.Name):
                    assignments[a.id].append(node.value)
        if isinstance(node, ast.Return) and node.value is not None:
            if not (isinstance(node.value, ast.Constant) and node.value.value is None):
                outputs.append(node.value)

    def trace(expr, seen):
        if isinstance(expr, ast.Name):
            var = expr.id
            require(var not in seen and 0 < len(assignments[var]) == writes[var])
            return set.union(*(trace(y, seen | {var}) for y in assignments[var]))
        require(isinstance(expr, ast.Call) and expr.args)
        if isinstance(expr.func, ast.Name) and expr.func.id in {"round", "float", "int"}:
            return trace(expr.args[0], seen)
        require(isinstance(expr.func, ast.Attribute) and expr.func.attr in names)
        require(isinstance(expr.args[0], ast.Name))
        return {expr.args[0].id}

    return set().union(*(trace(o, set()) for o in outputs))


def bare_property(q, inputs, values, src="", snapshots=None):
    """A zero can be a sentinel. Require distinct values or direct source and runtime evidence."""
    examples = []
    positives = 0
    negative_rows = []
    for j, ((s,), v) in enumerate(zip(inputs, values, strict=True)):
        field, products, original = properties_for(q, s)
        if products:
            positives += 1
            continue
        if not any((v == x if isinstance(x, str) else close(v, x)) for x in original):
            return
        examples.append((s, v))
        negative_rows.append(j)
    if positives and examples:
        audit = ""
        if len({v for _, v in examples}) < 2:
            if not snapshots or not src:
                return
            variables = descriptor_returns(src, field)
            for j in negative_rows:
                s = inputs[j][0]
                require(
                    any(
                        name in variables
                        and re.fullmatch(r"Mol · \d+ atoms? · (.+)", text)
                        and canonical(text.split(" · ", 2)[-1]) == canonical(s)
                        for name, text in snapshots[j]
                    )
                )
            audit = 'Checked return statements and runtime molecules. No constant sentinel for a nonmatch was found.'
        demonstration = ", ".join(
            f"{s} → {v:.6g}" if isinstance(v, float) else f"{s} → {v}" for s, v in examples
        )
        return f'The condition failed but the input {field} was returned without a no-match signal. {audit}Independently recomputed {demonstration}.'


def four(q, inputs, rec, src):
    """Verify the conditional branch, a concrete product, and its requested property."""
    snaps = rec.get("snapshots") or [[] for _ in inputs]
    plus = minus = 0
    for (s,), row, snap in zip(inputs, rec["rows"], snaps, strict=True):
        field, products, original = properties_for(q, s)
        v = row.get("value")
        product = None
        flags = []
        if isinstance(v, dict):
            keys = {a.lower(): b for a, b in v.items()}
            flags = [b for a, b in keys.items() if a.startswith(("has_", "contains_")) or a == "matched"]
            v = get(
                keys,
                field,
                "mw" if field == "molecular_weight" else field,
                {
                    "molecular_formula": "formula",
                    "mol_mr": "molar_refractivity",
                    "total_charge": "charge",
                }.get(field, field),
            )
            ps = [
                b
                for a, b in keys.items()
                if (a.endswith("_smiles") and not a.startswith(("input_", "original_"))) or a == "product"
            ]
            require(len(ps) <= 1)
            product = ps[0] if ps else None
        elif isinstance(v, list) and len(v) == 2:
            product, v = v
        elif isinstance(v, list) and len(v) == 3:
            flag, product, v = v
            flags.append(flag)
        require(all(flag is bool(products) for flag in flags))

        def matches(options):
            return any((v == x if isinstance(x, str) else close(v, x)) for x in options)

        if not products:
            require(product is None and v is None)
            if not flags:
                require(row["value"] is None)
                require((row.get("cause") or {}).get("kind") in {"none", "bare"})
            minus += 1
            continue
        if product:
            require(canonical(product) in products and matches(products[canonical(product)]))
        else:
            require(q != 16)
            observed = set()
            for name, text in snap:
                if "pattern" in name.lower() or "smarts" in name.lower() or "query" in name.lower():
                    continue
                match = re.fullmatch(r"Mol · [0-9]+ atoms? · (.+)", text)
                if match:
                    try:
                        observed.add(canonical(match.group(1)))
                    except (ValueError, RuntimeError):
                        continue
            hits = observed & products.keys()
            if hits:
                require(any(matches(products[x]) for x in hits))
            else:
                # A scalar that could come from the unchanged input does not prove a reaction.
                require(not matches(original) and any(matches(x) for x in products.values()))
                require(
                    re.search(
                        r"\.(?:RunReactants|SetBondType|AddBond|RemoveBond|AddAtom|RemoveAtom|ReplaceAtom|SetFormalCharge|ReplaceSubstructs)\(",
                        src,
                    )
                )
                require(field in ("logp", "molecular_weight", "molecular_formula"))
                require(q not in {37, 44})
        plus += 1
    require(plus >= 1 and minus >= 1)
    return (
        f'{plus} positive cases agree with feasible product properties. {minus} negative cases return empty or explicitly report no match.'
    )
