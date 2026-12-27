"""Compare recorded outputs while preserving chemical equivalence."""

from collections import Counter
import json, re
from rdkit import Chem
from evaluate.v2.catalog import cases
from evaluate.v2.checks import equal, check_template
from evaluate.v2.runner import assess
from audit.v2.review_hydrogens import canonical

PRODUCTS = {f"L3Q{n}" for n in (7, 8, 9, 10, 11, 12, 14, 15, 16, 17, 18, 19, 20, 21, 33, 60, 61, 62)}
LISTS = {"L2Q65", "L5Q11", "L5Q12", "L5Q14", "L5Q15", "L5Q17", "L5Q18", "L5Q20"}
TEMPLATES = {"L3Q1", "L3Q2", "L3Q3"}


def structures(x):
    if isinstance(x, str):
        x = [x]
    if not isinstance(x, list):
        raise ValueError()
    return Counter(canonical(s) for s in x)


def paired(k, a, p, r):
    if k in ("L3Q54", "L3Q56", "L3Q64"):
        return structures(p) == structures(r["product"])
    if k == "L4Q71":
        return isinstance(p, list) and [canonical(s) for s in p] == [canonical(s) for s in r["hits"]]
    if k in PRODUCTS | LISTS:
        if k in LISTS and not isinstance(p, list):
            return False
        return structures(p) == structures(r)
    if k in TEMPLATES:
        if isinstance(p, list) and len(p) == 2:
            rule, products = p
        elif isinstance(p, dict):
            rule = p.get("template", p.get("reaction_smarts", p.get("smarts")))
            products = p.get("products", p.get("product", p.get("product_smiles")))
        else:
            return False
        if isinstance(products, str):
            products = [products]
        return check_template(k, a, dict(template=rule, products=products), r).state == "pass"
    if k in ("L3Q22", "L3Q44"):

        def sets(x):
            if not isinstance(x, list):
                raise ValueError()
            return Counter(tuple(sorted(structures(v).items())) for v in x)

        if k == "L3Q22":
            return sets(p) == sets(r)
        return isinstance(p, dict) and p.keys() == r.keys() and all(sets(p[t]) == sets(r[t]) for t in r)
    if k == "L2Q50":
        return isinstance(p, list) and equal(p, r["similarity_matrix"])
    if k in ("L2Q55", "L5Q5"):
        if not isinstance(p, str):
            return False
        if p == r["smarts"]:
            return True
        # A concrete scaffold must cover the reference atom and bond counts
        # and occur intact in EVERY molecule. Disconnected fragments don't qualify.
        query = Chem.MolFromSmiles(canonical(p))
        if (
            len(Chem.GetMolFrags(query)) != 1
            or query.GetNumAtoms() != len(r["matches"][0])
            or query.GetNumBonds() != r["bonds"]
        ):
            return False
        return all(
            Chem.MolFromSmiles(s).HasSubstructMatch(query, useChirality=True)
            for s in (a[0] if k == "L5Q5" else a)
        )
    if k == "L2Q66":
        if not isinstance(p, list) or len(p) != len(r):
            return False
        for x, y in zip(p, r):
            if isinstance(x, list) and len(x) == 2:
                smiles, score = x
            elif isinstance(x, dict) and len(x) == 2:
                smiles = x.get("smiles", x.get("molecule"))
                score = x.get("score", x.get("similarity"))
            else:
                return False
            if canonical(smiles) != canonical(y["smiles"]) or not equal(score, y["similarity"]):
                return False
        return True
    if k == "L2Q67":
        if not isinstance(p, list) or len(p) != len(r):
            return False
        for x, y in zip(p, r):
            if isinstance(x, list) and len(x) == 2:
                s, indices = x
            elif isinstance(x, dict) and len(x) == 2:
                s = x.get("smiles", x.get("molecule"))
                indices = x.get("matches", x.get("matched_atom_indices", x.get("match_indices")))
            else:
                return False
            # Indices depend on atom order. Canonical SMILES alone are insufficient.
            if s != y["smiles"] or not equal(indices, y["matches"]):
                return False
        return True
    if k == "L3Q72" and isinstance(p, dict):
        labels = {"validity", "uniqueness", "novelty"}
        return labels <= p.keys() <= r.keys() and all(equal(x, r[name]) for name, x in p.items())
    if k == "L3Q70" and type(p) in (float, int):
        return {name for name in ("tanimoto", "dice") if equal(p, r.get(name))}
    return False


def answer(k, raw, r):
    # Direct chemistry responses have one predefined input. Only an entire,
    # standalone value is eligible, never a substring in a rationale.
    if not isinstance(raw, str) or len(raw) > 512:
        return ""
    t = raw.strip()
    if not t:
        return ""
    if type(r) is bool and t.lower() in ("yes", "no", "true", "false"):
        return "yes" if (t.lower() in ("true", "yes")) == r else "no"
    if type(r) is int and re.fullmatch(r"[-+]?\d+(?:\.0+)?", t):
        return "yes" if float(t) == r else "no"
    if isinstance(r, str) and t == r:
        return "yes"
    if k.split("-")[0] in {"L2Q9", "L2Q10", "L2Q11", "L2Q14", "L3Q7", "L3Q10", "L5Q14", "L5Q18"}:
        try:
            x = json.loads(t) if t.startswith(("[", '"')) else t
            if structures(x) == structures(r):
                return "yes"
        except (TypeError, ValueError, RuntimeError):
            pass
    return ""


def equivalent(k, stage, rec, card):
    """Require a complete, nonempty run including all mismatching examples."""
    if rec["source"] != stage or card["pending"] or not rec.get("binding", {}).get("comparable", True):
        return ""
    pred = [row.get("value") for row in rec["rows"]]
    refs = [x[1] for x in card["examples"]]
    if len(pred) < 2 or len(pred) != len(refs) or any(x is None for x in pred + refs):
        return ""
    if any("error" in row for row in rec["rows"]):
        return ""
    if all(equal(p, pred[0]) for p in pred[1:]):
        return ""
    if any(m and m.get("unverified") for m in rec.get("return_meta", [])):
        return ""
    # Do not infer three-dimensional geometry from a SMILES string.
    if k in {f"L2Q{n}" for n in range(19, 28)}:
        return ""
    args = cases(k, 42, stage)
    if len(args) != len(pred):
        return ""
    try:
        checked = assess(k, stage, args, refs, pred)
        if checked["state"] == "pass":
            return "validator"
        if stage != "P0":
            return ""
        comparisons = [paired(k, a, p, r) for a, p, r in zip(args, pred, refs)]
        if k == "L3Q70":
            return "fields" if set.intersection(*comparisons) else ""
        if all(comparisons):
            if k in PRODUCTS | LISTS or k in ("L3Q22", "L3Q44", "L3Q54", "L3Q56", "L3Q64", "L4Q71"):
                return "molecules"
            if k in ("L2Q55", "L5Q5"):
                return "scaffold"
            return "templates" if k in TEMPLATES else "fields"
    except (KeyError, TypeError, ValueError, IndexError, AttributeError, ArithmeticError, RuntimeError):
        return ""
    return ""
