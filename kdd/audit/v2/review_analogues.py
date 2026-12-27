"""Independent checks on returned structures. Never execute submitted source here."""

import ast
from collections import Counter

from rdkit import Chem

from audit.v2.review_assist import ERRORS, prop
from audit.v2.review_casework import clean, fields
from audit.v2.review_constraints import canonical, close, molecule, require, scaffold
from audit.v2.review_l5 import check_prop, fold, names, paired, read, smi


def reported_sa(inputs, rows):
    """Explicitly reported Contrib scores are binding even when no replay is available."""
    bad_parents = []
    bad_products = []
    for j, ((parent,), row) in enumerate(zip(inputs, rows, strict=True), 1):
        try:
            require(not row.get("error") and not row.get("preview") and clean(row))
            head = fields(row["value"])
            source = names(head, "parentsmiles originalsmiles inputsmiles")
            require(source and canonical(source) == canonical(parent))
            original = read(head, "sa", True)
            target = prop(parent, "sa")
            if type(original) is float and not close(original, target, 0.0501):
                bad_parents.append((j, parent, original, target))
            # Restrict this check to declared results, never a log of rejected trials.
            products = [head] if "derivativesmiles" in head else head.get("derivatives", [])
            for entry in products:
                d = fields(entry)
                reported = read(d, "sa")
                if type(reported) is not float:
                    continue
                s = smi(d)
                actual = prop(s, "sa")
                if not close(reported, actual, 0.0501):
                    bad_products.append((j, s, reported, actual))
        except ERRORS:
            continue
    for kind, errors in (('parent', bad_parents), ('derivative', bad_products)):
        if len({e[0] for e in errors}) >= 2:
            j, s, reported, actual = errors[0]
            return "no", (
                f'RDKit Contrib SA recomputation found incorrect scores in {len({e[0] for e in errors})} sets for the {kind}. Set {j}, {s} reported {reported:.4f}, recomputed {actual:.4f}.'
            )


def substituents(source):
    assignments = [
        n.value
        for n in ast.walk(ast.parse(source))
        if isinstance(n, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id.strip("_").lower() == "substituents" for t in n.targets)
    ]
    if len(assignments) != 1:
        return {}
    table = ast.literal_eval(assignments[0])
    require(isinstance(table, (dict, list, tuple)))
    return dict(table)


def attach(base, idx, fragment):
    # Preserve the original atom order in both SMILES strings, in particular atom zero.
    molecule(fragment)
    require(type(idx) is int and 0 <= idx < base.GetNumAtoms())
    require(base.GetAtomWithIdx(idx).GetNumImplicitHs() > 0)
    rw = Chem.RWMol(Chem.CombineMols(base, Chem.MolFromSmiles(fragment)))
    rw.AddBond(idx, base.GetNumAtoms(), Chem.BondType.SINGLE)
    Chem.SanitizeMol(rw)
    return Chem.MolToSmiles(rw)


def pendant(parent, product):
    """Removing one non-ring single bond must recover the complete parent."""
    for bond in product.GetBonds():
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        split = Chem.FragmentOnBonds(product, [bond.GetIdx()], addDummies=False)
        if canonical(parent) in Chem.MolToSmiles(split).split("."):
            return True
    return False


def retained(q, source, inputs, rows):
    """Sufficient evidence for P0 core retention, including extensions by a new ring."""
    key, label, sign = {
        21: ("tpsa", "TPSA", 1),
        22: ("logp", "Crippen LogP", 1),
        28: ("sa", "Contrib SA", -1),
    }[q]
    try:
        fragments = substituents(source)
        edits = Counter()
        gains = []
        expanded = 0
        for (parent,), row in zip(inputs, rows, strict=True):
            require(clean(row) and not row.get("error") and not row.get("preview"))
            head = fields(row["value"])
            require(canonical(names(head, "parentsmiles originalsmiles inputsmiles")) == canonical(parent))
            require(not any(k.startswith(("best", "selected", "final", "allderivatives")) for k in head))
            base = Chem.MolFromSmiles(parent)
            core = scaffold(molecule(parent))
            require(core)
            reported = names(head, "scaffoldsmiles scaffold")
            if reported is not None:
                require(canonical(reported) == core)
            if read(head, key, True) is not None:
                require(close(read(head, key, True), prop(parent, key), 0.0051))
            batch = head.get("derivatives", [head])
            require(batch and isinstance(batch, list))
            for field in ("nderivatives", "numderivatives"):
                require(head.get(field, len(batch)) == len(batch))
            seen = set()
            for x in batch:
                d = fold(x)
                s = smi(x)
                require(s != canonical(parent) and s not in seen)
                seen.add(s)
                m = molecule(s)
                require(m.HasSubstructMatch(molecule(core)) and d.get("scaffoldretained", True) is True)
                expanded += int(scaffold(m) != core)
                a, b = paired(parent, s, key, d, head)
                gain = sign * (b - a)
                require(gain > 1e-8)
                gains.append(gain)
                check_prop(d, s, "mw")
                for field in (
                    "delta" + key,
                    key + "increase",
                    "deltasascore",
                    "sascoreimprovement",
                    "scorereduction",
                ):
                    if field in d:
                        require(close(d[field], b - a if field.startswith("delta") else gain, 0.0051))
                idx = names(d, "siteatomidx parentatomindex")
                if idx is not None:
                    require(attach(base, idx, fragments[d["substituent"]]) == s)
                    require(
                        d.get("sitesymbol", base.GetAtomWithIdx(idx).GetSymbol())
                        == base.GetAtomWithIdx(idx).GetSymbol()
                    )
                    edits['Rebuilt from reported sites and substituents'] += 1
                elif "addedgroup" in d:
                    require(reported and "substituent" not in d)
                    ring = molecule(core)
                    require(
                        any(
                            attach(ring, atom.GetIdx(), d["addedgroup"]) == s
                            for atom in ring.GetAtoms()
                            if atom.GetAtomicNum() == 6 and atom.GetNumImplicitHs()
                        )
                    )
                    edits['Rebuilt from the scaffold and reported groups'] += 1
                else:
                    require(not {"substituent", "modification", "sitesymbol", "site", "position"} & d.keys())
                    require(pendant(parent, m))
                    edits['Removing the added group restores the parent'] += 1
        require(expanded and gains)
        return "yes", (
            f'{len(rows)} sets with {len(gains)} products, '
            + ", ".join(f'{k} ({n})' for k, n in edits.items())
            + f". Recomputed {label} for every item. Minimum {('increase' if sign == 1 else 'decrease')} of {min(gains):.4f}."
            + f'{expanded} products have a larger Murcko scaffold but retain the parent core as allowed in P0.'
        )
    except ERRORS:
        return None
