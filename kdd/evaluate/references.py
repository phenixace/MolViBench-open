"""Dispatch each task to its reference implementation.

A reference supplies one valid result. Task checks may accept alternate implementations.
"""

import math
from pathlib import Path
import random
from collections import Counter
from functools import lru_cache
from itertools import combinations

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors as D
from rdkit.Chem import rdFMCS
from rdkit.Chem import rdMolDescriptors as RD

from evaluate.executor import load_function_from_file

from .artifacts import csv_export, plot, run_export
from .catalog import TASKS, path
from .chemistry import (
    apply_template,
    canon,
    catalog,
    clustering,
    conformers,
    embed,
    max_diversity,
    mol,
    passes,
    properties,
    rmsd,
    similarities,
    substitute,
    tetrahedral,
)

REGISTERED = {}


def register_task(*keys):
    def register(fn):
        for key in keys:
            if key in REGISTERED:
                raise ValueError(key)
            REGISTERED[key] = fn
        return fn

    return register


@lru_cache(None)
def solution(key):
    fn = load_function_from_file(str(path(key)))
    if fn is None:
        raise ImportError(f"Reference failed to load: {key}")
    return fn


def reference(key, args, stage="P0", seed=42):
    """Evaluate only a trusted reference. Never load a submitted file here."""
    if key not in TASKS or TASKS[key]["status"] != "active":
        raise ValueError(key)
    random.seed(seed)
    np.random.seed(seed)

    def invoke(values):
        if key in REGISTERED:
            return REGISTERED[key](key, stage, seed, *values)
        return solution(key)(*values)

    from .methods import DECLARED, declaration

    value = run_export(key, args, invoke)
    if key in DECLARED and stage != "P0":
        return {"method": declaration(key, stage), "value": value}
    return value


@register_task("L1Q1", "L1Q21", "L1Q22", "L1Q23", "L1Q30", "L1Q65", "L1Q72", "L1Q73")
def single(key, stage, seed, s):
    m = mol(s)
    if key == "L1Q1":
        v = D.MolWt(m)
        return {"value": v, "convention": "average", "unit": "Da"} if stage != "P0" else v
    if key == "L1Q21":
        return [a.GetSymbol() for a in m.GetAtoms()]
    if key == "L1Q22":
        return [str(b.GetBondType()) for b in m.GetBonds()]
    if key == "L1Q23":
        charged = Chem.GetFormalCharge(m) != 0
        return {"value": charged, "convention": "net"} if stage != "P0" else charged
    if key == "L1Q30":
        # Domain restricted to specified tetrahedral stereochemistry.
        mirror = Chem.Mol(m)
        for atom in mirror.GetAtoms():
            atom.InvertChirality()
        return Chem.MolToSmiles(m) != Chem.MolToSmiles(mirror)
    if key == "L1Q65":
        from rdkit.Chem import Crippen

        contrib = [mr for _, mr in Crippen._GetAtomContribs(Chem.AddHs(m))]
        return {"atom_contributions": contrib, "total_MR": sum(contrib)}
    return passes(s, "Veber" if key == "L1Q72" else "Ghose")


@register_task("L1Q37")
def substructure(key, stage, seed, s, query):
    hits = mol(s).GetSubstructMatches(mol(query))
    return list(hits) if stage != "P0" else next(iter(hits), ())


@register_task("L2Q1")
def similarity(key, stage, seed, left, right):
    value = float(similarities([left, right])[0, 1])
    return (
        value
        if stage == "P0"
        else {"value": value, "method": "Morgan", "radius": 2, "bits": 2048, "chirality": False}
    )


@register_task("L2Q15", "L2Q16", "L2Q17", "L2Q18", "L2Q39")
def random_edit(key, stage, seed, s):
    if key == "L2Q39":
        m = mol(s)
        options = {}
        for i, j in combinations(range(m.GetNumAtoms()), 2):
            rw = Chem.RWMol(m)
            a, b = rw.GetAtomWithIdx(i), rw.GetAtomWithIdx(j)
            x, y = a.GetAtomicNum(), b.GetAtomicNum()
            if x == y:
                continue
            a.SetAtomicNum(y)
            b.SetAtomicNum(x)
            if Chem.SanitizeMol(rw, catchErrors=True) == Chem.SanitizeFlags.SANITIZE_NONE:
                product = Chem.MolToSmiles(rw)
                if product != canon(s):
                    options[product] = [i, j]
        return random.Random(seed).choice(sorted(options)) if options else None
    symbol = ("F", "Cl", "Br", "I")[int(key[3:]) - 15]
    sites = [(p, i) for p, matches in substitute(s, [symbol]).items() for i in matches]
    if not sites:
        return None
    product, i = random.Random(seed).choice(sites)
    return {"product": product, "site": i} if stage != "P0" else product


@register_task(
    "L2Q19", "L2Q20", "L2Q21", "L2Q22", "L2Q23", "L2Q24", "L2Q25", "L2Q26", "L2Q27", "L2Q34", "L2Q36"
)
def geometry(key, stage, seed, s, *params):
    if key == "L2Q25":
        return rmsd(*params) < 0.5
    n = {"L2Q23": 12, "L2Q24": 12, "L2Q26": 2, "L2Q27": 10}.get(key, 1)
    force = (
        "UFF" if key == "L2Q20" else "MMFF94" if key in ("L2Q21", "L2Q22", "L2Q23", "L2Q36") else None
    )
    samples = embed(s, n, seed, force)
    if not samples:
        return None
    if key == "L2Q19":
        return dict(xyz=samples[0]["xyz"], coordinate_unit="angstrom", explicit_hydrogens=True)
    if key in ("L2Q26", "L2Q27", "L2Q24"):
        size = mol(s).GetNumHeavyAtoms()
        coords = [c["xyz"][:size] for c in samples]
        d = [[rmsd(a, b) for b in coords] for a in coords]
        if key == "L2Q24":
            kept = []
            for i in range(len(coords)):
                if all(d[i][j] > 0.5 for j in kept):
                    kept.append(i)
            return {"xyz": coords, "kept": kept}
        return {"xyz": coords, "rmsd": d[0][1] if key == "L2Q26" else d}
    data = {"force_field": force, "unit": "kcal/mol", "explicit_hydrogens": True}
    if key == "L2Q23":
        return {
            **data,
            "samples": samples,
            "best": min(range(len(samples)), key=lambda i: samples[i]["energy"]),
        }
    if key == "L2Q36":
        data["below"] = samples[0]["energy"] < params[0]
    return {**data, **samples[0]}


@register_task("L2Q44")
def random_smiles(key, stage, seed, s):
    strings = {
        Chem.MolToSmiles(mol(s), canonical=False, rootedAtAtom=i)
        for i in range(min(100, mol(s).GetNumAtoms()))
    }
    return (
        sorted(strings)
        if stage == "P0"
        else {"smiles": sorted(strings), "attempts": min(100, mol(s).GetNumAtoms())}
    )


@register_task("L2Q61")
def graph(key, stage, seed, s):
    graph = solution(key)(s)
    graph["columns"] = [
        "atomic_number",
        "degree",
        "formal_charge",
        "total_h",
        "aromatic",
        "hybridization",
    ]
    graph["edge_attr"] = [b.GetBondTypeAsDouble() for b in mol(s).GetBonds() for _ in range(2)]
    return graph


@register_task("L3Q1", "L3Q2", "L3Q3", "L3Q6", "L3Q22", "L3Q23", "L3Q25", "L3Q44", "L3Q45", "L3Q46")
def template(key, stage, seed, *args):
    templates = {
        "L3Q1": "[C:1][OH:2]>>[C:1][Cl]",
        "L3Q2": "[C:1](=[O:2])[OH].[OH:3][C:4]>>[C:1](=[O:2])[O:3][C:4]",
        "L3Q3": "[C:1](=[O:2])[OH].[NH2:3][C:4]>>[C:1](=[O:2])[NH:3][C:4]",
    }
    if key in templates:
        rule = templates[key]
        return {"template": rule, "products": [x[0] for x in apply_template(args, rule)]}
    if key == "L3Q6":
        return apply_template(args, "[C:1]Cl.[OH2:2]>>[C:1][OH:2]")[0][0]
    s, rule = args
    if key in ("L3Q22", "L3Q25"):
        groups = apply_template(s, rule)
        return groups if key == "L3Q22" else bool(groups)
    if key in ("L3Q23", "L3Q44"):
        return {name: apply_template([s], smarts) for name, smarts in rule.items()}
    hits = {
        name: mol(s).GetSubstructMatches(Chem.MolFromSmarts(smarts)) for name, smarts in rule.items()
    }
    if key == "L3Q45":
        return sorted(name for name, groups in hits.items() if groups)
    return {name: sorted(set(tuple(sorted(g)) for g in groups)) for name, groups in hits.items()}


@register_task("L3Q24")
def reaction_balance(key, stage, seed, left, right):
    def counts(side):
        molecules = [Chem.AddHs(mol(s)) for s in side]
        return (
            Counter(a.GetAtomicNum() for m in molecules for a in m.GetAtoms()),
            sum(Chem.GetFormalCharge(m) for m in molecules),
        )

    return counts(left) == counts(right)


@register_task("L3Q33", "L3Q37", "L3Q65", "L3Q69", "L4Q70")
def definitions(key, stage, seed, s, *args):
    if key == "L3Q33":
        return tetrahedral(s)
    if key == "L3Q37":
        return canon(s) != canon(args[0]) and all(
            any(Chem.MolToSmiles(r) == canon(b) for r in Chem.ResonanceMolSupplier(mol(a)))
            for a, b in ((s, args[0]), (args[0], s))
        )
    if key == "L3Q65":
        return sorted({m.GetDescription() for m in catalog("BRENK").GetMatches(mol(s))})
    if key == "L3Q69":
        return {name: passes(s, name) for name in ("Veber", "Ghose", "Egan")}
    counts = dict(safe=0, risky=0, reject=0)
    for item in s:
        n = sum(passes(item, name) for name in ("Veber", "Ghose", "BRENK"))
        counts[("reject", "risky", "risky", "safe")[n]] += 1
    return counts


@register_task("L4Q63")
def export(key, stage, seed, source, target):
    csv_export(source, target)


@register_task("L4Q68")
def isomers(key, stage, seed, a, b):
    x, y = mol(a), mol(b)
    iso = RD.CalcMolFormula(x) == RD.CalcMolFormula(y) and Chem.MolToSmiles(
        x, False
    ) != Chem.MolToSmiles(y, False)
    if iso:
        samples = [embed(s, 10, seed, "MMFF94") for s in (a, b)]
        values = [min(c["energy"] for c in records) for records in samples]
        return dict(
            isomers=True,
            samples=samples,
            minima=values,
            unit="kcal/mol",
            lower=None if math.isclose(*values) else int(values[1] < values[0]),
        )
    mcs = rdFMCS.FindMCS([x, y], maximizeBonds=True, timeout=10)
    if mcs.canceled:
        raise TimeoutError("MCS did not finish")
    match = Chem.MolFromSmarts(mcs.smartsString)
    pairs = [m.GetSubstructMatch(match) for m in (x, y)]
    ids = [
        x.GetBondBetweenAtoms(pairs[0][bond.GetBeginAtomIdx()], pairs[0][bond.GetEndAtomIdx()]).GetIdx()
        for bond in match.GetBonds()
    ]
    return dict(
        isomers=False, common=Chem.MolFragmentToSmiles(x, list(pairs[0]), bondsToUse=ids), matches=pairs
    )


@register_task("L5Q2", "L5Q8", "L5Q9", "L5Q31", "L5Q40")
def enumeration(key, stage, seed, arg):
    if key == "L5Q8":
        return conformers(arg, seed)
    if key in ("L5Q31", "L5Q40"):
        return plot(arg, heat=key == "L5Q40")
    return sorted(
        substitute(arg, ["F", "Cl", "O", "N", "C"] if key == "L5Q2" else ["F", "Cl", "Br", "I"])
    )


@register_task(*(f"L5Q{q}" for q in (11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 33, 39)))
def screen(key, stage, seed, strings, *patterns):
    def keep(i, s):
        p = properties(s)
        if key == "L5Q11":
            return passes(s, "Lipinski")
        if key == "L5Q12":
            return p["TPSA"] < 140
        if key == "L5Q13":
            return 0 <= p["LogP"] <= 5
        if key == "L5Q14":
            return p["MW"] < 500
        if key == "L5Q15":
            return p["RotBonds"] < 10
        if key == "L5Q16":
            return p["QED"] > 0.6
        if key == "L5Q17":
            return passes(s, "PAINS")
        if key == "L5Q18":
            return not any(mol(s).HasSubstructMatch(Chem.MolFromSmarts(v)) for v in patterns[0].values())
        if key == "L5Q19":
            return (
                p["MW"] <= 400
                and 1 <= p["LogP"] <= 5
                and p["HBD"] <= 3
                and p["HBA"] <= 7
                and p["TPSA"] <= 90
                and p["RotBonds"] <= 8
            )
        if key == "L5Q20":
            return (
                p["MW"] <= 300
                and p["LogP"] <= 3
                and p["HBD"] <= 3
                and p["HBA"] <= 3
                and p["RotBonds"] <= 3
                and p["TPSA"] <= 60
            )
        if key == "L5Q33":
            return 0 <= p["LogP"] <= 5 and p["MW"] < 500
        return passes(s, "Lipinski") and all(
            similarities([s, t])[0, 1] < 0.4 for j, t in enumerate(strings) if j != i
        )

    return [canon(s) for i, s in enumerate(strings) if keep(i, s)]


@register_task("L5Q10", "L5Q32", "L5Q34", "L5Q36", "L5Q37")
def select(key, stage, seed, strings, *pool):
    if key == "L5Q10":
        existing = set(map(canon, strings))
        hits = {canon(s) for s in pool[0] if any(similarities([s, t])[0, 1] >= 0.6 for t in strings)}
        return {"method": "Morgan 2/2048 Tanimoto, no chirality", "smiles": sorted(hits - existing)}
    if key == "L5Q37":
        return clustering(strings)
    if key == "L5Q36":
        return max_diversity(strings)
    data = [dict(smiles=s, **properties(s)) for s in strings]
    if key == "L5Q32":
        return sorted(data, key=lambda x: x["TPSA"] / 200 - x["QED"])[:5]
    costs = [(abs(d["LogP"] - 2), d["TPSA"]) for d in data]
    return [
        s
        for s, (x, y) in zip(strings, costs)
        if y < 120 and not any(a <= x and b <= y and (a < x or b < y) for a, b in costs)
    ]


from .conditional import RULES, edit

register_task(*(f"L4Q{q}" for q in [*RULES, 10, 48]))(edit)


@register_task("L1Q32", "L1Q54")
def annotations(key, stage, seed, s):
    if key == "L1Q32":
        return {
            "columns": ["atomic_number", "degree", "charge", "hybridization", "aromatic"],
            "atom_indices": list(range(mol(s).GetNumAtoms())),
            "features": solution(key)(s),
        }
    m = mol(s)
    possible = {int(x.centeredOn) for x in Chem.FindPotentialStereo(m) if str(x.type) == "Bond_Double"}
    return [
        [
            b.GetBeginAtomIdx(),
            b.GetEndAtomIdx(),
            str(b.GetStereo()).replace("STEREO", "")
            if b.GetStereo() != Chem.BondStereo.STEREONONE
            else ("unassigned" if b.GetIdx() in possible else "not_applicable"),
        ]
        for b in m.GetBonds()
        if b.GetBondType() == Chem.BondType.DOUBLE
    ]


@register_task("L4Q45")
def split_mass(key, stage, seed, s):
    products = apply_template([s], "[C:1](=O)[O:2][C:3]>>[C:1](=O)O.[OH:2][C:3]")
    if not products:
        return None
    return [{"smiles": t, "molecular_weight": D.MolWt(mol(t))} for t in products[0]]


@register_task("L2Q35")
def random_valid(key, stage, seed):
    return random.Random(seed).choice(["CCCO", "CCCN", "CCOCC", "C1CCCCC1", "CC(C)CO", "CC(=O)N"])


@register_task("L5Q59", "L5Q61")
def screening_pipeline(key, stage, seed, first, second, filters):
    from rdkit.ML.Cluster import Butina

    query, lib = (second, first) if key == "L5Q59" else (first, second)
    sims = similarities([query] + lib)[0, 1:]
    props = [properties(s) for s in lib]
    order = sorted(range(len(lib)), key=lambda i: -sims[i])
    kept = [i for i in order if sims[i] >= 0.5] if key == "L5Q59" else order[:100]
    history = [{"stage": "similarity", "indices": kept, "count": len(kept)}]
    for name, (lo, hi) in filters.items():
        kept = [i for i in kept if lo <= props[i][name] <= hi]
        history.append({"stage": name, "indices": kept, "count": len(kept)})
    result = {
        "method": "Morgan radius 2, 2048 bits, Tanimoto",
        "filters": filters,
        "stages": history,
        "rank_by": "QED",
        "properties": props,
    }
    if key == "L5Q59":
        result["top"] = sorted(kept, key=lambda i: -props[i]["QED"])[:10]
    else:
        groups = []
        if kept:
            d = 1 - similarities([lib[i] for i in kept])
            lower = [d[i, j] for i in range(len(kept)) for j in range(i)]
            for indices in Butina.ClusterData(lower, len(kept), 0.4, isDistData=True):
                members = [kept[i] for i in indices]
                groups.append(
                    {"members": members, "representative": max(members, key=lambda i: props[i]["QED"])}
                )
        result.update(groups=groups, distance_threshold=0.4)
    return result


@register_task("L1Q43")
def functional_groups(key, stage, seed, s):
    from .methods import declaration

    m = mol(s)
    return [
        name
        for name, query in declaration(key, stage).items()
        if m.HasSubstructMatch(Chem.MolFromSmarts(query))
    ]


@register_task("L2Q55", "L5Q5")
def common_substructure(key, stage, seed, *args):
    ms = list(map(mol, args if key == "L2Q55" else args[0]))
    common = rdFMCS.FindMCS(ms, maximizeBonds=True, timeout=10)
    if common.canceled:
        raise TimeoutError
    query = Chem.MolFromSmarts(common.smartsString)
    return dict(
        smarts=common.smartsString,
        matches=[list(m.GetSubstructMatch(query)) for m in ms],
        bonds=common.numBonds,
    )


@register_task("L2Q60")
def standardize(key, stage, seed, s):
    from rdkit.Chem.MolStandardize import rdMolStandardize as std

    a = std.LargestFragmentChooser().choose(mol(s))
    b = std.TautomerEnumerator().Canonicalize(a)
    c = std.Uncharger().uncharge(b)
    return (
        Chem.MolToSmiles(c)
        if stage == "P0"
        else dict(
            policy="RDKit LargestFragmentChooser defaults",
            fragment=Chem.MolToSmiles(a),
            tautomer=Chem.MolToSmiles(b),
            uncharged=Chem.MolToSmiles(c),
        )
    )


@register_task("L2Q62")
def mapped_reaction(key, stage, seed, s, rule):
    from rdkit.Chem import AllChem

    rxn = AllChem.ReactionFromSmarts(rule)
    groups = rxn.RunReactants((mol(s),))
    if not groups:
        return []
    records = []
    for product in groups[0]:
        Chem.SanitizeMol(product)
        mapping = []
        for atom in product.GetAtoms():
            if atom.HasProp("old_mapno") and atom.HasProp("react_atom_idx"):
                i = atom.GetIntProp("react_atom_idx")
                n = atom.GetIntProp("old_mapno")
                atom.SetAtomMapNum(n)
                mapping.append(dict(reactant_index=i, map_number=n))
        records.append({"mapped_product": Chem.MolToSmiles(product), "correspondence": mapping})
    return records


@register_task("L2Q70")
def butina(key, stage, seed, strings, threshold):
    from rdkit.ML.Cluster import Butina

    idx = [i for i, s in enumerate(strings) if Chem.MolFromSmiles(s) is not None]
    matrix = 1 - similarities([strings[i] for i in idx])
    distances = [matrix[i, j] for i in range(len(idx)) for j in range(i)]
    labels = [None] * len(strings)
    for label, group in enumerate(
        Butina.ClusterData(distances, len(idx), threshold, isDistData=True, reordering=False)
    ):
        for j in group:
            labels[idx[j]] = label
    return labels


@register_task("L3Q53")
def difference_fp(key, stage, seed, rxn):
    from rdkit.Chem import AllChem

    rule = AllChem.ReactionFromSmarts(rxn, useSmiles=True)
    vector = AllChem.CreateDifferenceFingerprintForReaction(rule)
    return {"length": vector.GetLength(), "counts": vector.GetNonzeroElements()}


@register_task("L4Q9")
def optimize(key, stage, seed, s):
    if D.NumAromaticRings(mol(s)) == 0:
        return {"matched": False}
    before = embed(s, 1, seed)[0]
    from .chemistry import mmff

    before["energy"] = mmff(s, before["xyz"])[0]
    return {
        "matched": True,
        "before": before,
        "after": embed(s, 1, seed, "MMFF94")[0],
        "force_field": "MMFF94",
    }


@register_task("L4Q12")
def oxygen(key, stage, seed, s):
    m = mol(s)
    for a in m.GetAtoms():
        if a.GetAtomicNum() in (1, 6, 8):
            continue
        rw = Chem.RWMol(m)
        rw.ReplaceAtom(a.GetIdx(), Chem.Atom("O"))
        if not Chem.SanitizeMol(rw, catchErrors=True):
            return dict(matched=True, site=a.GetIdx(), product=Chem.MolToSmiles(rw), tpsa=D.TPSA(rw))
    return dict(matched=False, product=None)


@register_task("L4Q59")
def parsing(key, stage, seed, strings):
    result = {"valid": 0, "repaired": 0, "failed": 0}

    def valid(s):
        try:
            mol(s)
            return True
        except ValueError:
            return False

    for s in strings:
        cleaned = "".join(s.split())
        cleaned += ")" * max(0, cleaned.count("(") - cleaned.count(")"))
        label = "valid" if valid(s) else "repaired" if valid(cleaned) else "failed"
        result[label] += 1
    return result


@register_task("L4Q60")
def sequential(key, stage, seed, s, rules):
    return [{"rule": r, "products": apply_template([s], r)} for r in rules]


@register_task("L4Q65")
def rounds(key, stage, seed, s):
    records = []
    for choices in (["C"], ["O"], ["F", "Cl", "Br"]):
        products = sorted(substitute(s, choices))
        if not products:
            return dict(history=records, best=None)
        s = max(products, key=lambda p: D.qed(mol(p)))
        records.append(dict(products=products, best=s, QED=D.qed(mol(s))))
    return dict(history=records, best=s)


@register_task("L4Q69")
def top_sa(key, stage, seed, s):
    from rdkit.Contrib.SA_Score.sascorer import calculateScore

    products = {
        p
        for group in ("C", "O", "N", "F", "Cl", "OC", "C(=O)O")
        for (p,) in apply_template([s], "[cH:1]>>[c:1]" + group)
    }
    kept = sorted(p for p in products if passes(p, "Lipinski"))
    scores = [dict(smiles=p, SA=calculateScore(mol(p))) for p in kept]
    return sorted(scores, key=lambda r: r["SA"])[:3]


@register_task("L4Q74")
def cascade(key, stage, seed, strings):
    stages = []
    for name in ("Lipinski", "Veber", "PAINS", "BRENK"):
        strings = [s for s in strings if passes(s, name)]
        stages.append(dict(stage=name, count=len(strings)))
    return dict(
        stages=stages,
        method="MW<=500, LogP<=5, HBD<=5, HBA<=10. RotBonds<=10, TPSA<=140. RDKit PAINS and BRENK.",
    )


from .edits import LOCAL, local_edit

register_task(*LOCAL)(local_edit)

from .analysis_tasks import domain, evolve, growth, improve, matched_pairs, supervised

register_task("L3Q71", "L5Q54", "L5Q55", "L5Q63")(supervised)
register_task("L5Q64")(domain)
register_task("L3Q57", "L5Q56")(matched_pairs)
register_task("L4Q56")(improve)
register_task("L5Q42")(growth)
register_task("L5Q58")(evolve)


@register_task("L2Q49", "L4Q64")
def kmeans_groups(key, stage, seed, source):
    from sklearn.cluster import KMeans

    from .chemistry import fp
    from .methods import MORGAN

    if key == "L4Q64":
        import io

        records = [
            (i, standardize("L2Q60", "P1", seed, Chem.MolToSmiles(m))["tautomer"])
            for i, m in enumerate(Chem.ForwardSDMolSupplier(io.BytesIO(source.encode())))
            if m
        ]
        k = 5
    else:
        records = list(enumerate(source))
        k = 3
    if key == "L2Q49" and stage == "P2":
        seed = 42
    matrix = np.asarray([list(fp(s)) for _, s in records])
    labels = KMeans(n_clusters=k, n_init=10, random_state=seed).fit_predict(matrix)
    groups = []
    for label in range(k):
        members = [
            dict(index=i, smiles=s, qed=D.qed(mol(s)))
            for (i, s), g in zip(records, labels)
            if g == label
        ]
        groups.append(
            dict(members=members, representative=max(members, key=lambda x: x["qed"])["index"])
        )
    return dict(groups=groups, method=MORGAN, seed=seed, algorithm="KMeans", n_init=10)


@register_task("L3Q54", "L3Q55")
def boc(key, stage, seed, s):
    from rdkit.Chem import AllChem

    add = "[NH2:1]>>[NH:1]C(=O)OC(C)(C)C"
    remove = "[NH:1]C(=O)OC(C)(C)C>>[NH2:1]"
    rxn = AllChem.ReactionFromSmarts(add if key == "L3Q54" else remove)
    for (p,) in rxn.RunReactants((mol(s),)):
        if not Chem.SanitizeMol(p, catchErrors=True):
            site = next(a.GetIntProp("react_atom_idx") for a in p.GetAtoms() if a.HasProp("old_mapno"))
            return dict(product=Chem.MolToSmiles(p), site=site)
    return None


@register_task("L4Q52", "L4Q54")
def polar(key, stage, seed, s):
    rng = random.Random(seed)
    if key == "L4Q52":
        before = D.MolLogP(mol(s))
        symbol = "C" if before < 0 else "O" if before > 3 else None
        product = min(substitute(s, [symbol]), default=s) if symbol else s
        after = D.MolLogP(mol(product))
        return dict(before=before, product=product, after=after, in_range=1 <= after <= 3)
    history = []
    for _ in range(30):
        if D.TPSA(mol(s)) >= 60:
            break
        pool = sorted(substitute(s, ["O"]))
        if not pool:
            break
        s = rng.choice(pool)
        history.append(dict(product=s, TPSA=D.TPSA(mol(s)), accepted=True))
    return dict(history=history, final=s, rounds=len(history), success=60 <= D.TPSA(mol(s)) <= 90)


@register_task("L4Q71", "L4Q75")
def library_queries(key, stage, seed, query, strings):
    from .methods import MORGAN

    if key == "L4Q71":
        sim = similarities([query] + strings)[0, 1:]
        top = sorted(range(len(strings)), key=lambda i: -sim[i])[:10]
        hits = [strings[i] for i in top if passes(strings[i], "PAINS") and passes(strings[i], "BRENK")]
        return dict(top=top, hits=hits, method=MORGAN + ", Tanimoto, RDKit PAINS and BRENK")
    from rdkit import rdBase
    from rdkit.Contrib.SA_Score.sascorer import calculateScore

    hits = [
        dict(index=i, smiles=s, SA=calculateScore(mol(s)), **properties(s))
        for i, s in enumerate(strings)
        if mol(s).HasSubstructMatch(mol(query))
    ]
    return dict(
        top=sorted(hits, key=lambda r: r["SA"])[:5],
        query="SMILES",
        SA="RDKit Contrib SA_Score " + rdBase.rdkitVersion,
    )


@register_task("L5Q4", "L5Q48")
def match_pool(key, stage, seed, name, *patterns):
    from .catalog import LIB, LIB2

    pattern = patterns[0] if patterns else name
    pool = sorted(set(LIB + LIB2))
    query = Chem.MolFromSmarts(pattern)
    hits = [s for s in pool if mol(s).HasSubstructMatch(query)]
    if key == "L5Q4":
        return dict(scope="finite small-molecule library", pool=pool, hits=hits)
    kept = [s for s in hits if D.TPSA(mol(s)) < 90]
    return dict(
        name=name,
        pattern=pattern,
        candidates=hits,
        kept=kept,
        top=sorted(kept, key=lambda s: D.MolWt(mol(s)))[:3],
    )


@register_task("L5Q49")
def representatives(key, stage, seed, strings):
    ids = [i for i, s in enumerate(strings) if passes(s, "Lipinski")]
    part = clustering([strings[i] for i in ids])
    for g in part["groups"]:
        g["members"] = [ids[i] for i in g["members"]]
        g["representative"] = ids[g["representative"]]
    return dict(part, selection="maximum QED per group")


@register_task("L5Q51", "L5Q60")
def maxmin(key, stage, seed, inputs, *groups):
    from .methods import DISTANCE

    trace = []
    if key == "L5Q60":
        strings = solution("L2Q65")(inputs, dict(enumerate(groups[0], 1)))
        trace.append(["enumerated", len(strings)])
        for rule in ("Lipinski", "Veber", "PAINS", "BRENK"):
            strings = [s for s in strings if passes(s, rule)]
            trace.append([rule, len(strings)])
        limit = 50
    else:
        strings = inputs
        limit = 20
    selected = []
    if strings:
        dist = 1 - similarities(strings)
        selected.append(0)
        while len(selected) < min(limit, len(strings)):
            remaining = (i for i in range(len(strings)) if i not in selected)
            selected.append(max(remaining, key=lambda i: min(dist[i, j] for j in selected)))
    return dict(
        method=DISTANCE,
        stages=trace,
        indices=selected,
        selected=[dict(smiles=strings[i], **properties(strings[i])) for i in selected],
    )


@register_task("L1Q57", "L1Q63")
def atomic_values(key, stage, seed, s):
    """Preserve original atom indices, including unresolved values."""
    m = mol(s)
    if key == "L1Q57":
        from rdkit.Chem import rdPartialCharges

        rdPartialCharges.ComputeGasteigerCharges(m)
        result = {}
        for a in m.GetAtoms():
            value = a.GetDoubleProp("_GasteigerCharge") if a.HasProp("_GasteigerCharge") else math.nan
            result[a.GetIdx()] = round(value, 4) if math.isfinite(value) else None
        return result
    return {
        a.GetIdx(): None
        if a.GetHybridization() == Chem.HybridizationType.UNSPECIFIED
        else str(a.GetHybridization())
        for a in m.GetAtoms()
    }


@register_task("L2Q66")
def ranked_similarities(key, stage, seed, query, strings, top_k=5):
    from rdkit import DataStructs
    from .chemistry import fp

    query_fp = fp(query)
    ranked = []
    for s in strings:
        try:
            score = DataStructs.TanimotoSimilarity(query_fp, fp(s))
        except ValueError:
            continue
        ranked.append(dict(smiles=canon(s), similarity=score))
    # A stable sort preserves library order only for actual ties. Never round before ranking.
    ranked.sort(key=lambda r: -r["similarity"])
    return ranked[:top_k]


@register_task("L3Q61")
def cycloaddition(key, stage, seed, azide, alkyne):
    # Only neutralize the two reacting azide nitrogens. Preserve spectator ions.
    rule = "[C:1]#[C:2].[N:3]=[N+:4]=[N-:5]>>[N:3]1-[N+0:4]=[N+0:5]-[C:1]=[C:2]1"
    return [p for (p,) in apply_template((alkyne, azide), rule)] or None


@register_task("L4Q11")
def trim_scaffold(key, stage, seed, s):
    from rdkit.Chem.Scaffolds.MurckoScaffold import GetScaffoldForMol

    m = mol(s)
    count = m.GetNumHeavyAtoms()
    if count <= 20:
        return None
    core = GetScaffoldForMol(m)
    if not core.GetNumAtoms():
        return dict(num_atoms=count, empty_scaffold=True, product=None, molecular_weight=None)
    Chem.SanitizeMol(core)
    return dict(
        num_atoms=count,
        empty_scaffold=False,
        product=Chem.MolToSmiles(core),
        molecular_weight=round(D.ExactMolWt(core), 4),
    )


@register_task("L4Q17")
def ester_products(key, stage, seed, s):
    """One non-ring ester linkage yielding two separate fragments."""
    m = mol(s)
    for c, _, o, _ in m.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=[OX1])-!@[OX2H0]-[#6]")):
        rw = Chem.RWMol(m)
        rw.RemoveBond(c, o)
        rw.AddBond(c, rw.AddAtom(Chem.Atom("O")), Chem.BondType.SINGLE)
        indices = []
        parts = Chem.GetMolFrags(rw, asMols=True, fragsMolAtomMapping=indices)
        if len(parts) != 2:
            continue
        acid, alcohol = parts if c in indices[0] else parts[::-1]
        return dict(
            has_ester=True,
            product_acid=Chem.MolToSmiles(acid),
            product_alcohol=Chem.MolToSmiles(alcohol),
            formula_acid=RD.CalcMolFormula(acid),
            formula_alcohol=RD.CalcMolFormula(alcohol),
        )
    return None


@register_task("L4Q23")
def single_ring_products(key, stage, seed, s):
    m = mol(s)
    rings = m.GetSubstructMatches(Chem.MolFromSmarts("c1ccccc1"))
    if not rings:
        return None
    products = set()
    for ring in rings:
        sites = [i for i in ring if m.GetAtomWithIdx(i).GetTotalNumHs() == 1]
        for pair in combinations(sites, 2):
            rw = Chem.RWMol(m)
            for idx in pair:
                rw.GetAtomWithIdx(idx).SetNumExplicitHs(0)
                rw.AddBond(idx, rw.AddAtom(Chem.Atom("Br")), Chem.BondType.SINGLE)
            Chem.SanitizeMol(rw)
            products.add(Chem.MolToSmiles(rw))
    return dict(has_aromatic_ring=True, products=sorted(products), num_products=len(products))


@register_task("L4Q72")
def ranked_substituents(key, stage, seed, core, groups, top_k=5):
    # Request every combination from the enumerator before applying the cutoff.
    result = solution(key)(core, groups, math.prod(map(len, groups.values())))
    if result is not None:
        rows = result["top_k"]
        rows.sort(key=lambda r: -D.qed(mol(r["smiles"])))
        result["top_k"] = rows[:top_k]
    return result


@register_task("L3Q72", "L5Q62")
def generation_summary(key, stage, seed, generated, reference_smiles=None):
    # Empty SMILES parse as a zero-atom graph. Retain the input in the validity denominator.
    def records(values):
        return [s if isinstance(s, str) and s.strip() else "invalid" for s in values]

    return solution(key)(records(generated), records(reference_smiles or []))


from . import final_tasks as final

register_task("L1Q52", "L1Q62", "L2Q7", "L2Q8", "L2Q13", "L2Q14", "L2Q57", "L3Q52", *final.SITE)(final.simple)
register_task("L2Q47", "L2Q48")(final.projection)
register_task("L4Q13", "L4Q50")(final.stereo)
register_task("L3Q42", "L3Q56", "L4Q55", "L4Q61", "L5Q53")(final.swap)
register_task("L4Q57")(final.backtrack)
register_task("L4Q51", "L4Q62", "L4Q66", "L4Q73")(final.multistep)
register_task(*final.OPTIMIZE)(final.optimize)
register_task("L5Q1", "L5Q57")(final.focused)
register_task("L5Q7", "L5Q43")(final.rearrange)
register_task("L5Q46")(final.conformer)
register_task(*(f"L5Q{q}" for q in (3, 6, 29, 30, 35, 41, 44, 45, 47, 52)))(final.fragments)

def source_for(key):
    """Return the implementation location used by reference()."""
    import inspect
    from .catalog import ROOT
    fn = REGISTERED.get(key)
    location = Path(inspect.getfile(fn)).resolve() if fn else path(key)
    return location.relative_to(ROOT).as_posix(), fn.__name__ if fn else "level_function"
