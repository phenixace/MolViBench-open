"""Feasibility witnesses for the final question edition, independent of v1 scripts.

An example chosen here is not a unique answer for an open-ended generation task.
"""

from collections import Counter
from itertools import combinations
from random import Random

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, BRICS, Draw, rdDepictor, rdFingerprintGenerator, rdFMCS, rdMolDescriptors
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

from .chemistry import (
    apply_template,
    canon,
    fp,
    mol,
    passes,
    properties,
    similarities,
    substitute,
    tetrahedral,
)
from .edits import aromatic_sites
from .methods import MORGAN

SIM = "Tanimoto, " + MORGAN
SITE = {"L2Q12": 12, "L3Q4": 5, "L3Q5": 31}
OPTIMIZE = {f"L5Q{q}" for q in (21, 22, 23, 24, 26, 27, 28)}


def core(s):
    return MurckoScaffoldSmiles(smiles=s)


def mcs(strings):
    if len(strings) == 1:
        return Chem.MolToSmarts(mol(strings[0]))
    result = rdFMCS.FindMCS(list(map(mol, strings)), maximizeBonds=True, timeout=10)
    if result.canceled:
        raise RuntimeError("Incomplete MCS search")
    return result.smartsString


def chart(points, line=False):
    # Serializing float32 t-SNE coordinates promotes them to Python float.
    xy = np.asarray(points, dtype=float)
    scale = (xy - xy.min(axis=0)) / np.maximum(np.ptp(xy, axis=0), 1e-10)
    pts = [(round(24 + 460 * x, 4), round(314 - 290 * y, 4)) for x, y in scale]
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="520" height="340">']
    if line:
        parts.append(
            '<polyline fill="none" stroke="teal" points="' + " ".join(f"{x},{y}" for x, y in pts) + '"/>'
        )
    for i, (x, y) in enumerate(pts):
        parts.append(
            f'<circle cx="{x}" cy="{y}" r="3" fill="teal"/><text x="{x + 4}" y="{y - 4}">{i}</text>'
        )
    return "".join(parts) + "</svg>"


def projection(key, stage, seed, strings):
    from sklearn.decomposition import PCA
    from sklearn.manifold import TSNE

    data = np.array([list(fp(s)) for s in strings], dtype=float)
    if key == "L2Q47":
        method = dict(name="PCA", center=True, scale=False, svd_solver="full")
        coords = PCA(n_components=2, svd_solver="full").fit_transform(data)
    else:
        params = dict(
            perplexity=3,
            random_state=42,
            init="random",
            learning_rate="auto",
            metric="euclidean",
            method="exact",
        )
        method = dict(name="t-SNE", **params)
        coords = TSNE(n_components=2, **params).fit_transform(data)
    return dict(coords=coords.tolist(), svg=chart(coords), fingerprint=MORGAN, projection=method)


def simple(key, stage, seed, s, *args):
    if key == "L1Q52":
        fragments = [
            m
            for m in Chem.GetMolFrags(mol(s), asMols=True)
            if any(a.GetAtomicNum() == 6 for a in m.GetAtoms())
        ]
        size = max((m.GetNumHeavyAtoms() for m in fragments), default=0)
        largest = sorted({Chem.MolToSmiles(m) for m in fragments if m.GetNumHeavyAtoms() == size})
        return largest if stage == "P2" else next(iter(largest), None)
    if key == "L1Q62":
        rw = Chem.RWMol(mol(s))
        for atom in list(rw.GetAtoms()):
            rw.ReplaceAtom(
                atom.GetIdx(),
                Chem.AtomFromSmarts(f"[#{atom.GetAtomicNum()};{atom.GetFormalCharge():+d}]"),
            )
        return Chem.MolToSmarts(rw)
    if key == "L2Q57":
        left, right = mol(s), mol(args[0])
        pattern = Chem.MolFromSmarts(mcs([s, args[0]]))
        matches = [m.GetSubstructMatch(pattern) for m in (left, right)]
        rdDepictor.Compute2DCoords(left)
        rdDepictor.GenerateDepictionMatching2DStructure(right, left, list(zip(*matches)))
        return Draw.MolsToGridImage([left, right], molsPerRow=2, highlightAtomLists=matches, useSVG=True)
    if key == "L3Q52":
        target, rules = args
        return sorted(
            name for name, rule in rules.items() if [canon(target)] in apply_template([s], rule)
        )
    if key in ("L2Q7", "L2Q8"):
        choices = aromatic_sites(s, 44 if key == "L2Q7" else 8)
        if key == "L2Q8" and stage == "P2":
            m = mol(s)
            return sorted(
                p for p, sites in choices.items() if any(m.GetBondBetweenAtoms(i, j) for i, j in sites)
            )
        return sorted(choices)
    if key in SITE:
        choices = aromatic_sites(s, SITE[key])
        p = min(choices)
        return p if stage == "P0" else dict(product=p, site=min(choices[p])[0])
    rule = {"L2Q13": "[c:1][CH3]>>[c:1]O", "L2Q14": "[c:1][OH]>>[c:1]OC"}[key]
    return apply_template([s], rule)[0][0]


def mirror(s):
    m = mol(s)
    for atom in m.GetAtoms():
        atom.InvertChirality()
    return Chem.MolToSmiles(m)


def stereo(key, stage, seed, s):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
    method = "Tanimoto, Morgan bit vector, radius 2, 2048 bits, chirality"

    def sim(a, b):
        return DataStructs.TanimotoSimilarity(gen.GetFingerprint(mol(a)), gen.GetFingerprint(mol(b)))

    if key == "L4Q13":
        other = mirror(s)
        if other == canon(s):
            return dict(has_center=False)
        return dict(
            has_center=True, original=canon(s), mirror=other, method=method, similarity=sim(s, other)
        )
    structures = sorted(tetrahedral(s))
    pairs = [[a, mirror(a)] for a in structures if a < mirror(a) and mirror(a) in structures]
    order = [s for pair in pairs for s in pair]
    return dict(
        isomers=structures,
        pairs=pairs,
        order=order,
        method=method,
        matrix=[[sim(a, b) for b in order] for a in order],
    )


def cut(s):
    """Single-ring fixtures have one ring-to-side-chain bond. Preserve both endpoints."""
    m = mol(s)
    (bond,) = [b for b in m.GetBonds() if b.GetBeginAtom().IsInRing() != b.GetEndAtom().IsInRing()]
    a, b = bond.GetBeginAtom(), bond.GetEndAtom()
    if not a.IsInRing():
        a, b = b, a
    fragments = Chem.FragmentOnBonds(m, [bond.GetIdx()], dummyLabels=[(0, 0)])
    out = {}
    for part in Chem.GetMolFrags(fragments, asMols=True):
        (dummy,) = [i for i in part.GetAtoms() if i.GetAtomicNum() == 0]
        dummy.SetAtomMapNum(1)
        out["ring" if part.GetRingInfo().NumRings() else "side"] = Chem.MolToSmiles(part)
    return dict(**out, ring_site=a.GetIdx(), side_site=b.GetIdx())


def attach(a, b):
    result = Chem.molzip(Chem.CombineMols(mol(a), mol(b)))
    Chem.SanitizeMol(result)
    return Chem.MolToSmiles(result)


def swap(key, stage, seed, s, *args):
    old = cut(s)
    if key == "L4Q61":
        rows = []
        for source, other in ((s, args[0]), (args[0], s)):
            left, right = cut(source), cut(other)
            p = attach(left["ring"], right["side"])
            rows.append(
                dict(
                    **left,
                    new_side=right["side"],
                    donor_site=right["side_site"],
                    product=p,
                    similarity=similarities([source, p])[0, 1],
                )
            )
        return dict(method=SIM, rows=rows)
    if key == "L3Q56":
        dummy = next(a for a in mol(args[0]).GetAtoms() if not a.GetAtomicNum())
        return dict(
            **old,
            new_ring=args[0],
            new_site=dummy.GetNeighbors()[0].GetIdx(),
            product=attach(args[0], old["side"]),
        )
    if key == "L5Q53":
        rows = []
        for ring in ("[*:1]C1CCCCC1", "[*:1]C1CCOC1"):
            p = attach(ring, old["side"])
            after, before = properties(p), properties(s)
            rows.append(
                dict(
                    new_ring=ring,
                    product=p,
                    delta={k: after[k] - before[k] for k in ("LogP", "TPSA", "QED")},
                )
            )
        return dict(**old, rows=rows)
    sides = ["[*:1]" + frag for frag in ("CC", "F", "CCC", "Cl", "O", "CO", "C", "N", "C#N")]
    if key == "L3Q42":
        side = Random(seed).choice([a for a in sides if canon(a) != old["side"]])
        return dict(**old, new_side=side, product=attach(old["ring"], side))
    best, best_qed, history, stale = canon(s), properties(s)["QED"], [], 0
    for side in sides:
        p = attach(old["ring"], side)
        if p == canon(s):
            continue
        score = properties(p)["QED"]
        history.append(dict(side=side, product=p, QED=score))
        if score > best_qed:
            best, best_qed, stale = p, score, 0
        else:
            stale += 1
        if stale == 2:
            break
    if stale != 2:
        raise ValueError("search stopped prematurely")
    return dict(history=history, best=best, QED=best_qed)


def additions(s, fragments, aromatic=False):
    m = mol(s)
    result = {}
    for atom in m.GetAtoms():
        if atom.GetAtomicNum() != 6 or not atom.GetTotalNumHs() or aromatic and not atom.GetIsAromatic():
            continue
        for fragment in fragments:
            rw = Chem.RWMol(m)
            idx = atom.GetIdx()
            start = rw.GetNumAtoms()
            rw.InsertMol(mol(fragment))
            rw.AddBond(idx, start, Chem.BondType.SINGLE)
            if not Chem.SanitizeMol(rw, catchErrors=True):
                p = Chem.MolToSmiles(rw)
                result.setdefault(p, dict(product=p, site=idx, fragment=fragment))
    return result


def backtrack(key, stage, seed, low, high):
    history = []

    def search(s):
        for p in additions(s, ["Br", "Cl", "C"], True):
            if len(history) >= 30:
                break
            mass = properties(p)["MW"]
            row = dict(parent=s, candidate=p, MW=mass)
            history.append(row)
            if low <= mass <= high:
                row["action"] = "accept"
                return p
            if mass <= high:
                row["action"] = "grow"
                found = search(p)
                if found:
                    return found
            row.update(action="rollback", restored=s)
        return None

    p = search("c1ccccc1")
    return dict(product=p, success=p is not None, history=history)


def multistep(key, stage, seed, source):
    if key == "L4Q51":
        mw = properties(source)["MW"]
        if mw > 300:
            parts = BRICS.BRICSDecompose(mol(source))
            largest = max(sorted(parts), key=lambda p: mol(p).GetNumHeavyAtoms())
            capped = Chem.DeleteSubstructs(mol(largest), Chem.MolFromSmarts("[#0]"))
            Chem.SanitizeMol(capped)
            p = Chem.MolToSmiles(capped)
            branch = "BRICS"
        else:
            p = next(iter(additions(source, ["c1ccccc1"])))
            branch = "growth"
        return dict(MW=mw, branch=branch, product=p, LogP=properties(p)["LogP"])
    if key == "L4Q66":
        rows = []
        for i, frag in enumerate(source[:4]):
            p = frag if not i else next(iter(additions(p, [frag])))
            rows.append(dict(index=i, product=p, MW=properties(p)["MW"]))
        return dict(history=rows, svg=chart([[i, r["MW"]] for i, r in enumerate(rows)], True))
    if key == "L4Q62":
        sim = similarities(source)
        pair = max(combinations(range(len(source)), 2), key=lambda ij: sim[ij])
        return dict(method=SIM, graph=sim.tolist(), pair=list(pair), mcs=mcs([source[i] for i in pair]))
    from .references import butina

    labels = butina(key, stage, seed, source, 0.7)
    groups = []
    for label in sorted(set(labels)):
        indices = [i for i, v in enumerate(labels) if v == label]
        strings = [source[i] for i in indices]
        groups.append(
            dict(
                members=indices,
                mcs=mcs(strings),
                scaffolds=dict(Counter(core(s) or "acyclic" for s in strings)),
            )
        )
    return dict(method="Butina 0.7, 1 - " + SIM, groups=groups)


def score_sa(s):
    from rdkit.Contrib.SA_Score import sascorer

    return sascorer.calculateScore(mol(s))


def descriptors(key, s):
    names = {
        21: ["TPSA", "MW"],
        22: ["LogP"],
        23: ["LogP"],
        24: ["TPSA"],
        26: ["HeavyAtomCount", "MW"],
        27: ["HeavyAtomCount", "QED"],
    }
    if key == "L5Q28":
        return dict(SA=score_sa(s), MW=properties(s)["MW"], HeavyAtomCount=mol(s).GetNumHeavyAtoms())
    values = properties(s)
    return {name: values[name] for name in names[int(key[3:])]}


def reaches(key, stage, s, p):
    if "." in p or canon(s) == canon(p) or core(p) != core(s):
        return False
    a, b = descriptors(key, s), descriptors(key, p)
    if key == "L5Q21":
        return b["TPSA"] > a["TPSA"] and (
            stage != "P2" or b["TPSA"] - a["TPSA"] >= 15 and b["MW"] - a["MW"] <= 40
        )
    if key == "L5Q22":
        return b["LogP"] > a["LogP"]
    if key == "L5Q23":
        return 2 <= b["LogP"] <= 3
    if key == "L5Q24":
        return b["TPSA"] < 100
    if key == "L5Q26":
        return b["HeavyAtomCount"] < a["HeavyAtomCount"] and b["MW"] < a["MW"]
    if key == "L5Q27":
        return b["HeavyAtomCount"] > a["HeavyAtomCount"] and b["QED"] > 0.5
    return b["SA"] < a["SA"] and (
        stage != "P2" or b["MW"] <= a["MW"] and b["HeavyAtomCount"] > mol(core(s)).GetNumHeavyAtoms()
    )


def changes(s):
    """Examples of local edits. An edit outside this set can still be valid."""
    m = mol(s)
    for atom in m.GetAtoms():
        if atom.GetDegree() != 1 or atom.GetBonds()[0].GetBondType() != Chem.BondType.SINGLE:
            continue
        rw = Chem.RWMol(m)
        neighbor = rw.GetAtomWithIdx(atom.GetNeighbors()[0].GetIdx())
        if neighbor.GetAtomicNum() == 6:
            neighbor.SetNoImplicit(False)
            neighbor.SetNumExplicitHs(0)
        rw.RemoveAtom(atom.GetIdx())
        if not Chem.SanitizeMol(rw, catchErrors=True):
            Chem.AssignStereochemistry(rw, cleanIt=True, force=True)
            yield dict(product=Chem.MolToSmiles(rw), site=atom.GetIdx(), removed=atom.GetSymbol())
    if m.GetRingInfo().NumRings() == 1:
        try:
            parts = cut(s)
        except ValueError:
            pass
        else:
            for frag in ("C", "CC", "O"):
                new = "[*:1]" + frag
                yield dict(product=attach(parts["ring"], new), site=parts["ring_site"], replacement=new)
    yield from additions(s, ["O", "N", "C", "CC", "Cl", "CCO", "CCC", "F"]).values()


def optimize(key, stage, seed, s):
    for row in changes(s):
        p = row["product"]
        if reaches(key, "P2", s, p):
            return dict(**row, core=core(s), before=descriptors(key, s), after=descriptors(key, p))
    raise ValueError(f"no feasible local edit for {s}")


def ring(n):
    return "C1" + "C" * (n - 1) + "1"


def formula(s):
    return rdMolDescriptors.CalcMolFormula(mol(s))


def rearrange(key, stage, seed, s):
    n = mol(s).GetNumAtoms()
    if key == "L5Q7":
        p = "C=" + "C" * (n - 1) if any(a.IsInRing() for a in mol(s).GetAtoms()) else ring(n)
        return dict(product=p, formula=formula(p))
    carbons = n - 1
    rows = []
    for size in range(3, carbons):
        for p in [
            "O" + "C" * (carbons - size) + ring(size),
            "C" * (carbons - size + 1) + "C1" + "C" * (size - 2) + "O1",
        ]:
            rows.append(dict(product=p, formula=formula(p), ring_size=size, TPSA=properties(p)["TPSA"]))
    best = min(rows, key=lambda row: row["TPSA"])["product"]
    return dict(candidates=rows, best=best, QED=properties(best)["QED"])


def focused(key, stage, seed, strings):
    rows = {}
    inputs = set(map(canon, strings))
    for s in strings:
        for p in substitute(s, ["C", "F", "O"]):
            if p in inputs:
                continue
            scores = similarities([p, *strings])[0, 1:]
            if max(scores) > 0.7 if key == "L5Q1" else max(scores) >= 0.6:
                rows[p] = dict(product=p, reference=int(np.argmax(scores)), similarity=max(scores))
    result = dict(method=SIM, rows=list(rows.values()))
    if key == "L5Q57":
        n = len(strings)
        sim = similarities([*strings, *rows])
        result.update(
            coverage=float((sim[:n, n:] >= 0.6).any(axis=1).mean()),
            diversity=float((1 - sim[n:, n:][np.triu_indices(len(rows), 1)]).mean()),
        )
    if not rows:
        raise ValueError("empty focused library")
    return result


def fragments(key, stage, seed, source, *args):
    if key == "L5Q6":
        pool = args[0]
        products = {attach(source, frag): i for i, frag in enumerate(pool)}
        return [dict(product=p, index=i) for p, i in products.items()]
    if key == "L5Q35":
        return sorted([dict(smiles=s, SA=score_sa(s)) for s in source], key=lambda row: row["SA"])[:5]
    if key == "L5Q41":
        scaffolds = list(dict.fromkeys(core(s) for s in source))
        rows = {
            p: dict(**row, scaffold=scaffold, passed=passes(p, "Lipinski"))
            for scaffold in scaffolds
            for p, row in additions(scaffold, ["O", "CC", "F", "C" * 32]).items()
        }
        return dict(
            scaffolds=scaffolds,
            candidates=list(rows.values()),
            selected=[p for p, r in rows.items() if r["passed"]],
        )
    if key == "L5Q52":
        parts = [sorted(BRICS.BRICSDecompose(mol(s))) for s in source]
        excluded = set(map(canon, source))
        products = {}
        for i, j in combinations(range(len(parts)), 2):
            for a in parts[i]:
                for b in parts[j]:
                    for m in BRICS.BRICSBuild(
                        [mol(b)],
                        seeds=[mol(a)],
                        maxDepth=0,
                        scrambleReagents=False,
                        onlyCompleteMols=True,
                    ):
                        if Chem.SanitizeMol(m, catchErrors=True):
                            continue
                        p = Chem.MolToSmiles(m)
                        if p not in excluded and "*" not in p:
                            products[p] = dict(
                                product=p, indices=[i, j], fragments=[a, b], QED=properties(p)["QED"]
                            )
        return list(products.values())
    if key == "L5Q29":
        # Locate the one N-heterocycle and change only the attached ring.
        m = mol(source)
        (hetero,) = [
            r
            for r in m.GetRingInfo().AtomRings()
            if any(m.GetAtomWithIdx(i).GetAtomicNum() == 7 for i in r)
        ]
        (b,) = [
            b for b in m.GetBonds() if (b.GetBeginAtomIdx() in hetero) != (b.GetEndAtomIdx() in hetero)
        ]
        pieces = Chem.FragmentOnBonds(m, [b.GetIdx()], dummyLabels=[(0, 0)])
        fragments = Chem.GetMolFrags(pieces, asMols=True)
        for frag in fragments:
            for a in frag.GetAtoms():
                if not a.GetAtomicNum():
                    a.SetAtomMapNum(1)
        ring, side = sorted(map(Chem.MolToSmiles, fragments), key=lambda s: mol(s).GetNumHeavyAtoms())
        new = "[*:1]c1ccncn1"
        p = attach(side, new)
        return dict(
            side=side,
            original=ring,
            new_ring=new,
            bond=[b.GetBeginAtomIdx(), b.GetEndAtomIdx()],
            product=p,
            method=SIM,
            similarity=similarities([source, p])[0, 1],
        )
    if key == "L5Q3":
        rows = [
            next(iter(additions(source, [frag]).values()))
            for frag in ("C", "CC", "CCC", "CO", "CN", "F", "Cl", "OC", "O", "N")
        ]
        return dict(scaffold=source, candidates=rows)
    if key == "L5Q30":
        rows = [
            dict(**r, LogP=properties(p)["LogP"])
            for p, r in additions(source, ["C", "F", "O"], True).items()
        ]
        return dict(before=properties(source)["LogP"], candidates=rows)
    rows = []
    selected = []
    groups = {
        44: ["F", "Cl", "Br", "I"],
        45: ["C", "Cl", "CC", "CCC", "OC", "OC(C)C", "C(F)(F)F"],
        47: ["CC", "CCC", "CCCC", "c1ccccc1", "C" * 15],
    }
    for p, r in additions(source, groups[int(key[3:])]).items():
        values = properties(p)
        if key == "L5Q44":
            r.update(MW=values["MW"])
            if values["MW"] < 450:
                selected.append(dict(product=p, SA=score_sa(p)))
        elif key == "L5Q45":
            r.update(QED=values["QED"])
            if values["QED"] > 0.7:
                selected.append(dict(product=p, similarity=similarities([source, p])[0, 1]))
        else:
            r.update(LogP=values["LogP"])
            if 2 <= values["LogP"] <= 4:
                selected.append(dict(product=p, QED=values["QED"]))
        rows.append(r)
    return dict(candidates=rows, selected=selected, **({"method": SIM} if key == "L5Q45" else {}))


def conformer(key, stage, seed, strings):
    common = mcs(strings)
    query = Chem.MolFromSmarts(common)
    if query.GetNumBonds() < 1:
        raise ValueError("no common bond")
    rows = []
    for p in additions(strings[0], ["F", "C"]):
        if p in set(map(canon, strings)) or not mol(p).HasSubstructMatch(query):
            continue
        m = Chem.AddHs(mol(p))
        if AllChem.EmbedMolecule(m, randomSeed=seed) != 0:
            raise ValueError("embedding failed")
        initial = m.GetConformer().GetPositions().tolist()
        status = AllChem.MMFFOptimizeMolecule(m, mmffVariant="MMFF94", maxIters=200)
        rows.append(
            dict(
                product=p,
                initial=initial,
                limit=200,
                status=status,
                final=m.GetConformer().GetPositions().tolist() if status == 0 else None,
            )
        )
    return dict(mcs=common, attempts=rows, selected=[r["product"] for r in rows if r["status"] == 0])
