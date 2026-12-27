"""Small, shared molecular operations. All outputs admit JSON transport."""

from functools import lru_cache
from itertools import combinations
from math import isfinite

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, rdFingerprintGenerator
from rdkit.Chem import Descriptors as D
from rdkit.Chem import rdMolDescriptors as RD
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams


def mol(smiles):
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("Expected nonempty SMILES")
    options = Chem.SmilesParserParams()
    options.parseName = False
    m = Chem.MolFromSmiles(smiles, options)
    if m is None or not m.GetNumAtoms():
        raise ValueError("Invalid SMILES")
    return m


def canon(s):
    return Chem.MolToSmiles(mol(s))


def fp(s, method="Morgan"):
    gen = {
        "Morgan": rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048),
        "RDK": rdFingerprintGenerator.GetRDKitFPGenerator(fpSize=2048),
    }[method]
    return gen.GetFingerprint(mol(s))


def similarities(smiles, method="Morgan"):
    fps = [fp(s, method) for s in smiles]
    return np.array([DataStructs.BulkTanimotoSimilarity(f, fps) for f in fps])


@lru_cache(None)
def catalog(name):
    p = FilterCatalogParams()
    p.AddCatalog(getattr(FilterCatalogParams.FilterCatalogs, name))
    return FilterCatalog(p)


def properties(s):
    m = mol(s)
    return dict(
        MW=D.MolWt(m),
        LogP=D.MolLogP(m),
        TPSA=D.TPSA(m),
        QED=D.qed(m),
        HBD=D.NumHDonors(m),
        HBA=D.NumHAcceptors(m),
        RotBonds=RD.CalcNumRotatableBonds(m),
        RingCount=D.RingCount(m),
        HeavyAtomCount=m.GetNumHeavyAtoms(),
    )


def passes(s, rule):
    if rule in ("PAINS", "BRENK"):
        return not catalog(rule).HasMatch(mol(s))
    p = properties(s)
    if rule == "Lipinski":
        return p["MW"] <= 500 and p["LogP"] <= 5 and p["HBD"] <= 5 and p["HBA"] <= 10
    if rule == "Veber":
        return p["RotBonds"] <= 10 and p["TPSA"] <= 140
    if rule == "Egan":
        return p["TPSA"] <= 131.6 and p["LogP"] <= 5.88
    if rule == "Ghose":
        atoms = Chem.AddHs(mol(s)).GetNumAtoms()
        return (
            160 <= p["MW"] <= 480
            and -0.4 <= p["LogP"] <= 5.6
            and 20 <= atoms <= 70
            and 40 <= D.MolMR(mol(s)) <= 130
        )
    raise KeyError(rule)


def substitute(s, symbols):
    """Single substitution at a carbon bearing H, quotient by product identity."""
    m = mol(s)
    products = {}
    for a in m.GetAtoms():
        if a.GetAtomicNum() != 6 or not a.GetTotalNumHs():
            continue
        for symbol in symbols:
            rw = Chem.RWMol(m)
            idx = a.GetIdx()
            site = rw.GetAtomWithIdx(idx)
            if site.GetNumExplicitHs():
                site.SetNumExplicitHs(site.GetNumExplicitHs() - 1)
            rw.AddBond(idx, rw.AddAtom(Chem.Atom(symbol)), Chem.BondType.SINGLE)
            Chem.SanitizeMol(rw)
            products.setdefault(Chem.MolToSmiles(rw), []).append(idx)
    return products


def apply_template(inputs, smarts):
    rxn = AllChem.ReactionFromSmarts(smarts)
    if rxn is None or rxn.GetNumReactantTemplates() != len(inputs):
        raise ValueError("Template arity mismatch")
    products = set()
    for group in rxn.RunReactants(tuple(map(mol, inputs)), maxProducts=0):
        try:
            for product in group:
                Chem.SanitizeMol(product)
        except (RuntimeError, ValueError):
            continue
        products.add(tuple(sorted(Chem.MolToSmiles(m) for m in group)))
    return [list(p) for p in sorted(products)]


def rmsd(left, right):
    a, b = (np.asarray(x, dtype=float) for x in (left, right))
    if a.shape != b.shape or a.ndim != 2 or a.shape[1] != 3 or not a.size:
        raise ValueError("Mismatched coordinates")
    if not (np.isfinite(a).all() and np.isfinite(b).all()):
        raise ValueError("Non-finite coordinates")
    a, b = a - a.mean(axis=0), b - b.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    return float(np.sqrt(np.mean(np.sum((a @ u @ vt - b) ** 2, axis=1))))


def mmff(s, xyz):
    m = Chem.AddHs(mol(s))
    if len(xyz) != m.GetNumAtoms():
        raise ValueError("Expected explicit-H coordinates")
    c = Chem.Conformer(len(xyz))
    for i, pos in enumerate(xyz):
        c.SetAtomPosition(i, tuple(float(x) for x in pos))
    m.AddConformer(c)
    props = AllChem.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94")
    ff = AllChem.MMFFGetMoleculeForceField(m, props)
    return float(ff.CalcEnergy()), float(np.linalg.norm(ff.CalcGrad()))


def embed(s, n, seed, optimize=None):
    m = Chem.AddHs(mol(s))
    coords = []
    for cid in AllChem.EmbedMultipleConfs(m, numConfs=n, randomSeed=seed, numThreads=1):
        row = {}
        if optimize:
            if optimize == "MMFF94":
                props = AllChem.MMFFGetMoleculeProperties(m, mmffVariant=optimize)
                if props is None:
                    return []
                ff = AllChem.MMFFGetMoleculeForceField(m, props, confId=cid)
            elif optimize == "UFF":
                ff = AllChem.UFFGetMoleculeForceField(m, confId=cid)
            else:
                raise ValueError(optimize)
            row["initial_energy"] = ff.CalcEnergy()
            row["converged"] = ff.Minimize(maxIts=1000) == 0
            row["energy"] = ff.CalcEnergy()
            if not isfinite(row["energy"]):
                raise ValueError("Non-finite energy")
        row["xyz"] = m.GetConformer(cid).GetPositions().tolist()
        coords.append(row)
    return coords


def tetrahedral(s):
    from rdkit.Chem.EnumerateStereoisomers import (
        EnumerateStereoisomers,
        StereoEnumerationOptions,
    )

    opt = StereoEnumerationOptions(onlyUnassigned=True, unique=True, maxIsomers=0)
    found = set()
    for m in EnumerateStereoisomers(mol(s), options=opt):
        for bond, original in zip(m.GetBonds(), mol(s).GetBonds()):
            bond.SetStereo(original.GetStereo())
            bond.SetBondDir(original.GetBondDir())
        found.add(Chem.MolToSmiles(m))
    return sorted(found)


def conformers(s, seed):
    result = {}
    for iso in tetrahedral(s):
        size = mol(iso).GetNumHeavyAtoms()
        kept = []
        for c in embed(iso, 10, seed):
            xyz = c["xyz"][:size]
            if all(rmsd(xyz, prior) >= 0.5 for prior in kept):
                kept.append(xyz)
        result[iso] = {"xyz": kept, "attempts": 10, "retained": len(kept)}
    return result


def cluster_groups(strings, method="Morgan", k=3, linkage="complete"):
    """Deterministic agglomeration with input-index tie breaking."""
    from scipy.cluster.hierarchy import cut_tree
    from scipy.cluster.hierarchy import linkage as agglomerate
    from scipy.spatial.distance import squareform

    if not 1 <= k <= len(strings) or linkage not in ("average", "single", "complete"):
        raise ValueError("Invalid cluster request")
    dist = 1 - similarities(strings, method)
    if len(strings) == 1:
        return [[0]]
    labels = cut_tree(agglomerate(squareform(dist), method=linkage), n_clusters=k).ravel()
    return [np.flatnonzero(labels == label).tolist() for label in np.unique(labels)]


def clustering(strings, method="Morgan", k=3, linkage="complete"):
    groups = []
    scores = [D.qed(mol(s)) for s in strings]
    for members in cluster_groups(strings, method, k, linkage):
        rep = max(members, key=scores.__getitem__)
        groups.append({"members": members, "representative": rep, "qed": scores[rep]})
    return {"method": method, "linkage": linkage, "groups": groups}


def max_diversity(strings):
    dist = 1 - similarities(strings)

    def score(group):
        return min((dist[a, b] for a, b in combinations(group, 2)), default=0.0)

    group = max(combinations(range(len(strings)), min(10, len(strings))), key=score)
    return [strings[i] for i in group]
