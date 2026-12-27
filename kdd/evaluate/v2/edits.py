"""Finite witnesses for local changes. Keep input indices through symmetry."""

from itertools import combinations
from random import Random

from rdkit import Chem

from .chemistry import canon, mol, substitute

LOCAL = {f"L2Q{q}" for q in (37, 38, 40, 41, 42, 43)} | {f"L3Q{q}" for q in (40, 41, 43)}


def options(key, s):
    m = mol(s)
    products = {}

    def add(rw, sites):
        if (
            not rw.GetNumAtoms()
            or Chem.SanitizeMol(rw, catchErrors=True)
            or len(Chem.GetMolFrags(rw)) != 1
        ):
            return
        out = Chem.MolToSmiles(rw)
        if out != canon(s):
            products.setdefault(out, set()).add(tuple(sorted(sites)))

    if key in {"L2Q41", "L2Q42", "L2Q43"}:
        atoms = {"L2Q41": ["C"], "L2Q42": ["O"], "L2Q43": ["F", "Cl", "Br", "I"]}[key]
        return {p: {(i,) for i in indices} for p, indices in substitute(s, atoms).items()}
    if key in {"L2Q37", "L2Q38", "L3Q40"}:
        for atom in m.GetAtoms():
            i = atom.GetIdx()
            rw = Chem.RWMol(m)
            if key == "L3Q40":
                for symbol in ("C", "N", "O"):
                    rw = Chem.RWMol(m)
                    rw.ReplaceAtom(i, Chem.Atom(symbol))
                    add(rw, [i])
            else:
                if key == "L2Q38" and (atom.GetDegree() != 1 or atom.GetNeighbors()[0].GetDegree() < 3):
                    continue
                rw.RemoveAtom(i)
                add(rw, [i])
    else:
        for b in m.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if key == "L3Q43":
                if b.IsInRing() and b.GetBondType() == Chem.BondType.SINGLE:
                    rw = Chem.RWMol(m)
                    rw.RemoveBond(i, j)
                    add(rw, [i, j])
            elif not b.GetIsAromatic():
                for order in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE):
                    if key == "L3Q41" and abs(int(order) - b.GetBondTypeAsDouble()) != 1:
                        continue
                    rw = Chem.RWMol(m)
                    rw.GetBondBetweenAtoms(i, j).SetBondType(order)
                    add(rw, [i, j])
    return products


def local_edit(key, stage, seed, s):
    choices = options(key, s)
    p = Random(seed).choice(sorted(choices)) if choices else None
    if stage == "P0":
        return p
    return dict(product=p, sites=list(min(choices[p])) if p else [], found=p is not None)


def aromatic_sites(s, q):
    additions = {
        8: "C",
        12: "Cl",
        31: "S(=O)(=O)O",
        1: "O",
        5: "[N+](=O)[O-]",
        28: "N=[N+]=[N-]",
        34: "F",
        40: "[N+](=O)[O-]",
        44: "C",
    }
    m = mol(s)
    indices = [
        a.GetIdx()
        for a in m.GetAtoms()
        if a.GetAtomicNum() == 6 and a.GetIsAromatic() and a.GetTotalNumHs()
    ]
    choices = {}
    for sites in combinations(indices, 2 if q in (8, 40) else 1):
        rw = Chem.RWMol(m)
        for i in sites:
            start = rw.GetNumAtoms()
            atom = rw.GetAtomWithIdx(i)
            if atom.GetNumExplicitHs():
                atom.SetNumExplicitHs(atom.GetNumExplicitHs() - 1)
            rw.InsertMol(mol(additions[q]))
            rw.AddBond(i, start, Chem.BondType.SINGLE)
        if not Chem.SanitizeMol(rw, catchErrors=True):
            choices.setdefault(Chem.MolToSmiles(rw), set()).add(sites)
    return choices
