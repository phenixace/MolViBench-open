"""Lossless geometry evidence for the two conformer-generation tasks."""

from functools import wraps
from itertools import combinations

import numpy as np
from rdkit import Chem


def encode_mol(molecule):
    """SMILES alone discards coordinates. Atom maps bind each row to the returned graph."""
    tagged = Chem.Mol(molecule)
    for i, atom in enumerate(tagged.GetAtoms()):
        atom.SetAtomMapNum(i + 1)
    return {
        "__type__": "rdkit.Mol",
        "smiles": Chem.MolToSmiles(molecule),
        "mapped_smiles": Chem.MolToSmiles(tagged),
        "num_atoms": molecule.GetNumAtoms(),
        "conformers": [
            dict(id=c.GetId(), is_3d=c.Is3D(), xyz=c.GetPositions().tolist())
            for c in molecule.GetConformers()
        ],
    }


def ordered_coordinates(target, record):
    """Use the input atom order even if the submitted molecule was renumbered."""
    options = Chem.SmilesParserParams()
    options.removeHs = False
    m = Chem.MolFromSmiles(record["mapped_smiles"], options)
    if m is None or m.GetNumAtoms() != record["num_atoms"]:
        raise ValueError("inconsistent graph")
    order = [a.GetAtomMapNum() - 1 for a in m.GetAtoms()]
    if sorted(order) != list(range(m.GetNumAtoms())):
        raise ValueError("invalid atom mapping")
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    if m.GetNumAtoms() != target.GetNumAtoms():
        target = Chem.AddHs(target)
    if m.GetNumAtoms() != target.GetNumAtoms() or m.GetNumBonds() != target.GetNumBonds():
        return None
    match = m.GetSubstructMatch(target, useChirality=True)
    if not match:
        return None
    rows = [order[i] for i in match]
    coords = []
    for conformer in record["conformers"]:
        if len(conformer["xyz"]) != len(rows) or conformer["is_3d"] is not True:
            return None
        coords.append([conformer["xyz"][i] for i in rows])
    return coords


def tetrahedral_geometry(molecule, xyz):
    """Reject planar sp3 carbon centers, independently of the coordinate axes."""
    x = np.asarray(xyz, dtype=float)
    for atom in molecule.GetAtoms():
        if (atom.GetAtomicNum() != 6 or atom.GetHybridization() != Chem.HybridizationType.SP3
                or atom.GetDegree() < 3):
            continue
        v = [x[n.GetIdx()] - x[atom.GetIdx()] for n in atom.GetNeighbors()]
        # A normalized scalar triple product vanishes for coplanar bonds.
        unit = [a / max(float(np.linalg.norm(a)), 1e-12) for a in v]
        if any(abs(np.linalg.det(triple)) < 0.10 for triple in combinations(unit, 3)):
            return False
    return True


def observe_sampling():
    """Count successful and attempted RDKit embeddings inside a single-use worker."""
    from rdkit.Chem import AllChem, rdDistGeom
    log = []

    def track(fn, multiple):
        @wraps(fn)
        def wrapped(*args, **kwargs):
            result = fn(*args, **kwargs)
            molecule = args[0] if args else kwargs["mol"]
            requested = kwargs.get("numConfs", args[1] if len(args) > 1 else 10) if multiple else 1
            ids = list(result) if multiple else ([] if result < 0 else [result])
            log.append(dict(smiles=Chem.MolToSmiles(Chem.RemoveHs(molecule)),
                            attempted=int(requested), successful=len(ids)))
            return result
        return wrapped

    for name in ("EmbedMolecule", "EmbedMultipleConfs"):
        observed = track(getattr(rdDistGeom, name), name == "EmbedMultipleConfs")
        for module in (rdDistGeom, AllChem):
            setattr(module, name, observed)
    return log
