"""Test an enantiomer relationship for specified tetrahedral and alkene stereochemistry."""

from rdkit import Chem


def level_function(mol1, mol2):
    left, right = Chem.MolFromSmiles(mol1), Chem.MolFromSmiles(mol2)
    for mol in (left, right):
        if mol is None:
            return False
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
        if any(s.specified != Chem.StereoSpecified.Specified for s in Chem.FindPotentialStereo(mol)):
            return False

    target = Chem.MolToSmiles(right)
    if Chem.MolToSmiles(left) == target:
        return False  # This also excludes meso compounds equal to their mirror.

    # Reflect every tetrahedral center together. Reflection preserves E/Z geometry.
    for atom in left.GetAtoms():
        if atom.GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            atom.InvertChirality()
    return Chem.MolToSmiles(left) == target
