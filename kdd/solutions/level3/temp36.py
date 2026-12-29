"""Test a diastereomer relationship for specified tetrahedral and alkene stereochemistry."""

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

    def constitution(mol):
        graph = Chem.Mol(mol)
        Chem.RemoveStereochemistry(graph)
        return Chem.MolToSmiles(graph)  # Preserve isotopes and formal charges.

    target = Chem.MolToSmiles(right)
    if constitution(left) != constitution(right) or Chem.MolToSmiles(left) == target:
        return False

    # Reflect every tetrahedral center together. Reflection preserves E/Z geometry.
    # A pure E/Z pair is distinct even when neither molecule has a chiral center.
    for atom in left.GetAtoms():
        if atom.GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            atom.InvertChirality()
    return Chem.MolToSmiles(left) != target
