"""Trusted smoke test for the L1Q2 molecular formula request."""
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors


def level_function(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return rdMolDescriptors.CalcMolFormula(mol)
