from rdkit import Chem


def level_function(mol):

    try:
        mol_obj = Chem.MolFromSmiles(mol)
        if mol_obj is None:
            return None
        # Choose a single carbon-containing fragment by heavy-atom count.
        # Canonical SMILES breaks equal-size ties independently of input order.
        fragments = Chem.GetMolFrags(mol_obj, asMols=True)
        ranked = [(-frag.GetNumHeavyAtoms(), Chem.MolToSmiles(frag))
                  for frag in fragments if any(a.GetAtomicNum() == 6 for a in frag.GetAtoms())]
        return min(ranked)[1] if ranked else None
    except Exception as e:
        print(e)
        return None


if __name__ == '__main__':
    smiles = '[Na+].[Cl-].CCO'
    print(f'Output: {level_function(smiles)}')
