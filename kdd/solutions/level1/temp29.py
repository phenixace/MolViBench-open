from rdkit import Chem

def level_function(mol):



    try:
        mol = Chem.MolFromSmiles(mol)
        if mol is None:
            return None
        # Per explicit atom in input order. Implicit H atoms have no separate entry.
        table = Chem.GetPeriodicTable()
        return [table.GetNOuterElecs(a.GetAtomicNum()) - a.GetFormalCharge()
                for a in mol.GetAtoms()]
    except Exception as e:
        print(e)
        return None

if __name__ == '__main__':
    smiles = 'CC[C@H](F)C(=O)O'
    print(f'Output: {level_function(smiles)}')
