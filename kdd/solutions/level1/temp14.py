from rdkit import Chem
from rdkit.Chem import Draw

def level_function(mol):



    try:
        mol = Chem.MolFromSmiles(mol)
        if mol is None:
            return None
        drawer = Draw.rdMolDraw2D.MolDraw2DSVG(300, 300)
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        return drawer.GetDrawingText()
    except Exception as e:
        print(e)
        return None

if __name__ == '__main__':
    smiles = 'CCO'
    print(f'Output: {level_function(smiles)}')
