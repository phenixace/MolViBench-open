from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

def level_function(reaction_smiles):
    try:
        parts = reaction_smiles.split(">>")
        if len(parts) != 2:
            return None

        reactant_smis = parts[0].split(".")
        product_smis = parts[1].split(".")

        reactants = [Chem.MolFromSmiles(s) for s in reactant_smis]
        products = [Chem.MolFromSmiles(s) for s in product_smis]
        if any(m is None or not m.GetNumAtoms() for m in reactants + products):
            return None

        # Narrow structural heuristics for the four textbook classes.
        # No mechanistic inference is possible for general reaction SMILES.
        def counts(molecules, smarts):
            pattern = Chem.MolFromSmarts(smarts)
            return sum(len(m.GetSubstructMatches(pattern)) for m in molecules)

        def change(smarts):
            return counts(products, smarts) - counts(reactants, smarts)

        alkene = change('[#6]=[#6]')
        halide = change('[#6]-[F,Cl,Br,I]')
        if alkene > 0 and halide < 0:
            return "Elimination"
        if alkene < 0 and halide > 0:
            return "Electrophilic addition"
        if alkene == 0 and halide < 0 and change('[#6]-[N,O,S]') > 0:
            return "Nucleophilic substitution"
        if len(reactants) == len(products) == 1:
            a, b = reactants[0], products[0]
            if (rdMolDescriptors.CalcMolFormula(a) == rdMolDescriptors.CalcMolFormula(b)
                    and Chem.MolToSmiles(a, False) != Chem.MolToSmiles(b, False)):
                return "Rearrangement"
        return None
    except Exception as e:
        print(e)
        return None


if __name__ == '__main__':
    rxn = 'CCBr.O>>CCO.Br'
    print(f'Output: {level_function(rxn)}')
