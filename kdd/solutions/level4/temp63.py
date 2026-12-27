import os
from rdkit import Chem
from rdkit.Chem import Descriptors
import pandas as pd


def level_function(smiles_list, output_csv=None):
    # Accept a CSV path for the task and a list for preloaded legacy cases.

    try:

        if isinstance(smiles_list, (str, os.PathLike)):
            data = pd.read_csv(smiles_list)
            column = next(c for c in data.columns if c.strip().lower() == "smiles")
            smiles_list = data[column].dropna().tolist()
        valid = {}
        for smi in smiles_list:
            mol = Chem.MolFromSmiles(smi)
            if mol is not None:
                canonical = Chem.MolToSmiles(mol)
                if canonical not in valid:
                    valid[canonical] = mol

        if not valid:
            return None


        rows = []
        for smi, mol in valid.items():
            rows.append({
                "SMILES": smi,
                "MW": round(Descriptors.MolWt(mol), 2),
                "LogP": round(Descriptors.MolLogP(mol), 4),
                "TPSA": round(Descriptors.TPSA(mol), 2),
                "QED": round(Descriptors.qed(mol), 4)
            })

        df = pd.DataFrame(rows)
        df = df.sort_values("QED", ascending=False).reset_index(drop=True)

        if output_csv is not None:
            df.to_csv(output_csv, index=False)
        return {
            "total_input": len(smiles_list),
            "valid_unique": len(valid),
            "dataframe": df.to_dict(orient="records"),
            "csv_string": df.to_csv(index=False)
        }
    except Exception as e:
        print(e)
        return None


if __name__ == '__main__':
    mols = ['CCO', 'c1ccccc1', 'CCO', 'INVALID', 'CC(=O)Nc1ccccc1', 'c1ccc(O)cc1', 'c1ccccc1']
    result = level_function(mols)
    if result:
        print(f"Output: {result['valid_unique']}")
        print('Output:', result['csv_string'][:500])
