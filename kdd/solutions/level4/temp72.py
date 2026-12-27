from itertools import product
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors


def _attach(core, groups):
    mol = Chem.RWMol(core)
    sites = {a.GetAtomMapNum(): a.GetIdx() for a in core.GetAtoms() if not a.GetAtomicNum()}
    if set(sites) != {int(k) for k in groups}:
        return None
    for key, smiles in groups.items():
        site = mol.GetAtomWithIdx(sites[int(key)])
        fragment = Chem.MolFromSmiles(smiles)
        if site.GetDegree() != 1 or not fragment or not fragment.GetNumAtoms():
            return None
        offset = mol.GetNumAtoms()
        mol.InsertMol(fragment)
        mol.AddBond(site.GetNeighbors()[0].GetIdx(), offset, site.GetBonds()[0].GetBondType())
    for idx in sorted(sites.values(), reverse=True):
        mol.RemoveAtom(idx)
    Chem.SanitizeMol(mol)
    return Chem.MolToSmiles(mol)


def level_function(core_smiles, rgroup_dict, top_k=5):
    core = Chem.MolFromSmiles(core_smiles)
    if core is None or not rgroup_dict:
        return None
    keys = sorted(rgroup_dict)
    all_products = set()
    for combo in product(*(rgroup_dict[k] for k in keys)):
        try:
            smi = _attach(core, dict(zip(keys, combo)))
        except (ValueError, RuntimeError):
            continue
        if smi:
            all_products.add(smi)

    scored = []
    for smi in sorted(all_products):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        mw = Descriptors.MolWt(mol)
        logp = Crippen.MolLogP(mol)
        hbd = rdMolDescriptors.CalcNumHBD(mol)
        hba = rdMolDescriptors.CalcNumHBA(mol)
        if mw < 500 and logp < 5 and hbd <= 5 and hba <= 10:
            qed = Descriptors.qed(mol)
            scored.append({"smiles": smi, "QED": round(qed, 4),
                          "MW": round(mw, 2), "LogP": round(logp, 2)})

    scored.sort(key=lambda x: x["QED"], reverse=True)

    return {
        "total_enumerated": len(all_products),
        "lipinski_pass": len(scored),
        "top_k": scored[:top_k]
    }


if __name__ == '__main__':
    core = '[*:1]c1ccc([*:2])cc1[*:3]'
    rgroups = {1: ['C', 'CC', 'F'], 2: ['O', 'N', 'Cl'], 3: ['C', 'OC']}
    result = level_function(core, rgroups, top_k=5)
    if result:
        print(f"Output: {result['total_enumerated']}{result['lipinski_pass']}")
        for r in result['top_k']:
            print(f"Output: {r['smiles']}{r['QED']}")
