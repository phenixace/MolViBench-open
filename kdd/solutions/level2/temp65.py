from itertools import product
from rdkit import Chem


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


def level_function(core_smiles, rgroup_lists):
    core = Chem.MolFromSmiles(core_smiles)
    if core is None or not rgroup_lists:
        return None
    keys = sorted(rgroup_lists)
    all_products = set()
    for combo in product(*(rgroup_lists[k] for k in keys)):
        try:
            smi = _attach(core, dict(zip(keys, combo)))
        except (ValueError, RuntimeError):
            continue
        if smi:
            all_products.add(smi)
    return sorted(all_products)


if __name__ == '__main__':
    core = '[*:1]c1ccc([*:2])cc1'
    rgroups = {1: ['C', 'CC', 'O'], 2: ['F', 'Cl', 'N']}
    result = level_function(core, rgroups)
    print(f'Output: {(len(result) if result else 0)}')
    if result:
        for smi in result[:5]:
            print(f'Output: {smi}')
