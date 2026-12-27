"""Independent allowable edits for conditional graph-transformation tasks.

The templates define single-step graph operations on the simple test domains.
No inference about actual synthesis, kinetics or reaction mechanism is made.
"""

from rdkit import Chem
from rdkit.Chem import Descriptors as D
from rdkit.Chem import rdMolDescriptors as RD

from .chemistry import apply_template, canon, mol

# Each specification is a witness, not a requirement to use reaction SMARTS.
RULES = {
    1: ("[cH:1]>>[c:1]O", "logp"),
    2: ("[C:1](=O)[OH]>>[C:1](=O)OC", "molecular_weight"),
    3: ("[NH2;+0;$(N[#6]);!$(N[C,S]=O):1]>>[NH:1]C(=O)C", "tpsa"),
    4: ("[c,C:1][F,Cl,Br,I]>>[*:1]", "logp"),
    5: ("[cH:1]>>[c:1][N+](=O)[O-]", "mol_mr"),
    6: ("[C:1]=[C:2]>>[C:1][C:2]", "molecular_weight"),
    7: ("[CX4:1][OH]>>[C:1]Cl", "molecular_formula"),
    8: ("[#6:1][C:2](=O)[#6:3]>>[*:1][C:2](O)[*:3]", "qed"),
    14: ("[cH:1]>>[c:1]C", "logp"),
    15: ("[C:1](=O)[OH]>>[C:1](=O)N", "molecular_formula"),
    16: ("[NH2;+0;$(N[#6]);!$(N[C,S]=O):1]>>[N+;H0:1](=O)[O-]", "molecular_weight"),
    18: ("[C:1]#[C:2]>>[C:1]=[C:2]", "molecular_weight"),
    19: ("[nH0;+0:1]>>[n+:1]C", "logp"),
    20: ("[C:1]=[C:2]>>[C:1](Br)[C:2]Br", "molecular_formula"),
    22: ("[CX4:1][OH]>>[C:1]OC", "tpsa"),
    24: ("[NH2;!$(N[C,S]=O):1]>>[NH:1]C", "logp"),
    25: ("[C:1](=O)[OH]>>[C:1]O", "molecular_weight"),
    26: ("[CH:1]=O>>[C:1](=O)O", "tpsa"),
    27: ("[CX4:1][F,Cl,Br,I]>>[C:1]O", "molecular_weight"),
    28: ("[cH:1]>>[c:1]N=[N+]=[N-]", "mol_mr"),
    29: ("[C:1](=O)O[#6]>>[C:1](=O)N", "molecular_formula"),
    30: ("[C:1]#N>>[C:1](=O)O", "logp"),
    31: ("[cH:1]>>[c:1]S(=O)(=O)O", "molecular_formula"),
    32: ("[C:1]=[C:2]>>[C:1]1O[C:2]1", "tpsa"),
    33: ("[CX4;!H0:1][CX4:2][OH]>>[C:1]=[C:2]", "molecular_weight"),
    34: ("[cH:1]>>[c:1]F", "logp"),
    36: ("[nH0;+0:1]>>[nH+:1]", "total_charge"),
    37: ("[CX4;!H0:1][C:2](=[O:3])[#6:4]>>[C:1]=[C:2]([OH:3])[*:4]", "molecular_formula"),
    38: ("[N;H1,H2;!$(N[C,S]=O):1]>>[N:1]S(=O)(=O)C", "tpsa"),
    39: ("[CX4:1][OH]>>[C:1]OC(=O)C", "molecular_weight"),
    40: ("[cH:1]>>[c:1][N+](=O)[O-]", "molecular_formula"),
    41: ("[CH:1]=O>>[C:1]O", "logp"),
    42: ("[C:1]#[C:2]>>[C:1](Br)=[C:2]Br", "molecular_formula"),
    43: ("[C:1](=O)[OH]>>[C:1](=O)Cl", "molecular_weight"),
    44: ("[cH:1]>>[c:1]C", "tpsa"),
    46: ("[CX4:1][OH]>>[C:1]Cl", "qed"),
    47: ("[N;H1,H2;!$(N[C,S]=O):1]>>[N:1]C(=O)C", "logp"),
    49: ("[nH0;+0:1]>>[n+:1][O-]", "tpsa"),
}
COMPUTE = {
    "molecular_formula": RD.CalcMolFormula,
    "logp": D.MolLogP,
    "molecular_weight": D.MolWt,
    "mol_mr": D.MolMR,
    "qed": D.qed,
    "tpsa": D.TPSA,
    "total_charge": Chem.GetFormalCharge,
}


def ring_openings(s, heterocycle):
    m = mol(s)
    rings = m.GetRingInfo().BondRings()
    products = {}
    for bonds in rings:
        endpoints = [
            (m.GetBondWithIdx(b).GetBeginAtomIdx(), m.GetBondWithIdx(b).GetEndAtomIdx()) for b in bonds
        ]
        if heterocycle and all(
            m.GetAtomWithIdx(i).GetAtomicNum() == 6 for pair in endpoints for i in pair
        ):
            continue
        for b, (i, j) in zip(bonds, endpoints):
            if m.GetBondWithIdx(b).GetBondType() != Chem.BondType.SINGLE:
                continue
            edit = Chem.RWMol(m)
            edit.RemoveBond(i, j)
            if not Chem.SanitizeMol(edit, catchErrors=True):
                products[Chem.MolToSmiles(edit)] = [i, j]
    return products


def hydrogenations(m):
    """Formal H2 addition at one non-aromatic double bond, without a selectivity claim."""
    products = set()
    for bond in m.GetBonds():
        if bond.GetIsAromatic() or bond.GetBondType() != Chem.BondType.DOUBLE:
            continue
        product = Chem.Mol(m)
        site = product.GetBondWithIdx(bond.GetIdx())
        site.SetBondType(Chem.BondType.SINGLE)
        site.SetStereo(Chem.BondStereo.STEREONONE)
        for original in (bond.GetBeginAtom(), bond.GetEndAtom()):
            # Count hydrogens before changing the bond, including bracket atoms.
            atom = product.GetAtomWithIdx(original.GetIdx())
            atom.SetNumExplicitHs(original.GetTotalNumHs() + 1)
            atom.SetNoImplicit(True)
        if not Chem.SanitizeMol(product, catchErrors=True):
            Chem.AssignStereochemistry(product, cleanIt=True, force=True)
            products.add(Chem.MolToSmiles(product))
    return products


def allowed(q, s, stage="P0"):
    if q in (10, 48):
        return set(ring_openings(s, q == 48))
    m = mol(s)
    if q == 6 and stage == "P0":
        return hydrogenations(m)
    if q in (5, 14, 40) and not m.HasSubstructMatch(mol("c1ccccc1")):
        return set()
    if q == 31 and not m.HasSubstructMatch(Chem.MolFromSmarts("[c][OH]")):
        return set()
    rule = RULES[q][0]
    products = {p[0] for p in apply_template([s], rule)}
    if q == 40:
        products = {out[0] for first in products for out in apply_template([first], rule)}
    return products - {canon(s)}


def amine_sites(s):
    m = mol(s)
    products = {}
    for (i,) in m.GetSubstructMatches(Chem.MolFromSmarts(RULES[16][0].split(">>")[0])):
        rw = Chem.RWMol(m)
        n = rw.GetAtomWithIdx(i)
        n.SetFormalCharge(1)
        n.SetNumExplicitHs(0)
        for charge, bond in [(0, Chem.BondType.DOUBLE), (-1, Chem.BondType.SINGLE)]:
            atom = Chem.Atom(8)
            atom.SetFormalCharge(charge)
            rw.AddBond(i, rw.AddAtom(atom), bond)
        Chem.SanitizeMol(rw)
        products.setdefault(Chem.MolToSmiles(rw), set()).add(i)
    return products


def edit(key, stage, seed, s):
    q = int(key[3:])
    choices = allowed(q, s, stage)
    if not choices:
        return {"matched": False, "product": None}
    field = "molecular_weight" if q in (10, 48) else RULES[q][1]
    p = min(choices)
    result = {"matched": True, "product": p, field: COMPUTE[field](mol(p))}
    if q in (10, 48):
        result["bond"] = ring_openings(s, q == 48)[p]
    if q in (1, 5, 28, 34, 40, 44) and stage != "P0":
        from .edits import aromatic_sites

        result["sites"] = list(min(aromatic_sites(s, q)[p]))
    if q == 16 and stage != "P0":
        result["site"] = min(amine_sites(s)[p])
    return result
