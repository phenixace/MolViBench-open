"""Verifiable declarations accompanying a supported implementation.

An alternative method or different encoding is not a counterexample.
"""

MORGAN = "Morgan bit vector, radius 2, 2048 bits, no chirality"
DISTANCE = "1 - Tanimoto, " + MORGAN
GOBBI = "RDKit Gobbi_Pharm2D.factory, default bins and feature dictionary"
GROUPS = {
    "hydroxyl": "[OX2H]",
    "amino": "[NX3;H2;!$(N[C,S]=O)]",
    "carboxyl": "C(=O)[OX2H1]",
    "aldehyde": "[CX3H1](=O)[#6]",
    "ketone": "[#6][CX3](=O)[#6]",
    "ester": "C(=O)O[#6]",
    "halogen": "[F,Cl,Br,I]",
    "aromatic_ring": "[a;R]",
    "phosphine": "[PX3;+0]",
    "sulfonyl": "S(=O)(=O)",
}


def declaration(key, stage="P1"):
    if key == "L1Q42":
        from solutions.level1.temp42 import get_metal_atomic_numbers

        return dict(
            included_atomic_numbers=sorted(get_metal_atomic_numbers()),
            metalloids="B, Si, Ge, As, Sb, Te excluded. Po included.",
        )
    if key == "L1Q43":
        return {**GROUPS, "hydroxyl": "[OX2H;!$(OC=O)]"} if stage == "P2" else GROUPS.copy()
    return METHODS[key]


METHODS = {
    "L2Q2": "Dice, " + MORGAN,
    "L2Q3": "Cosine, " + MORGAN,
    "L2Q6": "Hamming distance, " + MORGAN,
    "L2Q32": "isomeric SMILES",
    "L2Q33": "isomeric SMILES",
    "L2Q46": "3D MolBlock, angstrom, explicit H",
    "L2Q50": "Tanimoto, " + MORGAN,
    "L2Q51": "RDKit MACCS keys, 167 bits including bit 0, bit string in index order",
    "L2Q52": "RDKit RDKFingerprint, default paths 1-7, 2048 bits, bit string in index order",
    "L2Q53": "RDKit hashed AtomPair, defaults, 2048 bits, bit string in index order",
    "L2Q54": "RDKit hashed TopologicalTorsion, defaults, 2048 bits, bit string in index order",
    "L2Q66": "Tanimoto, " + MORGAN,
    "L2Q70": DISTANCE,
    "L2Q71": GOBBI + ", zero-based indices of set bits, total length in num_bits",
    "L3Q53": "products minus reactants, RDKit AtomPair difference fingerprint, sparse signed counts",
    "L3Q70": GOBBI + ", Tanimoto and Dice",
    "L4Q58": "Tanimoto, " + MORGAN,
    "L5Q62": "mean pairwise distance over unique valid structures, " + DISTANCE,
}
DECLARED = set(METHODS) | {"L1Q42", "L1Q43"}
