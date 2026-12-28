"""Read sparse RDKit fingerprints without materializing the index space."""

WORKER = r"""
from rdkit import DataStructs as _ds
_counts = (_ds.IntSparseIntVect, _ds.UIntSparseIntVect, _ds.LongSparseIntVect, _ds.ULongSparseIntVect)
def sparse_fp(x):
    if isinstance(x, _counts):
        n = x.GetLength()
        return dict(__rdkit_fp__=type(x).__name__, length=n if n < 2**53 else str(n),
                    counts={str(i): int(v) for i,v in x.GetNonzeroElements().items()})
    if isinstance(x, (_ds.SparseBitVect, _ds.ExplicitBitVect)) and x.GetNumBits()>55000:
        return dict(__rdkit_fp__=type(x).__name__, length=x.GetNumBits(), on_bits=list(x.GetOnBits()))
"""


def check(task, stage, args, value):
    """Independent same-encoding check, separate from the sealed bit-vector reference."""
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdChemReactions as rx, rdFingerprintGenerator as fg, rdMolDescriptors as rd

    if not isinstance(value, dict):
        return
    v = value.get("value", value)
    if not isinstance(v, dict) or "__rdkit_fp__" not in v:
        return
    length = v["length"]
    with rdBase.BlockLogs():
        if task == "L3Q53":
            reaction = rx.ReactionFromSmarts(args[0], useSmiles=True)
            # The zero-argument default and an explicit parameter object have
            # different effective weights in the pinned RDKit version.
            for weight, params in ((10, ()), (1, (rx.ReactionFingerprintParams(),))):
                fp = rx.CreateDifferenceFingerprintForReaction(reaction, *params)
                if same(fp, v):
                    return f'Reaction difference · Products minus reactants · Weight {weight}'
            return
        if stage != "P0":
            return
        m = Chem.MolFromSmiles(args[0])
        if task in ("L2Q4", "L2Q5"):
            radius = 2 if task == "L2Q4" else 3
            fp = rd.GetMorganFingerprint(m, radius)
            method = f'Morgan · Radius {radius}'
        elif task == "L2Q53":
            fp = rd.GetAtomPairFingerprint(m)
            method = "Atom Pair"
            if "on_bits" in v:
                if length == fp.GetLength() and sorted(fp.GetNonzeroElements()) == v["on_bits"]:
                    return method + ' · Sparse bits'
                return
            if length == 2048:
                fp = rd.GetHashedAtomPairFingerprint(m, nBits=2048)
        elif task == "L2Q54":
            method = "Topological Torsion"
            if length == 2048:
                fp = rd.GetHashedTopologicalTorsionFingerprint(m, nBits=2048)
            elif v["__rdkit_fp__"] == "ULongSparseIntVect":
                fp = fg.GetTopologicalTorsionGenerator().GetSparseCountFingerprint(m)
            else:
                fp = rd.GetTopologicalTorsionFingerprint(m)
        else:
            return
        if same(fp, v):
            return method + (' · Hashed counts' if length == 2048 else ' · Sparse counts')


def same(fp, value):
    return fp.GetLength() == value["length"] and {
        str(i): n for i, n in fp.GetNonzeroElements().items()
    } == value.get("counts")
