from itertools import combinations

from rdkit import Chem, DataStructs
from rdkit.Chem import BRICS, rdFingerprintGenerator


def level_function(fragment_smiles_list, target_smiles):
    """Rank valid one-step BRICS joins by Morgan (r=2) Tanimoto similarity."""
    target = Chem.MolFromSmiles(target_smiles)
    if target is None:
        return None
    fragments = [Chem.MolFromSmiles(s) for s in fragment_smiles_list]
    fp = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    query = fp.GetFingerprint(target)
    scores = {}
    for left, right in combinations((f for f in fragments if f is not None), 2):
        for product in BRICS.BRICSBuild([right], seeds=[left], maxDepth=0,
                                        scrambleReagents=False, onlyCompleteMols=True):
            if Chem.SanitizeMol(product, catchErrors=True):
                continue
            smiles = Chem.MolToSmiles(product)
            scores[smiles] = DataStructs.TanimotoSimilarity(query, fp.GetFingerprint(product))
    return min(scores, key=lambda s: (-scores[s], s), default=None)
