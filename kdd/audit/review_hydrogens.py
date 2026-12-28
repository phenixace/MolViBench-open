"""Non-destructive structure views for the blind reviewer. No candidate imports."""

from collections import Counter
from functools import lru_cache

from rdkit import Chem, rdBase


@lru_cache(maxsize=8192)
def canonical(s):
    if type(s) is not str or not 0 < len(s) <= 4096 or any(c.isspace() for c in s) or ">" in s:
        raise ValueError("Expected a single complete SMILES")
    parser = Chem.SmilesParserParams()
    parser.parseName = parser.allowCXSMILES = parser.removeHs = False
    with rdBase.BlockLogs():
        m = Chem.MolFromSmiles(s, parser)
        if m is None or not m.GetNumAtoms():
            raise ValueError("Invalid SMILES")
        params = Chem.RemoveHsParameters()
        params.removeMapped = params.removeIsotopes = params.removeHydrides = False
        params.removeOnlyHNeighbors = params.removeDegreeZero = False
        params.removeHigherDegrees = params.removeDummyNeighbors = False
        if any(a.GetAtomicNum() == 1 and a.GetFormalCharge() for a in m.GetAtoms()):
            # Keep the entire graph if a proton or hydride participates.
            return Chem.MolToSmiles(m, isomericSmiles=True)
        m = Chem.RemoveHs(m, params)
        return Chem.MolToSmiles(m, isomericSmiles=True)


def normalize(x):
    if isinstance(x, str):
        if "[H]" in x and ">" not in x and "*" not in x:
            try:
                return canonical(x)
            except (ValueError, RuntimeError, OverflowError):
                pass
    elif isinstance(x, list):
        return [normalize(y) for y in x]
    elif isinstance(x, dict):
        return {k: v if any(w in k.lower() for w in ("smarts", "template", "query", "pattern", "molblock"))
                else normalize(v) for k, v in x.items()}
    return x


def flat(x):
    if isinstance(x, str):
        x = [x]
    if isinstance(x, list) and x and all(isinstance(s, str) for s in x):
        try:
            return [canonical(s) for s in x]
        except (ValueError, RuntimeError, OverflowError):
            pass
    return []


def annotate(k, rec, card):
    # Do not normalize a required explicit-H decomposition or a SMILES spelling task.
    if k in {"L1Q65", "L2Q44"}:
        return
    for n, row in enumerate(rec["rows"]):
        value = row.get("value")
        if "[H]" not in str(value):
            continue
        compact = normalize(value)
        if compact == value:
            continue
        args, ref = (card["examples"][n] if n < len(card["examples"]) else
                     ((rec.get("inputs") or [[]] * len(rec["rows"]))[n], None))
        info = dict(value=compact)
        pred = flat(compact)
        if pred:
            if isinstance(ref, dict):
                ref = ref.get("product")
            if (target := flat(ref)) and rec.get("binding", {}).get("comparable", True):
                info.update(reference=target, same=Counter(pred) == Counter(target))
            if len(args) == 1 and isinstance(args[0], str) and (source := flat(args[0])):
                info.update(input=source[0], unchanged=pred.count(source[0]), total=len(pred))
        row["normal_h"] = info
