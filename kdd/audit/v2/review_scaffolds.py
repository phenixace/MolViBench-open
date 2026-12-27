"""Compare L3Q71 partitions by membership, independent of serialization and order."""

from collections import Counter
from functools import lru_cache
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
from audit.v2.review_hydrogens import canonical


@lru_cache(maxsize=4096)
def scaffold(smiles):
    return MurckoScaffoldSmiles(smiles=smiles)


def partition(strings, result):
    # These fixtures have no duplicate molecules. Never infer a unique original
    # index for a molecule if several input rows share its canonical SMILES.
    if result is None:
        return {"error": 'Empty'}
    pairs = []
    if isinstance(result, dict):
        for suffix in ("_indices", "_idx", "", "_smiles", "_mols"):
            a, b = "train" + suffix, "test" + suffix
            if a in result and b in result:
                pairs.append((result[a], result[b]))
    elif isinstance(result, list) and len(result) == 2:
        pairs.append(result)
    if not pairs:
        return {"error": 'Unrecognized split format'}
    indexed = False
    observed = []
    for train, test in pairs:
        if not (isinstance(train, list) and isinstance(test, list)):
            return {"error": 'Check the split format. Expected a list.'}
        if not train or not test:
            return {"error": f'Train {len(train)} · Test {len(test)}, one set is empty'}
        if all(type(v) is int for v in train + test):
            indexed = True
        elif all(isinstance(v, str) for v in train + test):
            lookup = {canonical(s): j for j, s in enumerate(strings)}
            if len(lookup) != len(strings):
                return {"error": 'Duplicate molecules require original indices'}
            try:
                train = [lookup[canonical(s)] for s in train]
                test = [lookup[canonical(s)] for s in test]
            except (ValueError, KeyError, RuntimeError):
                return {"error": 'Some molecules cannot be mapped to the inputs'}
        else:
            return {"error": 'Check split element types'}
        if sorted(train + test) != list(range(len(strings))):
            return {"error": 'Duplicates, omissions or indices out of bounds'}
        observed.append((sorted(train), sorted(test)))
    if any(x != observed[0] for x in observed[1:]):
        return {"error": 'Conflicting splits across output fields'}
    train, test = observed[0]
    def groups(indices):
        return Counter(scaffold(strings[j]) for j in indices)
    left, right = groups(train), groups(test)
    return dict(train=train, test=test, indexed=indexed, left=left, right=right,
                overlap=sorted(left.keys() & right.keys()))


def closest_test(counts):
    sizes = {0}
    for n in counts:
        sizes |= {s + n for s in sizes}
    total = max(sizes)
    if len(sizes) <= 2:
        return []
    delta = min(abs(s * 5 - total) for s in sizes if 0 < s < total)
    return sorted(s for s in sizes if 0 < s < total and abs(s * 5 - total) == delta)


def summarize(card, rec, raw):
    inputs = [a[0] for a, _ in card["examples"]]
    if len(inputs) != 2 or raw["seeds"] != [42,43,42,43,42,43,44,45,46,47,42]:
        raise ValueError("Unexpected L3Q71 trial order")
    runs = [partition(s, r.get("value")) for s, r in
            zip(inputs * 2 + [raw["control"]] * 7, raw["rows"], strict=True)]
    original = [partition(s, r.get("value")) for s, r in zip(inputs, rec["rows"], strict=True)]
    extra = runs[4:]
    results = dict(keyword=raw["arg"], original=original, explicit=runs[:2],
                   closest=[closest_test(Counter(map(scaffold, ss)).values()) for ss in inputs],
                   seeds=raw["seeds"][:2],
                   repeats=[runs[i] == runs[i+2] and "error" not in runs[i] for i in range(2)],
                   control_repeat=extra[0] == extra[-1] and "error" not in extra[0],
                   distinct=len({tuple(x["test"]) for x in extra[:-1] if "test" in x}),
                   control_overlap=sum(bool(x.get("overlap")) for x in extra[:-1]),
                   control_error=sum("error" in x for x in extra[:-1]))
    if raw.get("shape") == "mollist":
        error = (raw["rows"][0].get("cause") or {}).get("error")
        if error:
            results["mol_error"] = error["type"] + " · " + error["message"]
    return results
