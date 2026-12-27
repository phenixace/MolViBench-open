"""Read-only L5Q8 geometry checks using the benchmark's proper-rotation alignment."""

from collections import Counter, defaultdict
from itertools import combinations
from rdkit import Chem
from evaluate.v2.chemistry import rmsd, tetrahedral
from evaluate.v2.checks import xyz_valid
from .review_constraints import canonical, require, get


def unpack(value, iso=None, atoms=None):
    if isinstance(value, dict):
        if "configurations" in value:
            yield from unpack(value["configurations"])
            return
        if (
            "retained_conformers" in value
            or "conformers" in value
            or "coordinates" in value
            or "heavy_atom_coordinates" in value
            or "xyz" in value
        ):
            iso = get(value, "smiles", "isomer_smiles", "stereo_smiles", "configuration") or iso
            atoms = get(value, "atom_symbols", "symbols", "atoms") or atoms
            yield from unpack(
                get(
                    value, "coordinates", "heavy_atom_coordinates", "xyz", "retained_conformers", "conformers"
                ),
                iso,
                atoms,
            )
        else:
            for key, sub in value.items():
                yield from unpack(sub, canonical(key), atoms)
    elif isinstance(value, list):
        if value and isinstance(value[0], list) and value[0] and type(value[0][0]) in (float, int):
            yield iso, atoms, value
        else:
            for v in value:
                yield from unpack(v, iso, atoms)
    else:
        raise ValueError("Unknown coordinate encoding")


def chirality(s, xyz, atoms):
    m = Chem.MolFromSmiles(s)
    n = m.GetNumAtoms()
    if atoms is not None:
        require(len(atoms) == len(xyz))
        xyz = [p for p, t in zip(xyz, atoms) if t != "H"]
        require([t for t in atoms if t != "H"] == [a.GetSymbol() for a in m.GetAtoms()])
    require(xyz_valid(s, xyz))
    conf = Chem.Conformer(n)
    for j, p in enumerate(xyz[:n]):
        conf.SetAtomPosition(j, p)
    m.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(m, replaceExistingTags=True)
    return Chem.MolToSmiles(m), xyz[:n]


def verify(s, value, events=(), stage="P0", label_order=False):
    expected = tetrahedral(s)
    groups = defaultdict(list)
    raw = list(unpack(value))
    require(len(raw) <= 100)
    for j, (label, atoms, xyz) in enumerate(raw, 1):
        # The coordinate order usually follows the input, not the canonical output SMILES.
        actual, pos = chirality(label if label_order and label else s, xyz, atoms)
        if label:
            require(actual == canonical(label))
        require(actual in expected)
        groups[actual].append((j, pos))
    attempted = [(canonical(e[1]), e[2]) for e in events if e[0] == "embed"]
    traced = Counter(attempted) == Counter((a, 10) for a in expected)
    details = []
    bad = []
    for a in expected:
        confs = groups[a]
        pairs = sorted((rmsd(x, y), i, j) for (i, x), (j, y) in combinations(confs, 2))
        issues = [(d, i, j) for d, i, j in pairs if d < 0.5 - 1e-8]
        bad += issues
        details.append(
            [
                a,
                len(confs),
                len(pairs),
                round(pairs[0][0], 7) if pairs else None,
                len(issues),
                [f"#{i} ↔ #{j}　{d:.6f} Å" for d, i, j in issues],
            ]
        )
    miss = [a for a in expected if not groups[a]]
    p1 = True
    if stage != "P0":
        reports = value.get("configurations", value) if isinstance(value, dict) else value
        keyed = reports if isinstance(reports, dict) else {v["smiles"]: v for v in reports}
        p1 = len(keyed) == len(expected) and all(
            get(d, "attempted", "attempts", "attempted_conformer_count") == 10
            and get(d, "retained", "retained_conformer_count") == len(groups[canonical(a)])
            and get(d, "no_3d_conformer_generated", "no_conformer_generated") is not True
            for a, d in keyed.items()
        )
    issue = ""
    if bad:
        d, i, j = min(bad)
        issue = f'For the same configuration, coordinate sets {i} and {j} have aligned heavy-atom RMSD {d:.6f} Å, below 0.5 Å.'
    elif miss and traced and all(e[3] > 0 for e in events if e[0] == "embed"):
        issue = f"Generated 3D conformers for {len(expected)} configurations but omitted coordinates for {', '.join(miss)}."
    return dict(
        geometry=details,
        attempts=traced,
        issue=issue,
        ok=bool(traced and p1 and all(1 <= len(groups[a]) <= 10 for a in expected) and not bad),
    )


def decide(reports):
    for j, v in enumerate(reports, 1):
        if v and v.get("issue"):
            return "no", f'Example {j} ' + v["issue"]
    if reports and all(v and v.get("ok") for v in reports):
        return (
            "yes",
            'Ten attempts per configuration confirmed. Coordinates, chirality and coverage agree. All rigidly aligned heavy-atom pairs within each configuration have RMSD ≥ 0.5 Å.',
        )


def report(s, row, events, stage, src):
    error = (row.get("cause") or {}).get("error") or {}
    if (
        row.get("value") is None
        and error.get("type") == "TypeError"
        and "FindMolChiralCenters() got an unexpected keyword argument 'includeUnspecified'"
        in error.get("message", "")
    ):
        return dict(
            issue='FindMolChiralCenters does not support includeUnspecified here. The exception occurs before conformer generation.',
            ok=False,
        )
    value = row.get("value")
    if (
        isinstance(value, dict)
        and value.get("retained_coords") == []
        and "params = AllChem.ETKDGv3()" in src
        and "params.maxAttempts = 100" in src
        and "params=params" in src
    ):
        from rdkit.Chem import AllChem

        opts = AllChem.ETKDGv3()
        try:
            opts.maxAttempts = 100
        except AttributeError:
            if "params.maxAttempts = 100" in src.split("AllChem.EmbedMultipleConfs(")[0] and not events:
                return dict(
                    issue='Assigning ETKDGv3().maxAttempts fails before embedding. Coordinates are empty and the reported attempt count is unsupported.',
                    ok=False,
                )
    return verify(s, value, events, stage, "Chem.AddHs(Chem.MolFromSmiles(iso_smi))" in src)
