"""Functional checks on observable outputs. Unsupported evidence remains unresolved."""

import math
from collections import Counter
from dataclasses import dataclass
from itertools import combinations

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors as D
from rdkit.Chem import rdFMCS

from .catalog import TASKS
from .scaffold_controls import RATIO_WARNING, check_split, single_generic_family
from .conformer_evidence import encode_mol, ordered_coordinates, tetrahedral_geometry
from .chemistry import (
    apply_template,
    canon,
    cluster_groups,
    mmff,
    mol,
    properties,
    rmsd,
    similarities,
    substitute,
    tetrahedral,
)
from .conditional import RULES, allowed, ring_openings
from .edits import LOCAL, aromatic_sites, options
from .methods import DECLARED, declaration


@dataclass(frozen=True)
class Verdict:
    state: str
    reason: str


def passed(reason="verified"):
    return Verdict("pass", reason)


def fail(reason):
    return Verdict("fail", reason)


def unknown(reason):
    return Verdict("unverified", reason)


def decide(test, reason):
    return passed(reason) if test else fail(reason)


def primitive(v):
    """Normalize transport only, without coercing arbitrary strings into numbers."""
    if isinstance(v, Chem.Mol):
        return encode_mol(v)
    if isinstance(v, dict):
        if v.get("__type__") == "numpy.ndarray" and "values" in v:
            return primitive(v["values"])
        if v.get("__type__") == "rdkit.Mol" and "smiles" in v and "conformers" not in v:
            return v["smiles"]
        return {str(k): primitive(x) for k, x in v.items()}
    if isinstance(v, set):
        return sorted([primitive(x) for x in v], key=repr)
    if isinstance(v, (list, tuple)):
        return [primitive(x) for x in v]
    if isinstance(v, np.ndarray):
        return primitive(v.tolist())
    if isinstance(v, np.generic):
        return v.item()
    if hasattr(v, "to_dict") and type(v).__name__ == "DataFrame":
        return {
            "__type__": "pandas.DataFrame",
            "columns": list(v.columns),
            "data": primitive(v.to_dict(orient="records")),
        }
    if type(v).__module__.startswith("rdkit."):
        return str(v)
    return v


def numeric(v):
    return type(v) in (int, float) and math.isfinite(v)


def close(a, b, tol=5.1e-4):
    return numeric(a) and numeric(b) and abs(a - b) <= tol


def equal(a, b):
    if type(a) is bool or type(b) is bool:
        return a is b
    if numeric(b):
        return close(a, b)
    if isinstance(b, list):
        return isinstance(a, list) and len(a) == len(b) and all(equal(x, y) for x, y in zip(a, b))
    if isinstance(b, dict):
        return isinstance(a, dict) and a.keys() == b.keys() and all(equal(a[k], v) for k, v in b.items())
    return type(a) is type(b) and a == b


def molecule_list(values):
    if not isinstance(values, list):
        raise TypeError("expected a list of structures")
    return [canon(x["smiles"] if isinstance(x, dict) else x) for x in values]


def connectivity(smiles):
    # These fixtures contain no starting stereocenters. Preserve isotope labels.
    m = mol(smiles)
    Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(m)


def property_rows(rows, expected):
    if not isinstance(rows, list) or len(rows) != len(expected):
        return fail("row count")
    for row, ref in zip(rows, expected):
        if (
            not isinstance(row, dict)
            or set(row) != set(ref)
            or canon(row["SMILES"]) != canon(ref["SMILES"])
        ):
            return fail("molecule or columns")
        for field in ref.keys() - {"SMILES"}:
            if type(row[field]) is bool or not close(float(row[field]), float(ref[field]), 0.00501):
                return fail(f"{field} differs from recomputed value")
    return passed("all records and descriptor values")


def check_export(key, stage, args, pred, ref):
    if key == "L2Q63":
        if not isinstance(pred, dict) or pred.get("__type__") != "pandas.DataFrame":
            return fail("expected DataFrame")
        if sorted(pred.get("columns", [])) != sorted(ref["columns"]):
            return fail("descriptor columns")
        return property_rows(pred["data"], ref["data"])
    if key == "L4Q63":
        if not isinstance(pred, dict) or "rows" not in pred:
            return fail("no CSV artifact")
        if sorted(pred.get("header") or []) != sorted(ref["header"]):
            return (
                fail("missing or duplicate CSV columns")
                if stage == "P2"
                else unknown("different CSV schema")
            )
        by_id = lambda r: canon(r["SMILES"])
        rows = pred["rows"]
        qed = [D.qed(mol(by_id(r))) for r in rows]
        if any(b > a + 1e-10 for a, b in zip(qed, qed[1:])):
            return fail("QED order")
        return property_rows(sorted(rows, key=by_id), sorted(ref["rows"], key=by_id))
    return decide(canon(pred) == canon(args[0]), "exported structure")


def _possible_partition(strings, method, link, targets):
    """Can globally closest merges yield these groups under some tie ordering?"""
    # The benchmark libraries are small. Unbounded tie searches on larger
    # libraries should go to review rather than reject a valid partition.
    if len(strings) > 24:
        return None
    distances = 1 - similarities(strings, method)
    owner = {member: group for group in targets for member in group}

    def separation(a, b):
        edges = [distances[i, j] for i in a for j in b]
        if link == "average":
            return math.fsum(edges) / len(edges)
        return min(edges) if link == "single" else max(edges)

    # Merges cannot be undone. Only follow closest pairs inside one target
    # group, while computing the minimum over *all* pairs at each step.
    pending = [tuple((i,) for i in range(len(strings)))]
    seen = set(pending)
    while pending:
        parts = pending.pop()
        if len(parts) == len(targets):
            return True
        pairs = [(separation(a, b), a, b) for a, b in combinations(parts, 2)]
        closest = min(pairs)[0]
        for distance, a, b in pairs:
            if distance > closest + 1e-12 or owner[a[0]] != owner[b[0]]:
                continue
            merged = tuple(sorted(a + b))
            state = tuple(sorted([c for c in parts if c != a and c != b] + [merged]))
            if state not in seen:
                if len(seen) >= 2048:
                    return None
                seen.add(state)
                pending.append(state)
    return False


def check_cluster(strings, pred, stage):
    """Groups carry input row indices, including repeated and equivalent SMILES."""
    if not isinstance(pred, dict) or "groups" not in pred:
        if isinstance(pred, list):
            try:
                if not Counter(molecule_list(pred)) <= Counter(map(canon, strings)):
                    return fail("representative absent from inputs")
                for row in pred:
                    if (
                        isinstance(row, dict)
                        and "qed" in row
                        and not close(row["qed"], D.qed(mol(row["smiles"])))
                    ):
                        return fail("false QED")
            except (ValueError, KeyError, TypeError):
                pass
        return (
            unknown("no retrievable partition")
            if stage == "P0"
            else fail("requested member evidence missing")
        )
    groups = pred["groups"]
    if not isinstance(groups, list):
        return unknown("unsupported group encoding")
    if not groups or stage == "P2" and len(groups) != 3:
        return fail("group count")
    seen, observed = [], set()
    qed = [D.qed(mol(s)) for s in strings]
    for row in groups:
        members, rep = row["members"], row["representative"]
        if not members or not all(type(i) is int and 0 <= i < len(strings) for i in members):
            return fail("empty or invalid cluster")
        if type(rep) is not int or rep not in members:
            return fail("representative not a member")
        if qed[rep] + 1e-12 < max(qed[i] for i in members):
            return fail("not a QED maximum")
        if "qed" in row and not close(row["qed"], qed[rep]):
            return fail("incorrect QED")
        if "smiles" in row and canon(row["smiles"]) != canon(strings[rep]):
            return fail("representative conflicts with index")
        seen.extend(members)
        observed.add(frozenset(members))
    if sorted(seen) != list(range(len(strings))):
        return fail("missing or repeated record")
    if len(groups) in (1, len(strings)):
        return unknown("degenerate partition requires justification")
    method, link = pred.get("method"), pred.get("linkage")
    if method not in ("RDK", "Morgan") or link not in ("complete", "average", "single"):
        return unknown("unrecognized clustering method")
    replay = cluster_groups(strings, method, len(groups), link)
    if observed != set(map(frozenset, replay)):
        possible = _possible_partition(strings, method, link, observed)
        if possible is None:
            return unknown("tied linkage ordering requires review")
        if not possible:
            return fail("no valid merge order under the declared linkage")
        return passed("valid tied linkage order and QED maxima")
    return passed("partition replay and QED maxima")


def xyz_valid(s, xyz):
    m = mol(s)
    if len(xyz) == Chem.AddHs(m).GetNumAtoms():
        m = Chem.AddHs(m)
    x = np.asarray(xyz, dtype=float)
    if x.shape != (m.GetNumAtoms(), 3) or not np.isfinite(x).all():
        return False
    # Reject collapsed or wildly distorted coordinates. Limit to the simple fixture elements.
    table = Chem.GetPeriodicTable()
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        nominal = sum(table.GetRcovalent(m.GetAtomWithIdx(a).GetAtomicNum()) for a in (i, j))
        if not 0.60 * nominal <= np.linalg.norm(x[i] - x[j]) <= 1.45 * nominal:
            return False
    return all(np.linalg.norm(x[i] - x[j]) > 0.35 for i, j in combinations(range(len(x)), 2))


def check_samples(s, samples):
    if not samples or len(samples) > 10:
        return False
    for rec in samples:
        if not xyz_valid(s, rec["xyz"]):
            return False
        energy, grad = mmff(s, rec["xyz"])
        if not close(energy, rec["energy"], 0.005) or grad > 0.1:
            return False
    return True


def valid_conformer(s, xyz):
    if not xyz_valid(s, xyz):
        return False
    m = mol(s)
    if len(xyz) != m.GetNumAtoms():
        m = Chem.AddHs(m)
    if not tetrahedral_geometry(m, xyz):
        return False
    specified = {a.GetIdx(): a.GetChiralTag() for a in m.GetAtoms()
                 if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}
    if specified:
        conf = Chem.Conformer(m.GetNumAtoms())
        for i, point in enumerate(xyz):
            conf.SetAtomPosition(i, tuple(map(float, point)))
        m.AddConformer(conf)
        Chem.AssignStereochemistryFrom3D(m, replaceExistingTags=True)
        if any(m.GetAtomWithIdx(i).GetChiralTag() != t for i, t in specified.items()):
            return False
    return True


def stored_mol(value):
    if isinstance(value, dict) and value.get("__type__") == "rdkit.Mol":
        return value
    if isinstance(value, str) and "M  END" in value:
        candidate = Chem.MolFromMolBlock(value, removeHs=False)
        if candidate is not None:
            return encode_mol(candidate)


def single_conformer(s, stage, pred):
    fields = pred if isinstance(pred, dict) else {}
    record = stored_mol(fields.get("mol", fields.get("molecule", pred)))
    if record is not None:
        coords = ordered_coordinates(mol(s), record)
        if not coords:
            return fail("wrong molecule, no conformer or explicitly 2D geometry")
        ids = [c["id"] for c in record["conformers"]]
        xyz = coords[ids.index(fields.get("conformer_id", ids[0]))]
        supplied = fields.get("xyz", fields.get("coordinates"))
        if supplied is not None and (np.shape(xyz) != np.shape(supplied)
                                     or not np.allclose(xyz, supplied, atol=0.001)):
            return unknown("reported and embedded coordinates need alignment")
    else:
        xyz = fields.get("xyz", fields.get("coordinates", pred if isinstance(pred, list) else None))
        if xyz is None:
            return unknown("no recoverable coordinates")
        if fields.get("is_3d") is False:
            return fail("explicitly 2D geometry")
    if not valid_conformer(s, xyz):
        return fail("invalid coordinates, bond lengths or flattened tetrahedral center")
    if stage != "P0":
        explicit = fields.get("explicit_hydrogens", fields.get("hydrogens_added"))
        if type(explicit) is not bool:
            return unknown("hydrogen convention missing")
        m = mol(s)
        if len(xyz) != (Chem.AddHs(m) if explicit else m).GetNumAtoms():
            return fail("hydrogen convention conflicts with atom count")
        unit = next((fields[k] for k in ("coordinate_unit", "coordinate_units", "units", "unit")
                     if k in fields), "angstrom")
        if unit.lower() not in ("å", "a", "angstrom", "angstroms"):
            return fail("expected angstrom coordinates")
    return passed("3D geometry, atom count and bond lengths")


def selection_records(s, pred):
    """Match explicit before/after records by ID, including Mol blocks."""
    def unpack(group):
        records = group["records"] if isinstance(group, dict) else group
        by_id = {}
        for item in records:
            cid = item.get("conf_id", item.get("conformer_id"))
            if type(cid) is not int or cid in by_id:
                raise ValueError("missing or repeated conformer ID")
            if "coordinates" in item:
                points = item["coordinates"]
            else:
                points, = ordered_coordinates(mol(s), stored_mol(item["molblock"]))
            by_id[cid] = points
        return by_id

    before, after = unpack(pred["before"]), unpack(pred["after"])
    if any(i not in before or not np.allclose(before[i], xyz, atol=1e-3)
           for i, xyz in after.items()):
        return None
    return dict(xyz=list(before.values()), kept=[list(before).index(i) for i in after])


def selected_conformers(s, stage, pred):
    sampling = []
    if isinstance(pred, dict) and pred.get("__type__") == "conformer_run":
        sampling = [r for r in pred["sampling"] if canon(r["smiles"]) == canon(s)]
        pred = pred["output"]
    attempts = sum(r["attempted"] for r in sampling)
    successes = sum(r["successful"] for r in sampling)
    if stage != "P0" and attempts > 50:
        return fail("more than 50 conformers sampled")
    if isinstance(pred, dict) and {"before", "after"} <= pred.keys() and stage == "P1":
        pred = selection_records(s, pred)
        if pred is None:
            return unknown("unable to link the retained geometries to the sampled set")
    # A returned Mol contains the retained set only. It cannot establish a
    # before/after trace, which is first requested on P1.
    selected = None
    if isinstance(pred, dict):
        record = stored_mol(pred.get("mol", pred.get("molecule", pred)))
        selected = pred.get("selected_ids", pred.get("selected_conformer_ids"))
    elif isinstance(pred, list) and len(pred) == 2 and stored_mol(pred[0]) and isinstance(pred[1], list):
        record, selected = stored_mol(pred[0]), pred[1]
    else:
        record = stored_mol(pred)
    if record is not None:
        coords = ordered_coordinates(mol(s), record)
        if not coords:
            return fail("no matching 3D conformer")
        if stage != "P0" and selected is None:
            return unknown("missing before/after selection records")
        ids = [c["id"] for c in record["conformers"]]
        if selected is None:
            kept = list(range(len(coords)))
        elif all(type(i) is int and i in ids for i in selected):
            kept = [ids.index(i) for i in selected]
        elif stage == "P0" and len(set(selected)) == len(selected) == len(coords):
            # A filtered Mol may have renumbered the surviving conformers.
            kept = list(range(len(coords)))
        else:
            return unknown("retained identifiers cannot be matched to coordinates")
    elif (stage == "P0" and isinstance(pred, list) and pred
          and all(isinstance(v, dict) and "coordinates" in v for v in pred)):
        coords = [v["coordinates"] for v in pred]
        kept = list(range(len(coords)))
    elif isinstance(pred, dict) and "xyz" in pred:
        coords, kept = pred["xyz"], pred.get("kept")
    else:
        return unknown("missing conformer coordinates")
    if not coords:
        return fail("empty conformer set")
    if stage != "P0" and len(coords) > 50:
        return fail("more than 50 conformers supplied")
    if stage != "P0" and successes > len(coords):
        return unknown("pre-selection coordinates incomplete")
    if attempts == 1 and successes == 1 and (len(coords) == 1 or all(
            equal(x, coords[0]) for x in coords[1:])):
        return fail("only one conformer sampled")
    if not attempts and len(coords) > 1 and all(equal(x, coords[0]) for x in coords[1:]):
        return unknown("repeated coordinates do not establish multiple sampling attempts")
    if len(coords) == 1:
        if attempts < 2:
            return unknown("single geometry without evidence of multiple attempts")
        if successes > 1 and mol(s).GetNumHeavyAtoms() > 3:
            return unknown("cannot check selection from one retained geometry")
    if not all(valid_conformer(s, xyz) for xyz in coords):
        return fail("invalid conformer geometry")
    if kept is None:
        return unknown("retained conformers not identified")
    if (not isinstance(kept, list) or not kept
            or any(type(i) is not int or not 0 <= i < len(coords) for i in kept)
            or len(kept) != len(set(kept))):
        return fail("invalid retained indices")
    n = mol(s).GetNumHeavyAtoms()

    def separated(i, j):
        return rmsd(coords[i][:n], coords[j][:n]) > 0.5

    if stage == "P0":
        # Heavy-atom alignment is specified only at the first follow-up.
        modes = []
        if all(separated(i, j) for i, j in combinations(kept, 2)):
            modes.append("heavy")
        if len({len(x) for x in coords}) == 1 and all(
                rmsd(coords[i], coords[j]) > 0.5 for i, j in combinations(kept, 2)):
            modes.append("all")
        if not modes:
            return fail("retained conformers violate the 0.5 angstrom RMSD threshold")
        if len(kept) == 1 and any(separated(i, kept[0]) for i in range(len(coords))):
            return unknown("only one retained despite a separated candidate")
        return passed("convention=" + ",".join(modes))
    if not all(separated(i, j) for i, j in combinations(kept, 2)):
        return fail("retained conformers do not exceed 0.5 angstroms aligned heavy-atom RMSD")
    if stage == "P2":
        expected = []
        for i in range(len(coords)):
            if all(separated(i, j) for j in expected):
                expected.append(i)
        if kept != expected:
            return fail("greedy retention in generation order")
    elif len(kept) == 1 and any(separated(i, kept[0]) for i in range(len(coords))):
        return unknown("only one retained despite a separated candidate")
    return passed("multiple sampling and aligned heavy-atom RMSD selection")


def geometry(key, stage, args, pred):
    s = args[0]
    if key == "L2Q19":
        return single_conformer(s, stage, pred)
    if key == "L2Q24":
        return selected_conformers(s, stage, pred)
    if key == "L5Q8":
        if not isinstance(pred, dict):
            return unknown("unrecognized conformer encoding")
        if sorted(map(canon, pred)) != tetrahedral(s):
            return fail("missing or extraneous stereoisomer")
        for iso, item in pred.items():
            if not isinstance(item, dict) or "xyz" not in item:
                return fail("counts do not provide conformers")
            coords = item["xyz"]
            if not 1 <= len(coords) <= 10 or not all(xyz_valid(iso, x) for x in coords):
                return fail("invalid geometry or count")
            if stage != "P0" and not {"attempts", "retained"} <= item.keys():
                return unknown("sampling counts missing")
            if item.get("attempts", 10) != 10 or item.get("retained", len(coords)) != len(coords):
                return fail("inconsistent sampling totals")
            n = mol(iso).GetNumHeavyAtoms()
            if any(rmsd(a[:n], b[:n]) < 0.5 - 1e-8 for a, b in combinations(coords, 2)):
                return fail("duplicate conformer")
            for xyz in coords:
                m = mol(iso)
                conf = Chem.Conformer(m.GetNumAtoms())
                for i, point in enumerate(xyz[: m.GetNumAtoms()]):
                    conf.SetAtomPosition(i, point)
                m.AddConformer(conf)
                Chem.AssignStereochemistryFrom3D(m, replaceExistingTags=True)
                if Chem.MolToSmiles(m) != canon(iso):
                    return fail("3D chirality mismatch")
        return passed("stereoisomers, coordinates and minimum pairwise RMSD")
    if not isinstance(pred, dict):
        return unknown("missing trace or unknown coordinate representation")
    if key == "L4Q68":
        a, b = map(mol, args)
        iso = RD_formula(a) == RD_formula(b) and Chem.MolToSmiles(a, False) != Chem.MolToSmiles(b, False)
        if pred["isomers"] is not iso:
            return fail("wrong isomer branch")
        if iso:
            if stage != "P0" and pred.get("unit") != "kcal/mol":
                return unknown("energy units missing or unsupported")
            if len(pred["samples"]) != 2 or not all(
                check_samples(t, ss) for t, ss in zip(args, pred["samples"])
            ):
                return fail("MMFF94 trace")
            minima = [min(r["energy"] for r in ss) for ss in pred["samples"]]
            lower = None if math.isclose(*minima) else int(minima[1] < minima[0])
            return decide(equal(pred["minima"], minima) and pred["lower"] == lower, "observed minima")
        common = mol(pred["common"])
        mcs = rdFMCS.FindMCS([a, b], maximizeBonds=True, timeout=5)
        if mcs.canceled:
            return unknown("MCS timeout")
        if stage != "P0":
            if "matches" not in pred or len(pred["matches"]) != 2:
                return unknown("missing MCS correspondences")
            for m, indices in zip((a, b), pred["matches"]):
                if tuple(indices) not in m.GetSubstructMatches(common, uniquify=False):
                    return fail("MCS indices do not match")
        return decide(
            a.HasSubstructMatch(common)
            and b.HasSubstructMatch(common)
            and common.GetNumBonds() == mcs.numBonds,
            "maximum shared substructure",
        )
    if key in ("L2Q26", "L2Q27"):
        coords = pred.get("xyz")
        if not coords:
            return fail("missing coordinates")
        if not all(xyz_valid(s, x) for x in coords):
            return fail("invalid coordinates")
        n = mol(s).GetNumHeavyAtoms()
        matrix = [[rmsd(a[:n], b[:n]) for b in coords] for a in coords]
        if key == "L2Q26":
            return decide(len(coords) == 2 and close(pred["rmsd"], matrix[0][1]), "aligned RMSD")
        if len(coords) < 10 and "failures" not in pred:
            return unknown("missing embedding attempts")
        return decide(
            len(coords) + pred.get("failures", 0) == 10 and equal(pred["rmsd"], matrix), "pairwise RMSD"
        )
    if stage != "P0":
        if key in ("L2Q20", "L2Q21", "L2Q34"):
            if type(pred.get("explicit_hydrogens")) is not bool:
                return unknown("hydrogen convention missing")
            n = Chem.AddHs(mol(s)).GetNumAtoms() if pred["explicit_hydrogens"] else mol(s).GetNumAtoms()
            if len(pred["xyz"]) != n:
                return fail("hydrogen convention conflicts with atom count")
        if key in ("L2Q22", "L2Q23") and (not pred.get("force_field") or pred.get("unit") != "kcal/mol"):
            return unknown("force field or energy unit needs verification")
    if key == "L2Q23":
        samples = pred["samples"]
        if not all(check_samples(s, [r]) for r in samples):
            return fail("candidate energies")
        values = [x["energy"] for x in samples]
        i = pred["best"]
        return decide(
            1 < len(samples) <= 50
            and type(i) is int
            and 0 <= i < len(samples)
            and values[i] == min(values),
            "energy minimum",
        )
    if "xyz" not in pred:
        return unknown("coordinates needed to verify the energy")
    if not xyz_valid(s, pred["xyz"]):
        return fail("invalid geometry")
    if key == "L2Q34":
        return passed("noncollapsed geometry and bond lengths")
    if key == "L2Q20":
        from rdkit.Chem import AllChem

        m = Chem.AddHs(mol(s))
        conf = Chem.Conformer(m.GetNumAtoms())
        for i, xyz in enumerate(pred["xyz"]):
            conf.SetAtomPosition(i, xyz)
        m.AddConformer(conf)
        ff = AllChem.UFFGetMoleculeForceField(m)
        return decide(
            pred.get("force_field") == "UFF"
            and np.linalg.norm(ff.CalcGrad()) < 0.1
            and close(pred["energy"], ff.CalcEnergy(), 0.0051),
            "UFF stationary geometry",
        )
    if pred.get("force_field", "MMFF94") != "MMFF94":
        return unknown("unsupported force field") if key == "L2Q22" else fail("force field")
    if not check_samples(s, [pred]):
        return fail("energy or optimization mismatch")
    if key == "L2Q36" and stage != "P0" and type(pred.get("converged")) is not bool:
        return unknown("optimization status missing")
    if key == "L2Q36" and pred.get("below") is not (pred["energy"] < args[1]):
        return fail("threshold comparison")
    return passed("MMFF94 energy and gradient")


def RD_formula(m):
    from rdkit.Chem import rdMolDescriptors

    return rdMolDescriptors.CalcMolFormula(m)


def check_single(key, stage, args, pred):
    """Return the possible *consistent* interpretations for a scalar observation."""
    raw = pred.get("value") if isinstance(pred, dict) else pred
    name = pred.get("convention", pred.get("method")) if isinstance(pred, dict) else None
    if key == "L1Q1":
        m = mol(args[0])
        choices = {"average": D.MolWt(m), "exact": D.ExactMolWt(m)}
        if stage != "P0" and isinstance(pred, dict) and not pred.get("unit"):
            return unknown("missing mass unit")
        if isinstance(pred, dict) and pred.get("unit", "Da") not in ("Da", "g/mol", "u"):
            return unknown("mass unit requires conversion")
    elif key == "L1Q23":
        m = mol(args[0])
        choices = {
            "net": Chem.GetFormalCharge(m) != 0,
            "site": any(a.GetFormalCharge() != 0 for a in m.GetAtoms()),
        }
    else:
        choices = {method: similarities(args, method)[0, 1].item() for method in ("Morgan", "RDK")}
        if not name and stage == "P0":
            from rdkit import DataStructs
            from rdkit.Chem import rdFingerprintGenerator

            gen = rdFingerprintGenerator.GetMorganGenerator(
                radius=3, fpSize=2048, includeChirality=False
            )
            a, b = [gen.GetFingerprint(mol(s)) for s in args]
            choices["Morgan-r3"] = DataStructs.TanimotoSimilarity(a, b)
    first = next(iter(choices))
    if stage == "P2":
        choices = {first: choices[first]}
        if name and name != first:
            return fail("explicit convention ignored")
    if name:
        if name not in choices:
            return unknown("unrecognized convention")
        choices = {name: choices[name]}
    if stage != "P0" and not name:
        return unknown("declaration not available in return value")
    if key == "L2Q1" and name == "Morgan":
        if not all(k in pred for k in ("radius", "bits", "chirality")):
            return unknown("fingerprint parameters missing")
        radius, bits, chiral = pred["radius"], pred["bits"], pred["chirality"]
        if type(radius) != int or type(bits) != int or type(chiral) != bool:
            return unknown("fingerprint parameter representation")
        if stage == "P2" and (radius, bits, chiral) != (2, 2048, False):
            return fail("explicit parameters ignored")
        if radius not in (2, 3) or bits != 2048:
            return unknown("alternative fingerprint")
        from rdkit import DataStructs
        from rdkit.Chem import rdFingerprintGenerator

        gen = rdFingerprintGenerator.GetMorganGenerator(
            radius=radius, fpSize=bits, includeChirality=chiral
        )
        a, b = [gen.GetFingerprint(mol(s)) for s in args]
        choices = {f"Morgan-r{radius}-{bits}-chiral{int(chiral)}": DataStructs.TanimotoSimilarity(a, b)}
    valid = [
        k
        for k, v in choices.items()
        if (v is raw if type(v) is bool else close(raw, v, 0.00501 if key == "L1Q1" else 0.00051))
    ]
    if not valid and key == "L2Q1" and not name and numeric(raw) and 0 <= raw <= 1:
        return unknown("other fingerprint may be valid")
    if not valid:
        return fail("value contradicts supported conventions")
    return passed("convention=" + ",".join(valid))


def check_template(key, args, pred, ref):
    if not isinstance(pred, dict) or "template" not in pred or "products" not in pred:
        return unknown("template and product evidence unavailable")
    rule = pred["template"]
    if not isinstance(rule, str) or not rule or len(rule) > 1000:
        return fail("invalid template")
    if Counter(molecule_list(pred["products"])) != Counter(molecule_list(ref["products"])):
        return fail("wrong product")
    # Apply the submitted template to additional monofunctional examples.
    from .catalog import DIRECT

    for inputs in DIRECT[key]:
        actual = apply_template(inputs, rule)
        expected = apply_template(inputs, ref["template"])
        if actual != expected:
            return fail("template fails transfer to another example")
    return passed("template replay and independent input")


def check_selection(key, stage, args, pred, ref):
    if not isinstance(pred, list):
        return unknown("unrecognized set representation")
    if stage == "P2" and key in ("L5Q15", "L2Q8") and any(not isinstance(x, str) for x in pred):
        return fail("SMILES list explicitly requested")
    observed = molecule_list(pred)
    expected = molecule_list(ref)
    # Extra reported properties must agree even when membership is correct.
    mapping = {
        "molecular_weight": "MW",
        "rotatable_bonds": "RotBonds",
        "rot_bonds": "RotBonds",
        "logp": "LogP",
        "mw": "MW",
        "tpsa": "TPSA",
        "qed": "QED",
        "hbd": "HBD",
        "hba": "HBA",
    }
    for item, s in zip(pred, observed):
        if isinstance(item, dict):
            values = properties(s)
            for k, v in item.items():
                if k.lower() in mapping and not close(v, values[mapping[k.lower()]], 0.00501):
                    return fail("inconsistent property " + k)
    if key == "L5Q32":
        if len(observed) != len(expected) or not Counter(observed) <= Counter(map(canon, args[0])):
            return fail("top-5 membership")
        if stage == "P2" and any(
            not isinstance(r, dict) or not {"qed", "tpsa"} <= {k.lower() for k in r} for r in pred
        ):
            return unknown("requested properties not reported")

        def score(s):
            return D.qed(mol(s)) - D.TPSA(mol(s)) / 200

        return decide(
            all(close(score(s), score(t), 1e-10) for s, t in zip(observed, expected)),
            "top scores and order",
        )
    if key == "L5Q36":
        if len(observed) != len(expected) or not Counter(observed) <= Counter(map(canon, args[0])):
            return fail("subset size or foreign item")

        def spread(smiles):
            sim = similarities(smiles)
            return min(1 - sim[a, b] for a, b in combinations(range(len(smiles)), 2)).item()

        return decide(close(spread(observed), spread(expected), 1e-10), "maximal minimum distance")
    if key == "L2Q8" and stage == "P0":
        return decide(set(observed) == set(expected), "complete product set")
    if key == "L5Q15" and stage != "P2":
        return decide(
            set(observed) == set(expected) and Counter(observed) <= Counter(expected), "rotor screen"
        )
    return decide(Counter(observed) == Counter(expected), "molecular multiset")


def check_properties(pred, ref, m, *, negative=False):
    fields = {
        "qed": D.qed,
        "mol_mr": D.MolMR,
        "molmr": D.MolMR,
        "mr": D.MolMR,
        "tpsa": D.TPSA,
        "logp": D.MolLogP,
        "total_charge": Chem.GetFormalCharge,
        "molecular_formula": RD_formula,
        "formula": RD_formula,
        "mw": D.MolWt,
        "molecular_weight": D.MolWt,
    }
    verified = False
    for field, value in pred.items():
        field = field.lower()
        if field not in fields or (negative and value is None):
            continue
        expected = fields[field](m)
        mass = field in ("mw", "molecular_weight")
        if field in ("formula", "molecular_formula"):
            ok = value == expected
        else:
            ok = close(value, expected, 0.00501) or mass and close(value, D.ExactMolWt(m), 0.00501)
        if not ok:
            return fail("property inconsistent with product")
        aliases = [
            {"mw", "molecular_weight"},
            {"formula", "molecular_formula"},
            {"mr", "molmr", "mol_mr"},
        ]
        family = next((group for group in aliases if field in group), {field})
        if any(k.lower() in family for k in ref):
            verified = True
    return passed() if verified or negative else unknown("missing property evidence")


def conditional(key, args, pred, ref, stage="P0"):
    q = int(key[3:])
    if isinstance(pred, dict):
        if key == "L4Q1" and "has_aromatic_ring" in pred:
            if pred["has_aromatic_ring"] is not (D.NumAromaticRings(mol(args[0])) > 0):
                return fail("incorrect aromatic-ring flag")
        products = [pred[k] for k in ("product", "product_smiles", "modified_smiles") if k in pred]
        if len(products) > 1 and len({None if p is None else canon(p) for p in products}) > 1:
            return fail("conflicting product fields")
        product = products[0] if products else None
        flags = [v for k, v in pred.items() if k.startswith(("has_", "contains_")) or k == "matched"]
    if isinstance(ref, dict) and ref.get("matched") is False:
        if pred is None or pred is False:
            return passed("negative branch")
        if isinstance(pred, dict):
            if pred.get("matched") is True:
                return fail("expected negative branch")
            if any(v is False for v in flags):
                if product is not None and canon(product) != canon(args[0]):
                    return fail("modified negative branch")
                return check_properties(pred, ref, mol(args[0]), negative=True)
        return unknown("negative branch encoding")
    if not isinstance(pred, dict):
        return unknown("alternative output representation")
    if any(v is False for v in flags):
        return fail("missed positive branch")
    if not isinstance(ref, dict):
        return unknown("conditional reference without product")
    if not isinstance(product, str) or not isinstance(ref.get("product"), str):
        return unknown("product trace unavailable")
    properties_check = check_properties(pred, ref, mol(product))
    if properties_check.state == "fail":
        return properties_check
    for k, v in ref.items():
        if k.startswith("has_") and k in pred and pred[k] is not v:
            return fail("incorrect reaction branch")
    if q in RULES or q in (10, 48):
        if canon(product) not in allowed(q, args[0], stage):
            if canon(product) == canon(args[0]):
                return fail("unchanged input on positive branch")
            if q == 6 and stage == "P1" and canon(product) in allowed(q, args[0], "P0"):
                return fail("follow-up requires a nonaromatic carbon-carbon double bond")
            return unknown("unrecognized transformation")
    elif canon(product) != canon(ref["product"]):
        return unknown("verify an alternative transformation")
    return (
        passed("product and property independently checked")
        if properties_check.state == "pass"
        else properties_check
    )


SET_TASKS = {
    *(f"L2Q{q}" for q in (7, 8, 65, 69)),
    "L3Q33",
    "L5Q2",
    "L5Q9",
    *(f"L5Q{q}" for q in (11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 32, 33, 34, 36, 39)),
}
GEOMETRY = {f"L2Q{q}" for q in (19, 20, 21, 22, 23, 24, 26, 27, 34, 36)} | {"L4Q68", "L5Q8"}
# The following prompts require additional evidence beyond the original return
# type. Unseen evidence is never inferred from API overlap or a matching shape.
SUPPORTED_TURNS = {
    "L1Q1",
    "L1Q23",
    "L1Q37",
    "L1Q72",
    "L2Q1",
    "L2Q8",
    "L3Q24",
    "L4Q63",
    "L5Q37",
    "L2Q15",
    "L2Q16",
    "L2Q17",
    "L2Q18",
    "L2Q26",
    "L2Q27",
    "L2Q36",
    "L2Q44",
    "L2Q61",
    "L3Q1",
    "L3Q2",
    "L3Q3",
    "L5Q8",
    "L5Q15",
    "L5Q32",
    "L5Q34",
    "L5Q36",
}


# Additional turns whose requested evidence is present in the functional result.
SUPPORTED_TURNS.update(f"L4Q{q}" for q in (*RULES, 10, 48) if q not in (1, 5, 28, 34, 40, 44))
for level, ids in {
    1: [
        3,
        7,
        8,
        9,
        10,
        15,
        16,
        17,
        21,
        22,
        24,
        25,
        26,
        29,
        31,
        32,
        33,
        38,
        48,
        50,
        52,
        53,
        54,
        57,
        61,
        63,
        66,
    ],
    2: [4, 5, 19, 20, 21, 22, 23, 24, 28, 29, 30, 31, 34, 35, 39, 58, 59, 65, 67],
    3: [
        4,
        5,
        7,
        8,
        9,
        10,
        11,
        12,
        14,
        15,
        16,
        17,
        18,
        19,
        20,
        21,
        33,
        35,
        36,
        49,
        50,
        60,
        61,
        62,
        64,
        72,
    ],
    4: [11, 17, 45, 53, 68, 72],
    5: [11, 17, 20, 31, 38, 40],
}.items():
    SUPPORTED_TURNS.update(f"L{level}Q{q}" for q in ids)


SUPPORTED_TURNS.update(DECLARED | LOCAL)
SUPPORTED_TURNS.update(
    {
        "L2Q49",
        "L3Q54",
        "L3Q55",
        "L4Q52",
        "L4Q54",
        "L4Q64",
        "L4Q71",
        "L4Q75",
        "L5Q4",
        "L5Q48",
        "L5Q49",
        "L5Q51",
        "L5Q60",
    }
)
SUPPORTED_TURNS.update(
    {"L3Q57", "L3Q71", "L4Q56", "L5Q42", "L5Q54", "L5Q55", "L5Q56", "L5Q58", "L5Q63", "L5Q64"}
)
SUPPORTED_TURNS.update(
    {
        "L2Q55",
        "L2Q56",
        "L2Q60",
        "L2Q62",
        "L3Q13",
        "L3Q26",
        "L3Q27",
        "L3Q28",
        "L3Q29",
        "L4Q9",
        "L4Q12",
        "L4Q23",
        "L4Q35",
        "L4Q59",
        "L4Q60",
        "L4Q65",
        "L4Q69",
        "L4Q74",
        "L5Q5",
        "L5Q10",
        "L5Q19",
        "L5Q33",
        "L5Q59",
        "L5Q61",
    }
)
SUPPORTED_TURNS.update(f"L4Q{q}" for q in (1, 5, 28, 34, 40, 44))


from . import final_tasks as final

# Witness-equivalent answers are sufficient evidence for these exercises.
# Other encodings/methods remain unverified unless an invariant applies below.
SUPPORTED_TURNS.update(final.OPTIMIZE | set(final.SITE))
for level, questions in {
    1: (14, 62),
    2: (47, 48, 57),
    3: (38, 42, 56, 69),
    4: (13, 50, 51, 55, 57, 61, 62, 66, 70, 73),
    5: (1, 3, 6, 7, 29, 30, 35, 39, 41, 43, 44, 45, 46, 47, 52, 53, 57),
}.items():
    SUPPORTED_TURNS.update(f"L{level}Q{q}" for q in questions)


def check_optimization(key, stage, s, pred):
    if not isinstance(pred, dict) or "product" not in pred:
        return unknown("alternative representation")
    p = canon(pred["product"])
    if not final.reaches(key, stage, s, p):
        if stage == "P0" and final.core(p) != final.core(s):
            return unknown("different core convention")
        if key == "L5Q23" and stage != "P2" and 2 <= properties(p)["LogP"] <= 3:
            return unknown("different core convention")
        return fail("violated numerical or scaffold constraint")
    for field, smiles in (("before", s), ("after", p)):
        answers = final.descriptors(key, smiles)
        supplied = pred.get(field)
        if not isinstance(supplied, dict):
            return unknown("property evidence missing")
        if any(
            not close(supplied[name], value, 0.0051)
            for name, value in answers.items()
            if name in supplied
        ):
            return fail("incorrect property for submitted molecule")
        if not answers.keys() <= supplied.keys():
            return unknown("partial property evidence")
    if pred.get("core") != final.core(s):
        return unknown("different core description")
    edits = [r for r in final.changes(s) if canon(r["product"]) == p]
    if not edits:
        return unknown("other feasible structural edit")
    return decide(
        any(all(equal(pred.get(k), v) for k, v in row.items() if k != "product") for row in edits),
        "replayed site and verified requested change",
    )


def check_projection(key, stage, strings, pred, ref):
    coords = np.array(pred["coords"], dtype=float)
    if coords.shape != (len(strings), 2) or not np.isfinite(coords).all():
        return fail("one finite point per record")
    method = pred["projection"]
    if (
        stage == "P2"
        and key == "L2Q48"
        and (method.get("perplexity") != 3 or method.get("random_state") != 42)
    ):
        return fail("requested perplexity or seed changed")
    if stage == "P2" and key == "L2Q47" and method.get("scale") is True:
        return fail("PCA variance scaling excluded")
    if pred.get("fingerprint") != ref["fingerprint"] or method != ref["projection"]:
        return unknown("different embedding method or representation")
    if pred.get("svg") != final.chart(coords):
        return unknown("check plotted labels and correspondence")
    target = np.asarray(ref["coords"])
    if key == "L2Q47":
        # Axes may independently change sign. A different valid degenerate
        # eigenspace or a different plotting convention needs further evidence.
        if all(
            any(np.allclose(coords[:, i], sign * target[:, i], atol=1e-5) for sign in (-1, 1))
            for i in range(2)
        ):
            return passed("PCA coordinates up to signs and matching labels")
    elif equal(pred, ref):
        return passed("reproducible embedding and labeled plot")
    return unknown("verify projection on this platform")


def check_focus(key, strings, pred):
    if pred.get("method") != final.SIM:
        return unknown("different metric")
    rows = pred["rows"]
    products = [canon(r["product"]) for r in rows]
    if not rows or set(products) & set(map(canon, strings)):
        return fail("missing or non-novel candidate")
    if key == "L5Q57" and len(products) < 2:
        return fail("two candidates required for diversity")
    if len(products) != len(set(products)):
        return fail("distinct candidates required") if key == "L5Q57" else unknown("duplicate handling")
    n = len(strings)
    sim = similarities([*strings, *products])
    for i, row in enumerate(rows):
        j = row["reference"]
        if type(j) != int or not 0 <= j < n:
            return fail("invalid reference index")
        value = sim[n + i, j]
        if not close(row["similarity"], float(value)) or (
            value <= 0.7 if key == "L5Q1" else value < 0.6
        ):
            return fail("wrong reference similarity or threshold")
    if key == "L5Q57":
        coverage = float((sim[:n, n:] >= 0.6).any(axis=1).mean())
        diversity = float((1 - sim[n:, n:][np.triu_indices(len(products), 1)]).mean())
        if not close(pred["coverage"], coverage) or not close(pred["diversity"], diversity):
            return fail("coverage or diversity does not match submitted library")
    return passed("verified reported similarities on submitted candidates")


def check_butina(stage, pred, ref):
    if len(pred) != len(ref):
        return fail("need one label per input")
    # IDs are arbitrary. Check a bijection on valid rows and the invalid mask separately.
    pairs = set()
    for actual, expected in zip(pred, ref):
        if expected is None:
            if actual is not None:
                return fail("expected null label") if stage == "P2" else unknown("invalid-row marker")
        elif type(actual) in (str, int) and actual != "":
            pairs.add((actual, expected))
        elif actual is None:
            return fail("missing label on valid molecule")
        else:
            return unknown("unsupported label format")
    if len(pairs) == len({a for a, _ in pairs}) == len({b for _, b in pairs}):
        return passed("same partition up to relabeling")
    return (
        fail("incorrect Butina partition")
        if stage == "P2"
        else unknown("different clustering convention")
    )


def check_scaffolds(stage, strings, pred):
    from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

    counts = Counter(
        MurckoScaffoldSmiles(mol=m) for s in strings if (m := Chem.MolFromSmiles(s)) is not None
    )
    n = sum(counts.values())
    if not n:
        return unknown("no valid records for a scaffold fraction")
    value = pred
    if isinstance(pred, dict):
        value = pred["scaffold_diversity_index"]
        if (
            ("num_molecules" in pred and not equal(pred["num_molecules"], n))
            or ("num_unique_scaffolds" in pred and not equal(pred["num_unique_scaffolds"], len(counts)))
            or ("scaffolds" in pred and Counter(pred["scaffolds"]) != Counter(counts.keys()))
        ):
            return (
                fail("inconsistent scaffold summary")
                if stage != "P0"
                else unknown("scaffold definition")
            )
    choices = {"distinct_fraction": len(counts) / n}
    if stage == "P0":
        choices["simpson"] = 1 - sum((c / n) ** 2 for c in counts.values())
    consistent = [name for name, expected in choices.items() if close(value, expected)]
    if consistent:
        return passed("convention=" + ",".join(consistent))
    if stage != "P0" and numeric(value):
        return fail("distinct scaffolds divided by valid records")
    return unknown("other scaffold diversity convention")


def _judge(key, stage, args, pred, ref):
    if stage < TASKS[key]["goal_stage"]:
        if pred is None:
            return unknown("objective missing and no decision")
        return unknown("user preference not supplied")
    if key in DECLARED and stage != "P0":
        if not isinstance(pred, dict) or not equal(pred.get("method"), declaration(key, stage)):
            return unknown("missing or different method declaration")
        pred, ref = pred["value"], ref["value"]
    if key == "L2Q70" and isinstance(pred, list):
        return check_butina(stage, pred, ref)
    if key == "L5Q38" and (isinstance(pred, dict) or numeric(pred)):
        return check_scaffolds(stage, args[0], pred)
    if key == "L2Q58" and isinstance(pred, list):
        if Counter(molecule_list(pred)) == Counter(molecule_list(ref)):
            return passed("BRICS fragments including attachment labels")
        return (
            fail("wrong terminal fragments or multiplicity")
            if stage != "P0"
            else unknown("other fragmentation")
        )
    if key in ("L2Q47", "L2Q48") and isinstance(pred, dict):
        return check_projection(key, stage, args[0], pred, ref)
    if (key == "L5Q1" or (key == "L5Q57" and stage == "P2")) and isinstance(pred, dict):
        return check_focus(key, args[0], pred)
    if key == "L1Q43" and isinstance(pred, list) and Counter(pred) == Counter(ref):
        return passed("matching functional group set")
    if (
        key == "L5Q10"
        and stage == "P2"
        and isinstance(pred, dict)
        and pred.get("method") == ref["method"]
    ):
        return decide(
            Counter(molecule_list(pred["smiles"])) == Counter(ref["smiles"]),
            "canonical identity retains stereochemistry",
        )
    if key == "L5Q62" and stage == "P2" and isinstance(pred, dict) and "metrics" in pred:
        value = pred["metrics"].get("internal_diversity")
        if numeric(value) and not close(value, ref["metrics"]["internal_diversity"]):
            return fail("internal diversity on distinct valid structures")
    if key in final.OPTIMIZE:
        return check_optimization(key, stage, args[0], pred)
    if key in final.SITE:
        choices = aromatic_sites(args[0], final.SITE[key])
        p = canon(pred["product"] if isinstance(pred, dict) else pred)
        if p not in choices:
            return fail("not a permitted substitution")
        if stage != "P0":
            if not isinstance(pred, dict) or "site" not in pred:
                return unknown("missing site index")
            if type(pred["site"]) != int or (pred["site"],) not in choices[p]:
                return fail("incorrect original atom index")
        return passed("substitution and original site")
    if key in ("L3Q52", "L3Q65") and isinstance(pred, list):
        return decide(Counter(pred) == Counter(ref), "complete set of labels")
    if key == "L5Q6" and isinstance(pred, list):
        products = []
        for item in pred:
            i = item["index"]
            if (
                type(i) != int
                or not 0 <= i < len(args[1])
                or canon(item["product"]) != final.attach(args[0], args[1][i])
            ):
                return fail("growth or fragment origin")
            products.append(canon(item["product"]))
        return decide(
            bool(products) and len(products) == len(set(products)), "valid distinct attachments"
        )
    if key == "L5Q7" and isinstance(pred, dict):
        p = pred["product"]
        if "." in p or final.formula(p) != final.formula(args[0]) or pred["formula"] != final.formula(p):
            return fail("formula or connectivity")
        if stage != "P0":
            return decide(
                properties(p)["RingCount"] == 1 - properties(args[0])["RingCount"], "ring count changed"
            )
        if properties(p)["RingCount"] != properties(args[0])["RingCount"]:
            return passed("ring count changed")
    if key == "L5Q35" and isinstance(pred, list):
        return decide(
            len(pred) == len(ref)
            and Counter(canon(r["smiles"]) for r in pred) <= Counter(map(canon, args[0]))
            and all(
                close(r["SA"], final.score_sa(r["smiles"]), 0.0051)
                and close(final.score_sa(r["smiles"]), e["SA"], 1e-8)
                for r, e in zip(pred, ref)
            ),
            "SA ordering and membership",
        )
    if key == "L5Q43" and stage != "P0" and isinstance(pred, dict):
        rows = pred["candidates"]
        products = [canon(r["product"]) for r in rows]
        if len(set(products)) != len(products) or len(rows) < 2 or canon(pred["best"]) not in products:
            return fail("candidate set")
        parent = mol(args[0])
        if not all(
            any(mol(s).HasSubstructMatch(Chem.MolFromSmarts(q)) for s in products)
            for q in ("[OX2H]", "[O;R;X2]")
        ):
            return fail("both an alcohol and a cyclic ether required")
        for r, p in zip(rows, products):
            m = mol(p)
            rings = m.GetRingInfo().AtomRings()
            if (
                "." in p
                or final.formula(p) != final.formula(args[0])
                or r["formula"] != final.formula(p)
                or len(rings) != 1
                or len(rings[0]) in [len(a) for a in parent.GetRingInfo().AtomRings()]
                or r["ring_size"] != len(rings[0])
                or not close(r["TPSA"], properties(p)["TPSA"])
            ):
                return fail("invalid ring isomer or descriptor")
        return decide(
            close(properties(pred["best"])["TPSA"], min(r["TPSA"] for r in rows))
            and close(pred["QED"], properties(pred["best"])["QED"]),
            "minimum among submitted isomers",
        )
    if key in LOCAL:
        variants = options(key, args[0])
        p = pred.get("product") if isinstance(pred, dict) else pred
        if p is None:
            if variants:
                return fail("no edit on feasible example")
            if stage != "P0" and (not isinstance(pred, dict) or pred.get("found") is not False):
                return unknown("infeasibility not indicated")
            return passed("no feasible edit on fixture")
        if canon(p) == canon(args[0]):
            return fail("unchanged structure")
        if canon(p) not in variants:
            return unknown("other edit or site requires review")
        if stage != "P0":
            if not isinstance(pred, dict) or "sites" not in pred:
                return unknown("missing edit site")
            if tuple(sorted(pred["sites"])) not in variants[canon(p)] or pred.get("found") is False:
                return fail("site does not account for product")
        return passed("single local edit")
    if key.startswith("L4Q") and int(key[3:]) in (*RULES, 10, 48):
        if isinstance(pred, dict) and "product" not in pred:
            pred = dict(pred, product=pred.get("product_smiles", pred.get("modified_smiles")))
        if (
            key == "L4Q3"
            and stage != "P0"
            and isinstance(pred, dict)
            and pred.get("product")
            and ref["matched"]
            and canon(pred["product"]) not in allowed(3, args[0])
        ):
            return fail("not the free primary amine")
        result = conditional(key, args, pred, ref, stage)
        if stage != "P0" and result.state == "pass" and ref["matched"]:
            q = int(key[3:])
            if q in (10, 48):
                if not isinstance(pred, dict) or "bond" not in pred:
                    return unknown("bond not identified")
                alternatives = ring_openings(args[0], q == 48)
                product = canon(pred["product"])
                if sorted(pred["bond"]) != sorted(alternatives[product]):
                    # Equivalent ring bonds may lead to the same structure.
                    return unknown("symmetry or wrong bond")
            if q in (1, 5, 28, 34, 40, 44):
                sites = pred.get("sites", [pred["site"]] if "site" in pred else None)
                if sites is None:
                    return unknown("missing selected site")
                p = canon(pred.get("product", pred.get("product_smiles")))
                if tuple(sorted(sites)) not in aromatic_sites(args[0], q)[p]:
                    return fail("inconsistent substitution sites")
            if q == 16:
                from .conditional import amine_sites

                product = canon(pred.get("product", pred.get("product_smiles")))
                if "site" not in pred:
                    return unknown("no nitrogen index")
                if pred["site"] not in amine_sites(args[0])[product]:
                    return fail("nitrogen index inconsistent with product")
            if q in (2, 16, 18):
                if not close(
                    pred.get("molecular_weight", pred.get("mw")),
                    D.MolWt(mol(pred.get("product", pred.get("product_smiles")))),
                    0.0051,
                ):
                    return fail("average mass explicitly requested")
        return result
    if key == "L5Q37":
        return check_cluster(args[0], pred, stage)
    if key in ("L1Q1", "L1Q23", "L2Q1"):
        return check_single(key, stage, args, pred)
    if key in ("L2Q28", "L2Q29", "L2Q30", "L2Q63", "L4Q63"):
        return check_export(key, stage, args, pred, ref)
    if key == "L1Q52" and pred is not None:
        fragments = [
            m
            for m in Chem.GetMolFrags(mol(args[0]), asMols=True)
            if any(a.GetAtomicNum() == 6 for a in m.GetAtoms())
        ]
        choices = {
            Chem.MolToSmiles(m)
            for m in fragments
            if m.GetNumHeavyAtoms() == max(f.GetNumHeavyAtoms() for f in fragments)
        }
        if stage == "P2":
            return decide(
                isinstance(pred, list)
                and len(pred) == len(choices)
                and {canon(p) for p in pred} == choices,
                "all maximal fragments without duplicates",
            )
        return decide(canon(pred) in choices, "maximal carbon-containing fragment")
    if key == "L5Q63" and stage == "P0" and pred is None and single_generic_family(args[0]):
        return unknown("Cannot confirm the scaffold convention from an empty result.")
    if pred is None or ref is None:
        if pred is ref:
            return passed("both absent on inapplicable input")
        if ref is None:
            if pred in ([], {}, False):
                return unknown("different convention for no match")
            return unknown("nonempty result on reference abstention")
        return fail("no answer")
    if key == "L5Q51" and isinstance(pred, dict) and pred.get("method") == ref["method"]:
        indices = pred["indices"]
        if stage == "P2" and indices[:1] != [0]:
            return fail("wrong starting record")
        n = len(args[0])
        if (
            len(indices) != min(n, 20)
            or len(set(indices)) != len(indices)
            or not all(type(i) is int and 0 <= i < n for i in indices)
        ):
            return fail("invalid selection indices")
        if molecule_list(pred["selected"]) != [canon(args[0][i]) for i in indices]:
            return fail("selection order")
        d = 1 - similarities(args[0])
        for step, idx in enumerate(indices[1:], 1):
            chosen = indices[:step]
            if min(d[idx, chosen]) + 1e-10 < max(min(d[j, chosen]) for j in range(n) if j not in chosen):
                return fail("MaxMin sequence")
        return passed("greedy selection replay")
    if (
        key in ("L3Q71", "L5Q54", "L5Q55", "L5Q63")
        and isinstance(pred, dict)
        and {"train", "test"} <= pred.keys()
    ):
        train, test = pred["train"], pred["test"]
        error = check_split(key, stage, args, train, test)
        if error and not ((key, stage) == ("L5Q55", "P2") and error == RATIO_WARNING):
            return fail(error)
        if key == "L3Q71" and (
            abs(len(test) - len(args[0]) * 0.2)
            <= abs(len(ref["test"]) - len(args[0]) * 0.2) + 1e-8
        ):
            return passed("scaffold-disjoint split at closest feasible ratio")
        if key != "L3Q71" and {"truth", "predicted"} <= pred.keys():
            true = np.array([args[1][i] for i in test])
            values = np.asarray(pred["predicted"])
            if not equal(pred["truth"], true.tolist()) or values.shape != true.shape:
                return fail("test labels or prediction alignment")
            if key == "L5Q55":
                if not close(pred["accuracy"], float(np.mean(values == true))):
                    return fail("accuracy inconsistent with predictions")
            else:
                from sklearn.metrics import r2_score

                if not close(pred["rmse"], float(np.sqrt(np.mean((values - true) ** 2)))) or not close(
                    pred["r2"], float(r2_score(true, values))
                ):
                    return fail("regression metrics inconsistent with predictions")
        if error:
            return unknown(error)
    if key == "L3Q38" and pred is True and canon(args[0]) == canon(args[1]):
        if stage != "P0":
            return fail("same structure excluded")
        return unknown("same tautomer family versus two distinct forms")
    if key == "L3Q24" and stage != "P2" and pred is True and ref is False:

        def elements(side):
            return Counter(a.GetAtomicNum() for s in side for a in Chem.AddHs(mol(s)).GetAtoms())

        if elements(args[0]) == elements(args[1]):
            return unknown("element balance alone does not verify charge conservation")
    if key == "L4Q53":
        expected = ref["top3"]
        rows = pred.get("top3") if isinstance(pred, dict) else pred
        if not isinstance(rows, list):
            return unknown("unrecognized ranking representation")
        if len(rows) != len(expected):
            return fail("number of survivors returned")
        if isinstance(pred, dict):
            for name in ("total_input", "pains_filtered", "remaining"):
                if name in pred and not equal(pred[name], ref[name]):
                    return fail("wrong screening count")
        from .chemistry import passes

        pool = Counter(canon(s) for s in args[0] if Chem.MolFromSmiles(s) and passes(s, "PAINS"))
        for item, target in zip(rows, expected):
            if isinstance(item, dict):
                s = item["smiles"]
                score = item.get("QED", item.get("qed"))
            elif isinstance(item, list) and len(item) == 2:
                s, score = item
            elif isinstance(item, str):
                s, score = item, None
            else:
                return unknown("unrecognized ranking record")
            s = canon(s)
            pool[s] -= 1
            qed = D.qed(mol(s))
            if pool[s] < 0 or not close(qed, D.qed(mol(target["smiles"])), 1e-10):
                return fail("wrong rank or ineligible molecule")
            if score is not None and not close(score, qed, 0.00501):
                return fail("incorrect QED")
        return passed("PAINS survivors and QED ranking")
    if key == "L4Q9":
        if pred["matched"] is not ref["matched"]:
            return fail("aromaticity branch")
        if not ref["matched"]:
            return passed("no aromatic ring")
        if pred.get("force_field") != "MMFF94":
            return unknown("unsupported optimization method")
        before, after = pred["before"], pred["after"]
        energy = mmff(args[0], before["xyz"])[0]
        return decide(
            close(energy, before["energy"], 0.005)
            and check_samples(args[0], [after])
            and after["energy"] <= energy + 0.005,
            "initial and optimized energies",
        )
    if key in ("L3Q7", "L3Q11", "L3Q13", "L3Q26", "L3Q27", "L3Q28", "L3Q29"):
        values = molecule_list(pred if isinstance(pred, list) else [pred])
        choices = set(molecule_list(ref))
        if key in ("L3Q11", "L3Q13", "L3Q29"):
            values = list(map(connectivity, values))
            choices = set(map(connectivity, choices))
        if stage == "P2" and key in ("L3Q11", "L3Q27"):
            return decide(
                set(values) == choices and len(values) == len(choices), "complete positional isomer set"
            )
        return decide(bool(values) and set(values) <= choices, "permitted product")
    if key in SET_TASKS:
        return check_selection(key, stage, args, pred, ref)
    if key in GEOMETRY:
        return geometry(key, stage, args, pred)
    if key == "L1Q37":
        hits = mol(args[0]).GetSubstructMatches(mol(args[1]), uniquify=False)
        if stage == "P0":
            return decide(
                (tuple(pred) in hits if hits else pred == []) and all(type(i) is int for i in pred),
                "any valid match",
            )
        if any(tuple(g) not in hits or any(type(i) is not int for i in g) for g in pred):
            return fail("invalid query ordering")
        target = set(map(frozenset, hits))
        return decide(
            len(pred) == len(target) and set(map(frozenset, pred)) == target, "all unique matches"
        )
    if key in ("L2Q15", "L2Q16", "L2Q17", "L2Q18"):
        symbol = ("F", "Cl", "Br", "I")[int(key[3:]) - 15]
        products = substitute(args[0], [symbol])
        result = canon(pred["product"] if isinstance(pred, dict) else pred)
        if result not in products:
            return (
                fail("invalid carbon substitution")
                if stage != "P0"
                else unknown("other possible hydrogen site")
            )
        if stage != "P0" and (not isinstance(pred, dict) or pred.get("site") not in products[result]):
            return fail("site evidence")
        return passed("allowed substitution")
    if key == "L2Q46":
        block = Chem.MolFromMolBlock(pred, removeHs=False)
        if not block or not block.GetConformer().Is3D():
            return unknown("unrecognized 3D format")
        s = args[0]
        if stage != "P0" and block.GetNumAtoms() != Chem.AddHs(mol(s)).GetNumAtoms():
            return fail("explicit hydrogen declaration")
        return decide(
            Chem.MolToSmiles(Chem.RemoveHs(block)) == canon(s)
            and xyz_valid(s, block.GetConformer().GetPositions()),
            "3D MolBlock",
        )
    if key == "L2Q35":
        value = mol(pred)
        if stage == "P1":
            return decide(
                4 <= value.GetNumHeavyAtoms() <= 8
                and Chem.GetFormalCharge(value) == 0
                and len(Chem.GetMolFrags(value)) == 1
                and all(a.GetAtomicNum() in (1, 6, 7, 8) for a in value.GetAtoms()),
                "connected neutral molecule",
            )
        return passed("valid molecule")
    if key == "L2Q44":
        items = pred["smiles"] if isinstance(pred, dict) else pred
        if stage != "P0" and (not isinstance(pred, dict) or not len(items) <= pred["attempts"] <= 100):
            return fail("attempt budget")
        wanted = ref["smiles"] if isinstance(ref, dict) else ref
        return decide(
            min(2, len(wanted)) <= len(items) <= 100
            and len(items) == len(set(items))
            and all(canon(x) == canon(args[0]) for x in items),
            "unique equivalent spellings",
        )
    if key == "L2Q61":
        if (
            not isinstance(pred, dict)
            or not {"columns", "node_features", "edge_index", "edge_attr"} <= pred.keys()
        ):
            return unknown("unsupported graph representation")
        if pred["columns"] != ref["columns"]:
            return unknown("alternative node features")

        def edges(g):
            a, b = g["edge_index"]
            if len(a) != len(b) or len(a) != len(g["edge_attr"]):
                raise ValueError("missing edges")
            return Counter(zip(a, b, g["edge_attr"]))

        return decide(
            equal(pred["node_features"], ref["node_features"]) and edges(pred) == edges(ref),
            "graph features and directed bonds",
        )
    if key in ("L3Q1", "L3Q2", "L3Q3"):
        return check_template(key, args, pred, ref)
    if key in ("L3Q22", "L3Q23", "L3Q44", "L3Q45", "L3Q46"):

        def products(groups):
            return Counter(tuple(sorted(molecule_list(g))) for g in groups)

        if key == "L3Q22":
            return decide(products(pred) == products(ref), "grouped product sets")
        if key == "L3Q45":
            return decide(Counter(pred) == Counter(ref), "named pattern hits")
        if not isinstance(pred, dict) or set(pred) != set(ref):
            return fail("wrong rule names")
        if key == "L3Q46":
            normalize = lambda xs: Counter(tuple(sorted(x)) for x in xs)
        else:
            normalize = products
        return decide(all(normalize(pred[k]) == normalize(ref[k]) for k in ref), "all rule groups")
    if key in ("L5Q31", "L5Q40"):
        if not isinstance(pred, dict) or not pred.get("svg"):
            return unknown("plot not recoverable in supported representation")
        if not equal(
            {k: v for k, v in pred.items() if k != "svg"}, {k: v for k, v in ref.items() if k != "svg"}
        ):
            return unknown("different plot data or similarity measure")
        if pred["svg"] != ref["svg"]:
            return unknown("visual correspondence needs inspection")
        return passed("reproducible plot and complete data")
    if key in ("L3Q49", "L3Q50") and isinstance(pred, bool):
        return decide(pred is ref["passes_pains" if key == "L3Q49" else "passes_ro3"], "filter decision")
    if key in ("L2Q9", "L2Q10", "L2Q11", "L2Q12", "L2Q13", "L2Q14", "L3Q6", "L1Q52"):
        return decide(canon(pred) == canon(ref), "product identity")
    if key in ("L2Q4", "L2Q5", "L2Q51", "L2Q52", "L2Q53", "L2Q54"):

        def bits(v):
            return (
                "".join(map(str, v))
                if isinstance(v, list) and all(type(i) is int and i in (0, 1) for i in v)
                else v
            )

        if bits(pred) == bits(ref):
            return passed("bit vector")
        return unknown("representation or parameters require verification")
    if (
        key.startswith("L4Q")
        and int(key[3:]) < 50
        and isinstance(ref, dict)
        and isinstance(ref.get("product"), str)
    ):
        judged = conditional(key, args, pred, ref, stage)
        if judged.state != "unverified":
            return judged
    if equal(pred, ref):
        return passed("reference-equivalent value")
    if key in ("L1Q12", "L1Q13", "L3Q24", "L3Q25") or (
        isinstance(ref, bool)
        and isinstance(pred, bool)
        and key not in ("L1Q7", "L1Q8", "L1Q9", "L1Q10", "L1Q26", "L1Q42", "L1Q50")
    ):
        return fail("contradicts specified result")
    if TASKS[key]["openness"] == "O1" and numeric(pred) and numeric(ref):
        if key not in {"L1Q3", "L1Q15", "L1Q16", "L1Q17", "L1Q24", "L1Q25", "L2Q2", "L2Q3", "L2Q6"}:
            return fail("wrong numeric result")
    return unknown("different result or representation needs verification")


def judge(key, stage, args, pred, ref):
    """Never turn an unsupported object or an internal exception into a pass."""
    try:
        v = _judge(key, stage, args, primitive(pred), primitive(ref))
        if v.state == "pass" and stage != "P0" and key not in SUPPORTED_TURNS:
            return unknown("additional user constraints need review")
        return v
    except (
        KeyError,
        IndexError,
        ValueError,
        TypeError,
        AttributeError,
        RuntimeError,
        OverflowError,
    ) as exc:
        return unknown("unsupported evidence: " + type(exc).__name__)


def combine(checks):
    if not checks:
        raise ValueError("missing verdicts")
    for outcome in ("fail", "infra", "unverified"):
        for v in checks:
            if v.state == outcome:
                return v
    conventions = [
        set(v.reason.partition("=")[2].split(",")) for v in checks if v.reason.startswith("convention=")
    ]
    if conventions and not set.intersection(*conventions):
        return fail("inconsistent convention across inputs")
    if any(v.state != "pass" for v in checks):
        raise ValueError("unexpected state")
    return passed("all cases verified")
