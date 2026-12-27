"""Optional isolated, task-wide supplemental controls. Offline scoring only reads cached receipts."""

import hashlib
import json
import zlib

from . import review_outputs as base
from .review_hydrogens import canonical
from .review_l5_trace import WORKER
from .review_service import encode

from pathlib import Path
CACHE = Path(__file__).resolve().parents[2] / "runs/evaluation_v2/human/prior-execution" / "screening-controls-v1"
TASKS = {("L5Q56", "P0"), ("L5Q61", "P0"), ("L5Q61", "P1"), ("L2Q19", "P0")}


def controls(k):
    if k == "L2Q19":
        return []
    if k == "L5Q56":
        # Only three one-site variants. Re-encoding or permuting the same
        # molecules with activities attached must preserve the maximum gap.
        ligands = ["Cc1ccccc1", "Oc1ccccc1", "Fc1ccccc1"]
        return [
            (ligands, [5.0, 4.0, 7.0]),
            (ligands[:2] + ["c1ccccc1F"], [5.0, 4.0, 7.0]),
            (ligands[::-1], [7.0, 4.0, 5.0]),
            (ligands, [12.0, 4.0, 7.0]),
        ]
    panel = list(
        dict.fromkeys(
            canonical(s)
            for s in (
                ["C" * n + "O" for n in range(1, 21)]
                + ["C" * 40 + "O", "OCC(O)C(O)C(O)C(O)C(O)CO"]
                + [
                    "C" * n + tail
                    for n in range(2, 11)
                    for tail in [
                        "C",
                        "N",
                        "C(=O)O",
                        "OC",
                        "COC(=O)C",
                        "CC(C)O",
                        "c1ccccc1",
                        "CC(F)C",
                        "C(=O)N",
                        "CC(C)C",
                        "C#N",
                    ]
                ]
            )
        )
    )
    return [
        ("CCCCCO", panel, {}),
        ("CCCCCCCCCCCO", panel, {}),
        ("CCCCCO", ["C" * j + "O" for j in (38, 39, 40, 41)], {}),
    ]


def worker(k):
    if k == "L2Q19":
        from .review_conformers import WORKER as conformers

        return conformers.replace(
            "mols.append(m)",
            """if path=='' and cs and cs[0].Is3D():
                m['xyz']=tidy(cs[0].GetPositions())
                m['bonds']=[[b.GetBeginAtomIdx(),b.GetEndAtomIdx()] for b in x.GetBonds()]
                m['atoms']=x.GetNumAtoms()
            mols.append(m)""",
        )
    if k == "L5Q56":
        return base.WORKER
    return (
        WORKER.replace("len(raw)>55000", "len(raw)>3500000")
        .replace(
            "if len(events)>600:return result",
            "if len(events)>600 and name!='ClusterData':return result",
        )
        .replace(
            "events=observed,probe=extra",
            "events=[e for e in observed if e[0]=='ClusterData']",
        )
    )


def signature(k, stage, src, rec):
    return hashlib.sha256(
        encode(
            [
                k,
                stage,
                src,
                rec.get("shape"),
                list(base.cases(k, 42, stage)),
                controls(k),
                worker(k),
            ]
        )
    ).hexdigest()


def compatible(rows, rec, extra):
    if len(rows) != len(rec["rows"]) + extra or not rec["rows"]:
        return False
    if any("error" in row or "value" not in row for row in rows):
        return False
    return all(
        "value" in old and encode(old["value"]) == encode(new["value"]) for old, new in zip(rec["rows"], rows)
    )


def read(i, k, stage, src, rec):
    path = CACHE / (i + ".zlib")
    if (k, stage) not in TASKS or not path.is_file():
        return
    raw = json.loads(zlib.decompress(path.read_bytes()))
    if raw["signature"] == signature(k, stage, src, rec) and compatible(raw["rows"], rec, len(controls(k))):
        return raw["rows"]
