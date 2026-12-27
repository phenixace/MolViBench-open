"""Distinguish a no-match marker from a bare input TPSA on L4 conditional tasks."""

import hashlib

from rdkit.Chem import Descriptors

from audit.v2.review_constraints import canonical, molecule
from audit.v2.review_descriptor_trace import WORKER
from audit.v2 import review_outputs as base
from audit.v2.review_service import encode
from evaluate.v2 import conditional

# Neither negative contains the target functional group of any of these tasks.
GROUPS = {3: 'amino group', 22: 'hydroxyl group', 26: 'aldehyde group', 32: 'carbon–carbon double bond', 38: 'free amine', 44: 'aromatic ring', 49: 'aromatic nitrogen'}
NEGATIVE, CONTROL = "CCC", "CC(=O)C"


def signature(src):
    return hashlib.sha256(src.encode()).hexdigest()


def direct(s, value, events):
    if type(value) not in (float, int) or abs(Descriptors.TPSA(molecule(s)) - value) > 1e-7:
        return False
    return any(
        name in ("TPSA", "CalcTPSA")
        and canonical(x) == canonical(s)
        and type(y) in (float, int)
        and abs(y - value) < 1e-7
        for name, x, y in events
    )


def check(q, stage, args, rec, src):
    trace = rec.get("tpsa_control") or {}
    if (
        q not in GROUPS
        or stage not in {"P0", "P1"}
        or rec.get("source") != stage
        or trace.get("source") != signature(src)
        or trace.get("inputs") != [list(a) for a in args]
        or trace.get("control") != CONTROL
    ):
        return
    if any(conditional.allowed(q, s, stage) for s in (NEGATIVE, CONTROL)):
        return
    j = trace["index"]
    if args[j][0] != NEGATIVE or len(args[j]) != 1 or j < 0:
        return
    row = rec["rows"][j]
    if "error" in row or row.get("cause") or not direct(NEGATIVE, row.get("value"), trace["original_calls"]):
        return
    if not direct(CONTROL, trace["value"], trace["control_calls"]):
        return
    return "no", (
        f"Example {j + 1}, propane and the acetone control both lack {GROUPS[q]}. The program returned only 0 and {trace['value']:.2f} respectively. Both TPSA calls used the input without signaling a nonmatch."
    )


def replay(job):
    i, k, stage, args, idx, rec, src = job
    rows = base.execute(k, src, [*args, (CONTROL,)], worker=WORKER, stage=stage, shape=rec.get("shape"))
    if len(rows) != len(args) + 1 or len(args) != len(rec["rows"]):
        return
    if any(
        "error" in a or "value" not in a or "value" not in b or encode(a["value"]) != encode(b["value"])
        for a, b in zip(rows[:-1], rec["rows"], strict=True)
    ):
        return
    if any("descriptor" not in rows[n] for n in (idx, -1)):
        return
    data = {
        "source": signature(src),
        "inputs": [list(a) for a in args],
        "index": idx,
        "original_calls": rows[idx]["descriptor"],
        "control": CONTROL,
        "value": rows[-1]["value"],
        "control_calls": rows[-1]["descriptor"],
    }
    if check(int(k[3:]), stage, args, dict(rec, tpsa_control=data), src):
        return i, rec, data
