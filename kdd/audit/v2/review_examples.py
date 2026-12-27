"""Rebuild trusted stage-specific examples from the sealed reference release."""

import contextlib
import io

from audit.v2 import seal
from evaluate.v2.catalog import ACTIVE, TASKS, prompt
from evaluate.v2.runner import witness, primitive, assess
from rdkit import RDLogger, rdBase


def build():
    release = seal.verify()
    recorded = {
        (r["task_id"], r["stage"]): r
        for r in seal.read(seal.HERE / "reference_audit.csv")
        if r["seed"] == "42"
    }
    RDLogger.DisableLog("rdApp.*")
    cards = {}
    for task in ACTIVE:
        prev = None
        for turn in range(int(TASKS[task]["followup_count"]) + 1):
            stage = f"P{turn}"
            row = recorded[task, stage]
            if rdBase.rdkitVersion != row["rdkit"]:
                raise ValueError("Use the pinned environment")
            with contextlib.redirect_stdout(io.StringIO()):
                samples, outputs = witness(task, stage, 42)
                repeated = witness(task, stage, 42)[1] if task == "L5Q37" and stage == "P2" else None
                prior = prev if task == "L5Q37" and stage == "P1" else None
                result = assess(task, stage, samples, outputs, outputs, prior, repeated)
            if (
                row["state"] != result["state"]
                or len(samples) != int(row["cases"])
                or row["control_pass"]
            ):
                raise ValueError((task, stage, result["state"]))
            prev = outputs
            pending = stage < TASKS[task]["goal_stage"]
            if pending != (result["state"] == "unverified"):
                raise ValueError((task, stage, "preference"))
            sample_data = (
                [] if pending else [[primitive(args), out] for args, out in zip(samples, outputs)]
            )
            cards[task + "/" + stage] = dict(
                en=prompt(task, "en", stage),
                cn=prompt(task, "cn", stage),
                openness=TASKS[task]["openness"],
                scope=TASKS[task]["openness_reason"],
                pending=pending,
                examples=sample_data,
                source=release["tasks"][task]["source"],
                method=release["tasks"][task]["function"],
            )
    if len(cards) != 659 or sum(bool(c["examples"]) for c in cards.values()) != 617:
        raise ValueError("reference inventory")
    return cards
