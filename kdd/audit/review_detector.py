"""Apply task-specific checks to captured executions."""

import hashlib
import json
import sqlite3
import zlib
from collections import Counter
from contextlib import closing

from rdkit import rdBase
from evaluate.fixtures import STEREO_TASKS
from evaluate.scaffold_controls import needs_control

from . import (
    review_audit,
    review_challenges,
    review_controls,
    review_model_trace,
    review_screen,
)
from .review_sources import extract_code


def read_db(path):
    return closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True))


def unpack(blob):
    return json.loads(zlib.decompress(blob))


def required_check(key, stage):
    if key in STEREO_TASKS:
        return "stereochemistry"
    if key in {"L2Q19", "L2Q24"}:
        return "geometry"
    if needs_control(key, stage):
        return "scaffold"


def replay(row, rec, card, body, previous):
    """One submission, without human notes. A demonstrated failure beats a positive example."""
    i, k, s = row["blind_id"], row["task"], row["stage"]
    group = row["route"]
    if group in ("length", "api_fail", "no_code", "previous") or rec.get("source") != s:
        return
    check = required_check(k, s)
    if check:
        from evaluate.runner import assess
        examples = card.get("examples", [])
        rows = rec.get("rows", [])
        if (not examples or len(rows) != len(examples) or rec.get("unbound")
                or rec.get("reason") or any("value" not in r or "error" in r for r in rows)):
            return
        inputs, refs = zip(*examples)
        events = generic_controls = None
        if check == "scaffold":
            from .review_choices import signature
            answer = body["answer"] if s == "P0" else extract_code(body["answer"])
            trace = rec.get("l5_trace", {})
            if trace.get("signature") != signature(answer) or len(trace.get("events", [])) != len(rows):
                return
            events = trace["events"]
            generic_controls = trace.get("generic_controls")
        result = assess(k, s, inputs, refs, [r["value"] for r in rows], fit_events=events,
                        generic_controls=generic_controls)
        if result["state"] in ("pass", "fail"):
            return ("yes" if result["state"] == "pass" else "no", result["reason"], check)
        return
    if rec.get("binding", {}).get("resolved"):
        # The archived route describes the initial call. Reclassify the typed
        # call independently while preserving the original review assignment.
        from .review_triage import classify
        group = classify({"task": k, "turn": s, "length": False}, rec, card)
        if group == "pass":
            return "yes", "All examples match under the declared interface.", "validator"
    answer = body["answer"]
    if k.startswith(("L4Q", "L5Q")):
        later, earlier, control = review_audit.recheck(i, k, s, rec, card, answer, previous)
        if later:
            return (*later, "challenge" if control else "case")
        # A required additional control that did not verify cannot support a new pass.
        if (
            earlier
            and (earlier[0] == "no" or not review_challenges.extras(k, s))
            and (k, s) != ("L5Q37", "P1")
        ):
            return (*earlier, "case")
    elif group in ("different", "null", "no_reference"):
        match = review_screen.propose(
            {i: {"task": k, "turn": s}},
            {i: group},
            {k + "/" + s: card},
            {i: rec},
            lambda _: body,
        ).get(i)
        if match:
            return match["choice"], match["reason"], match["rule"]


def decide(row, rec, card, body, previous):
    suggestion = replay(row, rec, card, body, previous)
    if required_check(row["task"], row["stage"]):
        return suggestion
    if suggestion and suggestion[0] == "no":
        return suggestion
    if rec.get("source") != row["stage"] or row["route"] in (
        "length",
        "api_fail",
        "no_code",
        "previous",
    ):
        return suggestion
    from .review_witnesses import verify

    source = body["answer"] if row["stage"] == "P0" else extract_code(body["answer"])
    more = verify(row["task"], row["stage"], rec, card, source)
    return more or suggestion


def apply(rows, board, meta):
    """Apply execution checks independently of human decisions and retain the screening route."""
    if rdBase.rdkitVersion != "2025.03.3":
        raise ValueError("Use RDKit 2025.03.3 for replay")
    inputs = ["evidence.sqlite", "deck.sqlite", "additions.json"]
    before = {name: hashlib.sha256((board / name).read_bytes()).hexdigest() for name in inputs}
    extra = json.loads((board / "additions.json").read_bytes())["bodies"]
    history = {}
    result = {}
    evidence = hashlib.sha256()
    hits = Counter()
    with (
        read_db(board / "deck.sqlite") as db,
        read_db(board / "evidence.sqlite") as ev,
        rdBase.BlockLogs(),
    ):
        cards = {k: unpack(b) for k, b in db.execute("SELECT id,blob FROM cards")}
        for row in sorted(rows, key=lambda r: (r["stage"], r["blind_id"])):
            i, k, s = row["blind_id"], row["task"], row["stage"]
            measured = required_check(k, s)
            if row["rule_state"] == "fail" and (
                not measured or row["route"] in {"api_fail", "no_code", "length"}
            ):
                continue
            rec = unpack(ev.execute("SELECT blob FROM results WHERE id=?", (i,)).fetchone()[0])
            body = (
                extra[i]
                if i in extra
                else unpack(db.execute("SELECT blob FROM items WHERE id=?", (i,)).fetchone()[0])
            )
            # Human-facing notes and hints, including case-by-case commentary, cannot vote.
            for key in list(rec):
                if (key.endswith("_review") and key != "scaffold_review") or key in {
                    "assist",
                    "diagnostic_notes",
                    "recheck",
                }:
                    del rec[key]
            previous = None
            if k == "L5Q37" and s == "P0":
                history[body["answer"].strip()] = rec
            if k == "L5Q37" and s == "P1" and body.get("history"):
                previous = history.get(body["history"][-1].strip())
            if k.startswith(("L4Q", "L5Q")):
                path = review_challenges.path(i)
                if path.is_file():
                    evidence.update(i.encode() + hashlib.sha256(path.read_bytes()).digest())
                src = body["answer"] if s == "P0" else extract_code(body["answer"])
                if k == "L4Q13":
                    extra_rows = review_challenges.read(i, k, s, src, rec)
                    if extra_rows:
                        rec["mirror_extra"] = extra_rows["added"], extra_rows["rows"]
            if (k, s) in review_controls.TASKS:
                src = body["answer"] if s == "P0" else extract_code(body["answer"])
                controls = review_controls.read(i, k, s, src, rec)
                if controls:
                    evidence.update(i.encode() + hashlib.sha256(json.dumps(controls).encode()).digest())
                    rec["control_rows"] = controls
            if k == "L5Q47" and s == "P1" and any("preview" in r for r in rec["rows"]):
                path = review_model_trace.path_for(i, rec["rows"])
                if path.is_file():
                    blob = path.read_bytes()
                    evidence.update(i.encode() + hashlib.sha256(blob).digest())
                    rec = full_preview(rec, unpack(blob))
            proposed = decide(row, rec, cards[k + "/" + s], body, previous)
            if not proposed and measured and row["rule_state"] == "pass":
                # A match on a subset of the required controls needs human review.
                result[i] = dict(rule_state="insufficient", strict=0, rule=measured,
                                 reason="Missing required execution evidence.")
            if proposed:
                vote, reason, rule = proposed
                if vote not in {"yes", "no"}:
                    raise ValueError("Invalid verdict")
                hits[rule] += 1
                if measured or row["rule_state"] == "insufficient" or vote == "no":
                    result[i] = {
                        "rule_state": "pass" if vote == "yes" else "fail",
                        "strict": int(vote == "yes"),
                        "rule": rule,
                        "reason": reason,
                    }
    if any(hashlib.sha256((board / name).read_bytes()).hexdigest() != v for name, v in before.items()):
        raise RuntimeError("Changed during replay")
    meta.update(
        version="semantic-rules",
        evidence_sha256=before,
        supplemental_sha256=evidence.hexdigest(),
        replayed_checks=dict(hits),
        changed=sum(
            r["blind_id"] in result and result[r["blind_id"]]["rule_state"] != r["rule_state"]
            for r in rows
        ),
    )
    return [
        dict(
            r,
            board_state=r["rule_state"],
            board_strict=r["strict"],
            board_rule=r["rule"],
        )
        | result.get(r["blind_id"], {})
        for r in rows
    ]


def full_preview(record, full):
    """Accept large cached results only if every original row or preview is reproduced."""
    if len(record["rows"]) != len(full):
        return record
    for small, big in zip(record["rows"], full):
        if "value" not in big or "error" in big:
            return record
        text = json.dumps(big["value"], ensure_ascii=False, allow_nan=False)
        if "preview" in small:
            if small["preview"] != text[:5000] + "…":
                return record
        elif "value" not in small or text != json.dumps(small["value"], ensure_ascii=False, allow_nan=False):
            return record
    return dict(record, rows=full)
