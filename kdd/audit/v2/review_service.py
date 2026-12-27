"""Automatic decisions and validation of task-specific rule overrides."""

import json

DECISIONS = {"yes", "no"}


def encode(obj):
    return json.dumps(obj, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()


def automatic_choice(record, match, route, screen=None):
    if record.get("choice") or record.get("flag") or record.get("note"):
        return ""
    if route == "api_fail":
        return "no"
    if screen and screen.get("origin") == route and screen.get("choice") in DECISIONS:
        return screen["choice"]
    return "yes" if match == 1 else ""


def validate_routes(payload, uid, tasks):
    if payload["uid"] != uid:
        raise ValueError("Evidence version mismatch")
    for iid, rule in payload.get("screen", {}).items():
        origin = rule.get("origin")
        extension = (tasks.get(iid), origin, rule.get("choice")) in {
            ("L4Q63", "error", "no"), ("L5Q33", "unbound", "yes")
        } and rule.get("rule") == "constraints" and rule.get("case_at")
        if (
            rule.get("choice") not in DECISIONS
            or (origin not in {"different", "null", "no_code", "qa", "no_reference"} and not extension)
            or (rule["origin"] == "no_reference" and rule.get("rule") != "constraints")
            or payload["groups"].get(iid) != rule["origin"]
        ):
            raise ValueError("Inconsistent rule and review group")
