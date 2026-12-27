"""Compute the rule baseline and adjudicated score for each outcome."""

from collections import Counter

from audit.v2.review_service import DECISIONS, automatic_choice

SCORES = {"yes": 1, "no": 0}
ROUTES = {
    "qa": 'No direct QA answer available for comparison',
    "previous": 'Only the previous implementation is available',
    "no_code": 'No complete program could be verified for this turn',
    "different": 'The examples differ and the task checks are inconclusive',
    "null": 'The meaning of an empty result is unclear',
    "no_reference": 'No unique target or testable constraint',
    "summary": 'Incomplete output',
    "interface": 'Different calling convention',
    "unbound": 'Unbound argument',
    "matched": 'Examples agree but the additional checks are inconclusive',
    "error": 'Unresolved execution error',
    "version": 'Check the library version',
    "unverified_api": 'Check the interface',
}


def rule_result(route, screen=None):
    """An abstention scores zero only for the strict binary rule baseline."""
    if route == "length":
        return {
            "rule_state": "fail",
            "strict": 0,
            "rule": "length",
            "reason": 'Final output limit reached. Counted as a failure.',
        }
    if screen and (screen["origin"] != route or screen["choice"] not in DECISIONS):
        raise ValueError("Invalid or stale screen")
    # Intentionally pass no reviewer record, even if a reviewer has overridden the result.
    choice = automatic_choice({}, int(route == "pass"), route, screen)
    if not choice:
        return {"rule_state": "insufficient", "strict": 0, "rule": route, "reason": ROUTES[route]}
    rule = screen["rule"] if screen else route
    reason = (
        screen["reason"]
        if screen
        else ('All examples match the reference' if choice == "yes" else 'Confirmed runtime API error')
    )
    return {
        "rule_state": "pass" if choice == "yes" else "fail",
        "strict": SCORES[choice],
        "rule": rule,
        "reason": reason,
    }


def adjudicate(rule, event):
    """Reproduce the manual queue without treating unanswered items as human negatives."""
    manual = SCORES.get(event.get("choice"))
    if rule["rule"] == "length":
        return {"manual": None, "hybrid": 0, "source": "length"}
    if manual is not None:
        return {"manual": manual, "hybrid": manual, "source": "human"}
    if event.get("choice") or event.get("flag") or event.get("note"):
        return {"manual": None, "hybrid": None, "source": "reserved"}
    if rule.get("board_state", rule["rule_state"]) == "insufficient":
        return {"manual": None, "hybrid": None, "source": "pending"}
    return {"manual": None, "hybrid": rule.get("board_strict", rule["strict"]), "source": "automatic"}


def pair(rows, a, b):
    cell = Counter((r[a], r[b]) for r in rows if r[a] is not None and r[b] is not None)
    n = sum(cell.values())
    left = cell[1, 0] + cell[1, 1]
    right = cell[0, 1] + cell[1, 1]
    hits = cell[0, 0] + cell[1, 1]
    chance = left * right + (n - left) * (n - right)
    return {
        "left": a,
        "right": b,
        "n": n,
        "both_yes": cell[1, 1],
        "left_only": cell[1, 0],
        "right_only": cell[0, 1],
        "both_no": cell[0, 0],
        "agreement": hits / n if n else None,
        "kappa": (n * hits - chance) / (n * n - chance) if n * n != chance else None,
    }


def counts(rows):
    state = Counter(r["rule_state"] for r in rows)
    src = Counter(r["source"] for r in rows)
    return {
        "n": len(rows),
        "passed": state["pass"],
        "failed": state["fail"],
        "insufficient": state["insufficient"],
        "insufficient_human_yes": sum(r["rule_state"] == "insufficient" and r["manual"] == 1 for r in rows),
        "insufficient_human_no": sum(r["rule_state"] == "insufficient" and r["manual"] == 0 for r in rows),
        "strict_rate": state["pass"] / len(rows),
        "board_passed": sum(r.get("board_strict", r["strict"]) for r in rows),
        "astra_system_rate": sum(r["astra_system"] for r in rows) / len(rows),
        "hybrid_rate": sum(r["hybrid"] == 1 for r in rows) / len(rows)
        if not (src["pending"] or src["reserved"])
        else None,
        "resolved_rate": 1 - state["insufficient"] / len(rows),
        "astra_system_yes": sum(r["astra_system"] for r in rows),
        "manual": src["human"],
        "automatic": src["automatic"],
        "reserved": src["reserved"],
        "pending": src["pending"],
        "length": src["length"],
        "hybrid_yes": sum(r["hybrid"] == 1 for r in rows),
        "hybrid_no": sum(r["hybrid"] == 0 for r in rows),
    }
