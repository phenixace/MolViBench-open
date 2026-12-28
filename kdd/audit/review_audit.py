"""Recheck conditional tasks and pipelines against examples and controls."""


from audit import review_analogues, review_casework, review_challenges, review_constraints, review_equivalence, review_halogen, review_l5, review_stress
from audit.review_service import automatic_choice
from audit.review_sources import extract_code
from evaluate import conditional
from evaluate.catalog import cases
from evaluate.scaffold_controls import needs_control


def rerun(k, stage, rec, card, answer):
    if not rec.get("rows") or rec.get("source") != stage:
        return
    for check in (review_casework.propose, review_constraints.propose):
        result = check(k, stage, rec, card, answer)
        if result:
            return result
    match = review_equivalence.equivalent(k, stage, rec, card)
    if match:
        return "yes", match


def recheck(i, k, s, r, c, answer, previous=None):
    """Return evidence independently of any route, model, judge or label."""
    q = int(k[3:])
    level = k[:2]
    src = answer if s == "P0" else extract_code(answer)
    earlier = rerun(k, s, r, c, answer)
    # Matching example values alone cannot establish a scaffold-based split.
    if needs_control(k, s) and earlier and earlier[0] == "yes":
        earlier = None
    more = None
    challenge = None
    detail = None
    score_error = None
    if r.get("source") == s and r.get("rows") and src:
        more = review_challenges.read(i, k, s, src, r)
        if more:
            challenge = review_stress.assess(k, s, src, more, cases(k, 42, s), examples=c.get("examples"))
            if k == "L5Q44" and more["added"] and not (challenge and challenge[0] == "no"):
                challenge = review_halogen.verify(s, src, list(cases(k, 42, s)) + more["added"], more["rows"])
        if level == "L5":
            detail = review_l5.examine(q, s, r, c, answer)
            if q == 28 and not r.get("unbound") and not r.get("reason"):
                original = list(cases(k, 42, s))
                if len(original) == len(r["rows"]) and r.get("binding", {}).get("comparable", True):
                    score_error = review_analogues.reported_sa(original, r["rows"])
    # Counterexamples override a weaker check on the original examples.
    for check in (score_error, challenge, detail):
        if check and check[0] == "no":
            return check, earlier, bool(more)
    if earlier and earlier[0] == "no":
        return None, earlier, bool(more)
    if (
        r.get("unbound")
        or r.get("reason")
        or any((x or {}).get("unverified") for x in r.get("return_meta", []))
    ):
        return None, earlier, bool(more)
    if detail:
        if k == "L5Q37" and s == "P1" and not review_l5.retained_groups(previous, r):
            return None, earlier, bool(more)
        if s == "P0" and review_challenges.extras(k, s) and not (more and challenge):
            return None, earlier, bool(more)
        return detail, earlier, bool(more)
    # Supplemental positives need every example, including the original ones.
    # A positive on the first-turn objective alone cannot establish later preferences.
    sufficient = (
        (q in conditional.RULES or q in (10, 48, 53, 67, 70, 75))
        if level == "L4"
        else q in (2, 9, 11, 12, 13, 14, 15, 16, 17, 18, 19, 21, 22, 28, 35, 39)
    )
    if (
        challenge
        and ((s == "P0" and sufficient) or (k == "L5Q44" and s in ("P0", "P1")))
        and r.get("binding", {}).get("comparable", True)
        and not r.get("binding", {}).get("summary")
        and all(
            review_casework.clean(row) or (k == "L5Q44" and s == "P0" and review_halogen.empty_return(row))
            for row in r["rows"]
        )
    ):
        return challenge, earlier, True
    return None, earlier, bool(more)


def change(group, previous, proposal, stamp):
    if not proposal or group in ("no_code", "api_fail", "length"):
        return
    old = automatic_choice({}, int(group == "pass"), group, previous)
    choice, reason = proposal
    fresh_control = (
        old == choice == "no" and reason.startswith('Charged negative control') and not previous.get("charge_verified")
    )
    if (old == choice or old == "no") and not fresh_control:
        return
    if group not in {"different", "null", "no_reference"}:
        if group not in ("summary", "pass"):
            return
        group = "different"
    change = {
        "origin": group,
        "choice": choice,
        "reason": reason,
        "rule": "constraints",
        "case_at": stamp,
        "audit_l45": True,
    }
    if reason.startswith('Charged negative control'):
        change["charge_verified"] = True
    return change
