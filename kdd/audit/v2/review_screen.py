"""Screen execution evidence and optional source receipts."""


from audit.v2 import review_sources, review_equivalence, review_constraints

NOTES = {
    "syntax": 'The single Python block in the original P0 reply matches the archive. An import or assignment syntax error prevents compilation.',
    "blank": 'No recoverable P0 entry point in the visible receipt, including empty, filtered or incomplete replies.',
    "malformed": 'P0 fails to compile and no usable entry point was found in the visible reply or extracted fragments.',
    "entry": 'No usable level_function in the visible P0 reply.',
    "validator": 'All examples and cross-example constraints passed task checks.',
    "molecules": 'Checked structures, stereochemistry, multiplicity and product grouping. Equivalent SMILES and singleton wrappers are allowed.',
    "fields": 'Checked requested values or fields including tolerances, ordering and atom indices.',
    "templates": 'Checked products and applied the returned reaction template to extra inputs.',
    "scaffold": 'Verified the MCS on every input. Accept matching SMARTS or a connected match with equal atom and bond counts.',
    "standalone": 'The reply contains a single comparable value or structure verified against the reference.',
    "runtime": 'Every example caught the same exception and returned None. Interface and version ambiguities were excluded.',
    "reaction": 'The reaction template failed to parse in every example and the exception handler returned None.',
    "no_result": 'Every valid example reached the no-product branch despite a required single-step product.',
}
VERSION = "review-screen-1"


def null_rule(k, s, r, c, source):
    if s != "P0" or r["source"] != s or c["pending"] or not r.get("binding", {}).get("comparable", True):
        return ""
    rows = r["rows"]
    if (
        len(rows) < 2
        or len(rows) != len(c["examples"])
        or any(
            "error" in row or row.get("value", False) is not None or expected is None
            for row, (_, expected) in zip(rows, c["examples"])
        )
    ):
        return ""
    causes = [row.get("cause", {}) for row in rows]
    if all(x.get("kind") == "caught" and x.get("error", {}).get("line", 0) > 0 for x in causes):
        errors = [x["error"] for x in causes]
        if len({(e["line"], e["type"]) for e in errors}) != 1:
            return ""
        typ = errors[0]["type"]
        messages = [e["message"] for e in errors]
        if typ in ("NameError", "UnboundLocalError") or (
            typ == "TypeError" and all(m == "'module' object is not callable" for m in messages)
        ):
            return "runtime"
        if typ == "ValueError" and all(m.startswith("ChemicalReactionParserException") for m in messages):
            # Never fault a possibly differently packaged user-supplied SMARTS template.
            if k in {
                "L3Q1",
                "L3Q2",
                "L3Q3",
                "L3Q4",
                "L3Q5",
                "L3Q6",
                "L3Q7",
                "L3Q8",
                "L3Q9",
                "L3Q10",
                "L3Q11",
                "L3Q12",
                "L3Q14",
                "L3Q15",
                "L3Q18",
                "L3Q60",
                "L3Q61",
                "L3Q62",
            }:
                return "reaction"
    if k in {
        "L3Q1",
        "L3Q2",
        "L3Q3",
        "L3Q7",
        "L3Q8",
        "L3Q9",
        "L3Q10",
        "L3Q12",
        "L3Q14",
        "L3Q15",
        "L3Q18",
        "L3Q60",
        "L3Q62",
    }:
        lines = source.splitlines()
        if all(
            x.get("kind") == "none"
            and x.get("branch", [None])[0] == "if"
            and 0 < x["branch"][1] <= len(lines)
            and lines[x["branch"][1] - 1].strip()
            in ("if not products:", "if not products or len(products) == 0:")
            for x in causes
        ):
            return "no_result"
    return ""


def propose(items, groups, cards, records, body, constraints_only=False, *, receipts=None):
    broken = {i: body(i)["answer"] for i, e in items.items() if groups[i] == "no_code" and e["turn"] == "P0"}
    receipts = receipts or {}
    decisions = {}
    for i, e in items.items():
        k, s = e["task"], e["turn"]
        base = groups[i]
        if base not in ("different", "null", "qa", "no_code", "no_reference"):
            continue
        r, c = records[i], cards[k + "/" + s]
        choice, rule = "", ""
        if base == "no_code" and i in broken and "invalid syntax" in r.get("reason", ""):
            if review_sources.confirmed_syntax(broken[i], receipts.get(i)):
                decisions[i] = dict(origin=base, rule="syntax", choice="no", reason=NOTES["syntax"])
                continue
        if constraints_only:
            if base in ("different", "null", "no_reference") and k in review_constraints.TASKS:
                add_constraint(decisions, i, base, k, s, r, c, body(i)["answer"])
            continue
        if base == "no_code" and i in broken and review_sources.unusable(broken[i], receipts.get(i)):
            choice = "no"
            rule = (
                "blank"
                if not broken[i].strip()
                else "malformed"
                if r["reason"].startswith('Compilation failed')
                else "entry"
            )
        elif base == "null":
            rule = null_rule(k, s, r, c, body(i)["answer"])
            if rule:
                choice = "no"
        elif base == "different":
            rule = review_equivalence.equivalent(k, s, r, c)
            if rule:
                choice = "yes"
        elif base == "qa" and len(c["examples"]) == 1:
            choice = review_equivalence.answer(k, body(i)["answer"], c["examples"][0][1])
            if choice:
                rule = "standalone"
        if choice:
            decisions[i] = dict(origin=base, rule=rule, choice=choice, reason=NOTES[rule])
        elif base in ("different", "null", "no_reference") and k in review_constraints.TASKS:
            add_constraint(decisions, i, base, k, s, r, c, body(i)["answer"])
    return decisions


def add_constraint(decisions, i, base, k, s, r, c, src):
    result = review_constraints.propose(k, s, r, c, src)
    if result:
        choice, note = result
        decisions[i] = dict(origin=base, rule="constraints", choice=choice, reason=note)
