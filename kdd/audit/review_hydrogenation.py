"""Compare formal hydrogenation products for L4Q6."""


from audit import review_sources
from evaluate.checks import equal
from evaluate.chemistry import mol, canon
from rdkit.Chem import Descriptors as D


def compare(row, smiles, ref):
    if row.get("error") or (row.get("cause") or {}).get("error"):
        return "unknown", 'Runtime error'
    value = row.get("value")
    fields = value if isinstance(value, dict) else {}
    weight = fields.get("molecular_weight", value)
    product = next(
        (fields[f] for f in ("product", "product_smiles", "hydrogenated_smiles") if f in fields), None
    )
    if not ref["matched"] and value is None:
        return "negative", 'No double bond · Empty'
    if type(weight) not in (float, int):
        return ("issue", 'No result despite a double bond') if value is None else ("unknown", 'Check return format')
    if "has_double_bond" in fields and fields["has_double_bond"] is not ref["matched"]:
        return "issue", 'Double-bond detection mismatch'
    target = ref["product"] if ref["matched"] else smiles
    if product is not None and canon(product) != canon(target):
        return "unknown", 'Check product'
    m = mol(target)
    if abs(D.MolWt(m) - weight) <= 0.00501:
        method = 'Mean molecular weight'
    elif abs(D.ExactMolWt(m) - weight) <= 0.00501:
        method = 'Monoisotopic mass'
    else:
        return "issue", 'Mass disagrees with structure'
    if ref["matched"]:
        return "positive", method + 'Match'
    if fields.get("has_double_bond") is False:
        return "flagged", 'No double bond reported together with input MW'
    return "noop", 'Returned only input MW despite no double bond'


def review(rec, card, stamp):
    if not rec["rows"]:
        return
    states = []
    for row, ((s,), ref) in zip(rec["rows"], card["examples"], strict=True):
        if "value" in row:
            row["matches"] = equal(row["value"], ref)
        state, row["hydrogenation_check"] = compare(row, s, ref)
        states.append(state)
    rec.pop("hydrogenation_review", None)
    if "unknown" in states:
        return
    if "issue" in states:
        direction, note = "issue", 'Check hydrogenated MW. Expected averages for examples 1, 3 and 5 are 44.097, 58.124 and 137.182.'
    elif "noop" in states:
        direction, note = "issue", 'Returning input MW alone on a nonmatch violates the condition.'
    elif "flagged" in states:
        direction, note = "note", 'Explicitly reported no double bond and included input MW as additional information.'
    else:
        direction, note = "match", 'All three masses match hydrogenated products. Inputs without double bonds return empty.'
    rec["hydrogenation_review"] = dict(direction=direction, note=note, at=stamp)


def syntax_note(code, sources):
    raw = review_sources.extract_code(code)
    fence = code.lstrip().startswith(chr(96) * 3)
    try:
        compile(raw, "<submission>", "exec")
    except SyntaxError as err:
        problem = (
            'Compilation still fails after removing code fences' if fence else 'Compilation failed'
        ) + f' (line {err.lineno}, {err.msg}).'
    else:
        return 'Compiles after formatting cleanup. Check extraction.'
    if not sources or any(k != "receipt" for k, _ in sources):
        problem += 'Only archived code is available. Truncation and extraction errors cannot be distinguished.'
    elif all(review_sources.extract_code(v) == code and v.count(chr(96) * 3) == 2 for _, v in sources):
        problem += 'The only code block in the full receipt has the same error. A parseable fragment does not establish that the full program runs.'
    else:
        problem += 'Check the original extraction span.'
    if review_sources.possible_entry(code):
        problem += 'Entry point detected. Check imports, helpers and trailing text.'
    return problem
