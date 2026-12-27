"""Verify molecule-level selection flags and declared P0 CNS screens against complete runs."""

import ast
import operator
from collections import Counter

from rdkit import Chem

from audit.v2.review_assist import ERRORS, prop
from audit.v2.review_casework import fields
from audit.v2.review_constraints import canonical, close, molecule, require
from audit.v2.review_five import filters
from audit.v2.review_l5 import check_prop, fold, smi

FLAGS = {
    "keep",
    "passes",
    "passed",
    "pass",
    "selected",
    "passlipinski",
    "passeslipinski",
    "passro5",
    "ro5pass",
    "passcns",
    "cnspass",
    "passescnsrules",
}
DESCRIPTORS = {"mw", "logp", "tpsa", "hbd", "hba", "rot"}
SYMBOL = {operator.le: "≤", operator.lt: "<", operator.ge: "≥", operator.gt: ">"}


def has_flags(rows):
    """A failed mask check must never fall back to treating all rows as selected."""
    return any(
        type(row) is bool
        or isinstance(row, list)
        and len(row) == 2
        and type(row[1]) is bool
        or isinstance(row, dict)
        and FLAGS.intersection(fields(row))
        for result in rows
        if isinstance(result.get("value"), list)
        for row in result["value"]
    )


def selected(lib, values, *, masks_only=False):
    """Normalize full masks or molecule-tagged results, retaining multiplicities."""
    require(isinstance(values, list))
    if values and all(type(x) is bool for x in values):
        require(len(values) == len(lib))
        return Counter(canonical(s) for s, b in zip(lib, values, strict=True) if b)
    flags = []
    for row in values:
        if isinstance(row, dict):
            data = fields(row)
            choice = [data[key] for key in FLAGS.intersection(data)]
            require(len(choice) <= 1)
            if choice:
                require(type(choice[0]) is bool)
                if "ispains" in data:
                    require(data["ispains"] is not choice[0] and type(data["ispains"]) is bool)
                flags.append(choice[0])
        elif isinstance(row, list) and len(row) == 2 and type(row[1]) is bool:
            flags.append(row[1])
    structures = [smi(row) for row in values]
    if not flags:
        require(not masks_only and all(isinstance(row, str) for row in values))
        return Counter(structures)
    require(len(flags) == len(values))
    # A table containing only hits may omit the negatives. Otherwise require
    # the complete input multiset, even for a row labelled False.
    if not all(flags):
        require(Counter(structures) == Counter(map(canonical, lib)))
    for row, s in zip(values, structures, strict=True):
        if isinstance(row, dict):
            data = fold(row)
            require(data.get("valid", True) is True)
            if "input" in data:
                require(canonical(data["input"]) == s)
            for key in DESCRIPTORS:
                check_prop(data, s, key)
    return Counter(s for s, ok in zip(structures, flags, strict=True) if ok)


def parse_only(src):
    """Recognize a validity check that appends every molecule returned by the parser."""
    tree = ast.parse(src)
    calls = [x for x in ast.walk(tree) if isinstance(x, ast.Call)]
    names = [getattr(x.func, "attr", getattr(x.func, "id", None)) for x in calls]
    if not (
        names.count("MolFromSmiles") == names.count("append") == 1
        and set(names) <= {"MolFromSmiles", "append", "print"}
    ):
        return False
    branches = [n for n in ast.walk(tree) if isinstance(n, (ast.If, ast.IfExp, ast.comprehension, ast.While))]
    if len(branches) != 1 or not isinstance(branches[0], ast.If):
        return False
    check = branches[0]
    if not (
        isinstance(check.test, ast.Compare)
        and len(check.test.ops) == 1
        and isinstance(check.test.ops[0], ast.IsNot)
        and isinstance(check.test.comparators[0], ast.Constant)
        and check.test.comparators[0].value is None
        and isinstance(check.test.left, ast.Name)
    ):
        return False
    name = check.test.left.id
    return any(
        isinstance(n, ast.Assign)
        and len(n.targets) == 1
        and getattr(n.targets[0], "id", None) == name
        and n.value is calls[names.index("MolFromSmiles")]
        for n in ast.walk(tree)
    ) and any(
        isinstance(n, ast.Call)
        and getattr(n.func, "attr", "") == "append"
        and len(n.args) == 1
        and getattr(n.args[0], "id", "") == name
        for n in ast.walk(check)
    )


def table_rules(src):
    """Only literal CNS bounds applied by explicit reject-on-exceed or range checks."""
    tree = ast.parse(src)
    (table,) = [
        ast.literal_eval(n.value)
        for n in ast.walk(tree)
        if isinstance(n, ast.Assign)
        and len(n.targets) == 1
        and getattr(n.targets[0], "id", None) == "CNS_RULES"
    ]
    require(isinstance(table, dict))
    aliases = {
        "MW": "mw",
        "LogP": "logp",
        "HBD": "hbd",
        "HBA": "hba",
        "RotB": "rot",
        "TPSA": "tpsa",
        "Charge": "charge",
        "NplusO": "npluso",
    }
    clauses = []
    if all(type(x) in (float, int) for x in table.values()):
        for n in ast.walk(tree):
            if not isinstance(n, ast.If) or not isinstance(n.test, ast.Compare):
                continue
            test = n.test
            if len(test.ops) != 1 or not isinstance(test.ops[0], ast.Gt):
                continue
            rhs = test.comparators[0]
            if not isinstance(rhs, ast.Subscript) or getattr(rhs.value, "id", None) != "CNS_RULES":
                continue
            key = ast.literal_eval(rhs.slice)
            require(isinstance(test.left, ast.Name) and test.left.id.lower() == key.lower())
            require(
                len(n.body) == 1
                and isinstance(n.body[0], ast.Return)
                and ast.literal_eval(n.body[0].value) is False
            )
            clauses.append((aliases[key], operator.le, table[key]))
        require({k for k, _, _ in clauses} == {aliases[k] for k in table})
    else:
        require(
            any(
                isinstance(n, ast.For)
                and ast.unparse(n.iter) == "CNS_RULES.items()"
                and any(
                    isinstance(y, ast.If) and ast.unparse(y.test) == "val < lo or val > hi"
                    for y in ast.walk(n)
                )
                for n in ast.walk(tree)
            )
        )
        for key, (low, high) in table.items():
            require(type(low) in (float, int) and type(high) in (float, int) and low <= high)
            clauses.extend([(low, operator.le, aliases[key]), (aliases[key], operator.le, high)])
    return clauses


def metric(s, key):
    if type(key) in (int, float):
        return key
    if key == "charge":
        return Chem.GetFormalCharge(molecule(s))
    if key == "npluso":
        return sum(a.GetAtomicNum() in (7, 8) for a in molecule(s).GetAtoms())
    return prop(s, key)


def cns(src, batches):
    total = sum(len(lib) for lib, _ in batches)
    selections = [selected(lib, v) for lib, v in batches]
    if parse_only(src) and all(
        Counter(map(canonical, lib)) == got for (lib, _), got in zip(batches, selections, strict=True)
    ):
        j = max(range(len(batches[0][0])), key=lambda i: prop(batches[0][0][i], "mw"))
        example = batches[0][0][j]
        return (
            "no",
            (
                f"Only SMILES parsing is checked. All {total} items pass without CNS filters, including example 1 index {j} (MW {prop(example, 'mw'):.2f}, LogP {prop(example, 'logp'):.2f})."
            ),
        )
    try:
        clauses = filters(src, expanded=True)
    except ValueError:
        clauses = table_rules(src)
    keys = {z for a, _, b in clauses for z in (a, b) if type(z) == str}
    # Sufficient witnesses, not required definitions of a CNS filter.
    require(keys <= DESCRIPTORS | {"charge", "npluso"} and {"mw", "logp", "hbd"} <= keys and len(keys) >= 5)
    require({"tpsa", "hba"} & keys)
    require(all(op in SYMBOL for _, op, _ in clauses))
    require(any(a == "mw" and op in (operator.lt, operator.le) and 0 < b <= 500 for a, op, b in clauses))
    require(any(a == "logp" and op in (operator.lt, operator.le) and b <= 5 for a, op, b in clauses))

    def decision(s):
        return [op(metric(s, a), metric(s, b)) for a, op, b in clauses]

    kept = []
    for (lib, v), got in zip(batches, selections, strict=True):
        expected = Counter(canonical(s) for s in lib if all(decision(s)))
        require(got == expected)
        kept.append(sum(expected.values()))
        for row in v:
            if not isinstance(row, dict):
                continue
            d = fold(row)
            s = smi(row)
            tests = decision(s)
            if "cnsscore" in d:
                require(d["cnsscore"] == sum(tests))
            if "nviolations" in d:
                require(d["nviolations"] == tests.count(False))
            if "violations" in d:
                require(len(d["violations"]) == tests.count(False))
            for key in ("charge", "npluso"):
                if key in d:
                    require(close(d[key], metric(s, key), 0))
    require(
        0 < sum(kept) < total and any(0 < n < len(lib) for n, (lib, _) in zip(kept, batches, strict=True))
    )
    names = {
        "mw": "MW",
        "logp": "LogP",
        "hbd": "HBD",
        "hba": "HBA",
        "tpsa": "TPSA",
        "rot": "RotB",
        "npluso": "N+O",
        "charge": 'Charge',
    }

    def show(z):
        return names[z] if isinstance(z, str) else f"{z:g}"

    formula = ", ".join(f"{show(a)}{SYMBOL[op]}{show(b)}" for a, op, b in clauses)
    return "yes", f'Applied the declared P0 {formula} to {total} entries. Selections per set {kept}. Structures and reported values match.'


def verify(q, src, args, rows, eligible):
    """Abstain if the representation, criteria, or output cannot be verified."""
    try:
        batches = [(lib, row["value"]) for (lib,), row in zip(args, rows, strict=True)]
        require(len(batches) >= 2 and all(lib for lib, _ in batches))
        if q == 19:
            return cns(src, batches)
        if q == 11 and all(v == [] for _, v in batches):
            # No convention allowing a violation can remove a zero-violation molecule.
            witness = next(s for s in batches[0][0] if eligible(q, s))
            return "no", f'Example 1, {witness} meets all four conditions but is missing. All original and extra tests returned empty lists.'
        kept = []
        for lib, v in batches:
            require(selected(lib, v, masks_only=True) == Counter(canonical(s) for s in lib if eligible(q, s)))
            kept.append(sum(eligible(q, s) for s in lib))
        total = sum(len(lib) for lib, _ in batches)
        require(0 < sum(kept) < total)
        label = 'All four Lipinski criteria' if q == 11 else 'The requested filters'
        return "yes", f'{label} checked across {total} items. Verified structures and flags. Selected per set {kept}.'
    except ERRORS:
        return None
