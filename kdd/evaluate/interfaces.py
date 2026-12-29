"""Select a single calling convention from the task, Python source and inputs.

The same plan applies to every example. The selector never sees reference
outputs, execution results, model identities or reviewer decisions.
"""
import ast
import inspect
from dataclasses import dataclass


@dataclass
class Plan:
    args: list
    note: str
    conversion: str = ""


def convert_inputs(args, mode):
    """Create non-literal inputs inside the executing process."""
    if mode == "coordinates":
        import numpy as np
        return (args[0], *(np.asarray(x, dtype=float) for x in args[1:]))
    from rdkit import Chem
    if mode == "mol":
        return (Chem.MolFromSmiles(args[0]), *args[1:])
    if mode == "mol_list":
        return ([Chem.MolFromSmiles(s) for s in args[0]], *args[1:])
    if mode == "fingerprints":
        from rdkit.Chem import rdFingerprintGenerator
        fp = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
        return tuple(fp.GetFingerprint(Chem.MolFromSmiles(s)) for s in args)
    raise ValueError("Unknown input conversion")


def preparation(mode):
    if not mode:
        return ""
    return inspect.getsource(convert_inputs) + f"\nargs = convert_inputs(args, {mode!r})\n"


def _benzene(tree, fn, names, rows):
    if not all(len(a) in (1, 2) and a[0] == "c1ccccc1" for a in rows):
        return
    if not names or len(fn.args.defaults) != len(names):
        return
    if names[0] not in {"substituent", "substituent_smiles"} and not (
        names == ["input_data"] and "substituent_smiles = str(input_data)" in ast.unparse(fn)
    ):
        return
    if names[1:] not in ([], ["base_smiles"], ["positions"], ["num_substituents"]):
        return
    choices = {}
    default = fn.args.defaults[0]
    if isinstance(default, ast.Constant) and default.value == "methyl":
        for node in ast.walk(tree):
            if isinstance(node, ast.Dict):
                for k, v in zip(node.keys, node.values):
                    if isinstance(k, ast.Constant) and isinstance(v, ast.Constant):
                        if k.value in ("methyl", "fluoro", "chloro", "hydroxy", "hydroxyl"):
                            choices[v.value] = k.value
        if choices.get("C") != "methyl" or any(len(a) == 2 and a[1] not in choices for a in rows):
            return
    out = []
    for a in rows:
        if len(a) == 1:
            out.append(())
        else:
            group = choices.get(a[1], a[1])
            out.append((group, a[0]) if names[1:] == ["base_smiles"] else (group,))
    return Plan(out, "Benzene is fixed. Use the declared default or supply the requested substituent.")


def _table(rows, between):
    out = []
    for first, second, table in rows:
        rules = []
        if not isinstance(table, dict) or not table:
            return
        for key, bounds in table.items():
            if not isinstance(key, str) or not isinstance(bounds, (list, tuple)) or len(bounds) != 2:
                return
            if between:
                rules.append(dict(descriptor=key.lower(), operator="between", value=list(bounds)))
            else:
                for op, x in zip((">=", "<="), bounds):
                    rules.append(dict(descriptor=key.lower(), operator=op, threshold=x))
        out.append((first, second, rules))
    return Plan(out, "Express each inclusive interval as ordered descriptor tests.")


SINGLE = {"L1Q12", "L1Q27", "L1Q33", "L2Q14"}
LIBRARY = {"L5Q15", "L5Q16", "L5Q18", "L5Q32"}
BENZENE = {"L2Q9", "L2Q10", "L2Q11"}
TASKS = SINGLE | LIBRARY | BENZENE | {
    "L2Q6", "L2Q25", "L2Q50", "L2Q56", "L5Q4", "L5Q42", "L5Q48", "L5Q59", "L5Q61"
}


def resolve(key, stage, code, rows):
    if not rows or key not in TASKS:
        return
    try:
        tree = ast.parse(code)
    except (SyntaxError, ValueError, RecursionError):
        return
    fn = next((n for n in reversed(tree.body)
               if isinstance(n, ast.FunctionDef) and n.name == "level_function"), None)
    if not fn or fn.args.vararg or any(x is None for x in fn.args.kw_defaults):
        return
    params = fn.args.posonlyargs + fn.args.args
    names = [p.arg for p in params]
    required = len(names) - len(fn.args.defaults)
    if not names:
        return
    if key in BENZENE and stage == "P0":
        return _benzene(tree, fn, names, rows)
    body = ast.unparse(fn)
    literals = {x.value for x in ast.walk(fn) if isinstance(x, ast.Constant) and isinstance(x.value, str)}
    calls = {ast.unparse(x.func).split(".")[-1] for x in ast.walk(tree) if isinstance(x, ast.Call)}
    first = names[0]

    def accepts(n):
        return required <= n <= len(names)

    def width(n):
        return all(len(a) == n for a in rows)

    if stage == "P0" and key in SINGLE | LIBRARY:
        if "MolFromSmiles" in calls or not all(accepts(len(a)) for a in rows):
            return
        if not (calls & {"MolToSmiles", "MolToMolBlock", "Mol", "RWMol", "qed",
                        "CalcNumRotatableBonds", "HasSubstructMatch"} or "Chem.Mol" in body):
            return
        if key in SINGLE and first in ("mol", "molecule", "input_mol") and width(1):
            return Plan(rows, "Pass the input structure as an RDKit molecule.", "mol")
        if key in LIBRARY and first in ("molecules", "mols", "mol_list"):
            if key == "L5Q18":
                if not width(2) or names[1] not in ("smarts_list", "smarts_alert_list", "patterns"):
                    return
                if not all(isinstance(a[1], dict) for a in rows) or ".items()" in body or ".values()" in body:
                    return
                return Plan([(lib, list(alerts.values())) for lib, alerts in rows],
                            "Pass molecules and the SMARTS patterns in their original order.", "mol_list")
            if width(1):
                return Plan(rows, "Pass a list of RDKit molecules in input order.", "mol_list")
    if key == "L2Q6" and stage == "P0" and width(2):
        if accepts(2) and names[:2] in (["fingerprint1", "fingerprint2"], ["fp1", "fp2"]):
            if "MolFromSmiles" not in calls and ("GetNumBits" in body or "BitVect" in body):
                return Plan(rows, "Pass radius-2, 2048-bit Morgan fingerprints.", "fingerprints")
        if names == ["smiles_pair"]:
            return Plan([(tuple(a),) for a in rows], "Pass both SMILES as one ordered pair.")
    if key == "L2Q25" and stage == "P0" and width(3) and accepts(3) and "ndarray" in body and "isinstance" in calls:
        return Plan(rows, "Pass the two coordinate arrays in the original atom order.", "coordinates")
    if key == "L2Q56" and width(2) and accepts(2) and first in ("scaffold", "scaffold_smiles", "core"):
        if names[1] in ("molecules", "molecule_smiles_list", "smiles_list", "mols"):
            return Plan([(core, lib) for lib, core in rows], "Pass the scaffold before the molecule list.")
    if key == "L5Q4" and stage == "P0" and width(1) and accepts(1) and "smarts_patterns" in literals:
        return Plan([({"smarts_patterns": [p]},) for p, in rows], "Supply the SMARTS as a single required pattern.")
    if key == "L5Q42" and stage == "P0" and width(1) and accepts(1):
        if first in {"data", "input_data"} and "fragment_library" in literals and not literals & {"core_smiles", "seed_smiles", "seeds"}:
            return Plan([({"fragment_library": pool},) for pool, in rows], "Supply the fragment library by field name.")
    if key == "L5Q48" and width(2) and accepts(1):
        if stage == "P1" and {"name", "pattern"} <= literals and len(names) == 1:
            return Plan([({"name": name, "pattern": p},) for name, p in rows],
                        "Pass both the pharmacophore name and the supplied two-dimensional pattern.")
        if stage == "P0" and first == "pharmacophore" and len(names) > 1 and names[1] in {
            "library", "candidates", "candidate_smiles", "molecules"
        } and "MolFromSmarts" in code:
            return Plan([(p,) for _, p in rows], "Pass the SMARTS. Use the function's own candidate generator.")
    if key == "L2Q50" and stage == "P2" and width(1) and required == 2 and names[1] == "reference_matrix":
        # An identity matrix is independent of all similarities, including duplicate off-diagonal entries.
        return Plan([(xs, [[int(i == j) for j in range(len(xs))] for i in range(len(xs))])
                     for xs, in rows], "Compare against the identity matrix, retaining duplicate rows.")
    if key in {"L5Q59", "L5Q61"} and stage == "P2" and width(3) and required == 3:
        if {"operator", "descriptor"} <= literals:
            if names[2] == "rule_table" and "threshold" in literals:
                return _table(rows, False)
            if names[2] == "screening_rules" and {"between", "value"} <= literals:
                return _table(rows, True)
