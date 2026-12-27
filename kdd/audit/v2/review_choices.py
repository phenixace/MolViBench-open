"""Reproduce L5Q33 and L5Q37 using the candidate's own interface, method and clustering."""

import ast
import hashlib

from rdkit.Chem import Descriptors as D

from audit.v2.review_constraints import canonical, molecule, require
from audit.v2 import review_outputs as base
from audit.v2.review_service import encode

TRACE = r"""
calls=[]
def capture(fn,name,*a,**kw):
    result=fn(*a,**kw)
    if name in ('ClusterData','fit_predict'):
        calls.append([name,tidy(result)])
    elif a and isinstance(a[0],Chem.Mol) and len(calls)<120:
        calls.append([name,Chem.MolToSmiles(a[0]),float(result)])
    return result
def caught():
    exc=sys.exc_info()[1]
    if type(exc)==AttributeError and len(calls)<120:
        calls.append(['AttributeError',str(exc)[:140]])
space['_capture_mvb']=capture
space['_caught_mvb']=caught
class Observe(ast.NodeTransformer):
    def visit_ExceptHandler(self,node):
        self.generic_visit(node)
        node.body.insert(0,ast.parse('_caught_mvb()').body[0])
        return node
    def visit_Call(self,node):
        self.generic_visit(node)
        name=getattr(node.func,'attr',getattr(node.func,'id',''))
        if name not in {'ClusterData','fit_predict','qed','_calc_qed','MolLogP'}:return node
        return ast.copy_location(ast.Call(func=ast.Name(id='_capture_mvb',ctx=ast.Load()),args=[node.func,ast.Constant(name),*node.args],keywords=node.keywords),node)
"""
WORKER = (
    base.WORKER.replace("\nout=[]", "\n" + TRACE + "\nout=[]")
    .replace(
        'compile(source,"<candidate>","exec")',
        'compile(ast.fix_missing_locations(Observe().visit(ast.parse(source))),"<candidate>","exec")',
    )
    .replace("value=tidy(run(func", "calls.clear(); value=tidy(run(func")
    .replace("else:out.append(dict(value=value))", "else:out.append(dict(value=value,events=calls.copy()))")
)
MINIMA = ((0, 40), (1.15, 40), (0, 90), (1.15, 90))


def signature(src):
    return hashlib.sha256(src.encode()).hexdigest()


def plan(k, src):
    (fn,) = [f for f in ast.parse(src).body if isinstance(f, ast.FunctionDef) and f.name == "level_function"]
    pos = fn.args.posonlyargs + fn.args.args
    if k == "L5Q33":
        if (
            [p.arg for p in pos[1:]] == ["logp_threshold", "mw_threshold"]
            and not fn.args.defaults
            and all(op in src for op in ("logp >= logp_threshold", "mw >= mw_threshold"))
        ):
            return "minima"
        return
    if k == "L5Q37":
        if len(pos) - len(fn.args.defaults) == 1:
            return "default"
        if len(pos) == 2 and pos[1].arg in {"k", "num_clusters", "n_clusters"}:
            return "mol_k" if f"Chem.MolToSmiles(mol) for mol in {pos[0].arg}" in src else "k"


def table(title, columns, rows, note=""):
    return {"title": title, "columns": columns, "rows": rows, "note": note}


def groups_for(events, lib):
    from collections import Counter

    (entry,) = [v for v in events if v[0] in ("fit_predict", "ClusterData")]
    name, raw = entry
    if name == "fit_predict":
        require(len(raw) == len(lib) and all(type(x) is int and x >= 0 for x in raw))
        groups = [[i for i, x in enumerate(raw) if x == label] for label in sorted(set(raw))]
    else:
        groups = raw
    require(groups and all(groups) and sorted(i for g in groups for i in g) == list(range(len(lib))))
    qed = [e for e in events if e[0] in ("qed", "_calc_qed")]
    names = [canonical(e[1]) for e in qed]
    require(Counter(names) == Counter(lib))
    require(all(abs(D.qed(molecule(s)) - v) < 1e-7 for _, s, v in qed))
    return groups


def selected(v):
    if isinstance(v, str):
        return canonical(v), None, None, None
    if isinstance(v, dict):
        return canonical(v["smiles"]), v["qed"], v["cluster_size"], None
    s, idx, score = v
    return canonical(s), score, None, idx


def clusters(data, src):

    require("Morgan" in src and ("qed" in src or "_calc_qed" in src))
    tables = []
    for n, ((inputs,), row) in enumerate(zip(data["inputs"], data["results"], strict=True), 1):
        lib = [canonical(s) for s in inputs]
        groups = groups_for(row["events"], lib)
        chosen = [selected(v) for v in row["value"]]
        if len(chosen) != len(groups):
            return None, (
                "no",
                f'Example {n} formed {len(groups)} clusters but returned {len(chosen)} items. Select one highest-QED member per cluster.',
            )
        qeds = [D.qed(molecule(s)) for s in lib]
        results = []
        for g in groups:
            best = max(qeds[i] for i in g)
            top = {lib[i] for i in g if abs(qeds[i] - best) < 1e-9}
            matches = [j for j, (s, score, size, label) in enumerate(chosen) if s in top]
            require(matches)
            s, score, size, label = chosen.pop(matches[0])
            if score is not None:
                require(abs(score - best) <= 0.000051)
            if size is not None:
                require(size == len(g))
            if label is not None:
                require(any(e[0] == "fit_predict" and e[1][g[0]] == label for e in row["events"]))
            results.append([", ".join(map(str, g)), s, round(best, 6)])
        tables.append(
            table(
                'Verified against actual clusters',
                ['Member indices', 'Representative', 'Highest QED'],
                results,
                'Zero-based indices. Any joint maximum is valid.',
            )
        )
    counts = ", ".join(str(len(t["rows"])) for t in tables)
    reason = f'P0 allows a chosen cluster count. Replay yielded {counts} clusters respectively with one highest-QED member each.'
    return {"hint": reason, "tables": tables}, ("yes", reason)


def analyze(k, r, src):
    data = r["choice_checks"]
    mode = data["kind"]
    require(data["source"] == signature(src) and plan(k, src) == mode and r.get("source") == "P0")
    inputs = base.cases(k, 42, "P0")
    params = MINIMA if mode == "minima" else [(3,)] if mode in ("k", "mol_k") else [()]
    require(encode(data["inputs"]) == encode([(x, *args) for (x,) in inputs for args in params]))
    rows = data["results"]
    require(len(rows) == len(data["inputs"]))
    if mode == "minima":
        tables = []
        for j, (lib,) in enumerate(inputs):
            summary = []
            for h, (l, m) in enumerate(MINIMA):
                row = rows[j * len(MINIMA) + h]
                expected = [s for s in lib if D.MolLogP(molecule(s)) >= l and D.MolWt(molecule(s)) >= m]
                require(
                    row["value"] == []
                    and len(row["events"]) == len(lib)
                    and all(
                        e[0] == "AttributeError" and "has no attribute 'CalcExactLogP'" in e[1]
                        for e in row["events"]
                    )
                )
                summary.append([l, m, len(expected), 0, len(lib)])
            tables.append(
                table(
                    'Provided both declared lower bounds',
                    ["LogP ≥", "MW ≥", 'Expected', 'Selected', 'Errors'],
                    summary,
                    'Every molecule triggered AttributeError at AllChem.CalcExactLogP and was skipped.',
                )
            )
        require(any(v[2] for t in tables for v in t["rows"]))
        reason = 'P0 leaves cutoffs open. All eight tests with lower bounds returned empty lists. The nonexistent AllChem.CalcExactLogP caused each molecule to be skipped.'
        return {"hint": reason, "tables": tables}, ("no", reason)
    if mode == "mol_k":
        require(
            all(
                z["value"] is None
                and any(
                    e[0] == "AttributeError" and "has no attribute 'Crippen'" in e[1] for e in z["events"]
                )
                for z in rows
            )
        )
        require("qed_values.append(Chem.Crippen.MolLogP(mol))" in src and "qed_values[i]" in src)
        reason = 'The cluster count is open. With a Mol list and n_clusters=3 all three calls returned None because Chem.Crippen was unavailable. Selection also used MolLogP for QED.'
        return {
            "hint": reason,
            "tables": [
                table(
                    'Extra test · RDKit Mol list',
                    ['Clusters', 'Observed', 'Error'],
                    [[3, "None", "AttributeError · Chem.Crippen"]],
                )
                for _ in rows
            ],
        }, ("no", reason)
    require(mode == "default" and [z["value"] for z in rows] == [z["value"] for z in r["rows"]])
    return clusters(data, src)


def assess(k, r, src):
    try:
        return analyze(k, r, src)
    except (ValueError, KeyError, TypeError, AttributeError, IndexError, RuntimeError, SyntaxError):
        return None, None
