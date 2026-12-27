"""L4Q69. Collect calls in isolation, verify declared substitution ranges and rank by standard SA."""

import ast
import hashlib
from functools import lru_cache

from rdkit import Chem, rdBase
from rdkit.Chem import Descriptors as D

from audit.v2.review_constraints import canonical, require
from audit.v2 import review_outputs as base
from evaluate.v2.final_tasks import score_sa

KEY = "L4Q69"
TRACE = r"""
events={}
def observe(fn,name,*a,**kw):
    value=fn(*a,**kw)
    try:
        if a and isinstance(a[0],Chem.Mol) and len(events)<350 and type(value) in (int,float):
            smi=Chem.MolToSmiles(Chem.RemoveHs(Chem.Mol(a[0])))
            if len(smi)<160:events.setdefault(smi,{})[name]=value
    except Exception:pass
    return value
space['_mvb_observe_sa']=observe
class Observe(ast.NodeTransformer):
    def visit_Call(self,node):
        self.generic_visit(node)
        name=getattr(node.func,'attr',getattr(node.func,'id',''))
        if name not in {'MolWt','MolLogP','NumHDonors','NumHAcceptors','CalcNumHBD','CalcNumHBA','calculateScore'}:return node
        return ast.copy_location(ast.Call(func=ast.Name(id='_mvb_observe_sa',ctx=ast.Load()),args=[node.func,ast.Constant(name),*node.args],keywords=node.keywords),node)
"""
WORKER = (
    base.WORKER.replace("\nout=[]", "\n" + TRACE + "\nout=[]")
    .replace(
        'compile(source,"<candidate>","exec")',
        'compile(ast.fix_missing_locations(Observe().visit(ast.parse(source))),"<candidate>","exec")',
    )
    .replace("value=tidy(run(func", "events.clear(); value=tidy(run(func")
    .replace("else:out.append(dict(value=value))", "else:out.append(dict(value=value,events=events.copy()))")
)


def parsed(answer, stage):
    return answer if stage == "P0" else base.extract_code(answer)


def signature(src):
    return hashlib.sha256(src.encode()).hexdigest()


def tied_equivalent(old, new):
    # A set iteration may choose another subset of the equal-scoring winners.
    # Preserve both and check completeness of the archived output separately.
    if not (isinstance(old, list) and isinstance(new, list) and len(old) == len(new) == 3):
        return False
    try:
        scores = [score_sa(canonical(row["smiles"])) for row in old + new]
        return (
            max(scores) - min(scores) < 1e-10
            and all(abs(score - row["sa_score"]) < 0.000051 for row, score in zip(old + new, scores))
            and all(len({canonical(r["smiles"]) for r in rows}) == 3 for rows in (old, new))
        )
    except (KeyError, TypeError, ValueError, RuntimeError):
        return False


# P0 uses a candidate's finite, stated scope. Never borrow future preferences.
P1_GROUPS = ("C", "O", "N", "F", "Cl", "OC", "C(=O)O")
NAMES = {
    "CH3": "C",
    "OH": "O",
    "OCH3": "OC",
    "NH2": "N",
    "CN": "C#N",
    "CF3": "C(F)(F)F",
    "NO2": "[N+](=O)[O-]",
    "COOH": "C(=O)O",
    "COOCH3": "C(=O)OC",
    "CONH2": "C(=O)N",
    "CHO": "C=O",
    "SH": "S",
    "SCH3": "SC",
}
ASSIGNMENTS = {
    "substituents",
    "default_substituents",
    "substituent_smarts",
    "substituent_definitions",
    "substituent_smiles_list",
}


def scope(stage, src):
    if stage == "P1":
        return "aromatic", P1_GROUPS, False
    require(stage == "P0")
    tree = ast.parse(src)
    pools = []
    for n in ast.walk(tree):
        if not isinstance(n, ast.Assign) or len(n.targets) != 1 or not isinstance(n.targets[0], ast.Name):
            continue
        if n.targets[0].id.strip("_").lower() not in ASSIGNMENTS:
            continue
        if isinstance(n.value, (ast.List, ast.Tuple, ast.Dict)) and (v := ast.literal_eval(n.value)):
            pools.append(v)
    if not pools and "mono-methylated" in src and "AddAtom(Chem.Atom(6))" in src:
        return "all", ("C",), False
    (raw,) = pools
    broken = False
    if isinstance(raw, dict):
        broken = raw.get("OCH3") == "[OCH3]"
        data = [("OC" if (k, v) == ("OCH3", "[OCH3]") else v) for k, v in raw.items()]
    elif all(isinstance(x, str) for x in raw):
        data = raw
    elif raw[0] == ("F", "fluorine"):
        data = [NAMES.get(k, k) for k, name in raw]
    else:
        data = [v for k, v in raw]
    fragments = tuple(v.removeprefix("[*:1]").removeprefix("[*]").removeprefix("*") for v in data)
    require(
        0 < len(fragments) <= 40
        and all(0 < len(f) <= 60 and not any(x in f for x in ".*>") for f in fragments)
    )
    carbon = "GetAtomicNum() == 6 and atom.GetTotalNumHs()" in src or "if atom.GetAtomicNum() != 6:" in src
    return "carbon" if carbon else "all", fragments, broken


@lru_cache(maxsize=4096)
def properties(smiles):
    m = Chem.MolFromSmiles(smiles)
    mw, logp, hbd, hba = D.MolWt(m), D.MolLogP(m), D.NumHDonors(m), D.NumHAcceptors(m)
    return mw, logp, hbd, hba


@lru_cache(maxsize=4096)
def standard(s):
    return score_sa(s)


def lipinski(s):
    mw, logp, hbd, hba = properties(s)
    return mw <= 500 and logp <= 5 and hbd <= 5 and hba <= 10


@lru_cache(maxsize=64)
def enumerate_sa(parent, sites, fragments):
    # Independent single-hydrogen edits, deduplicated at the molecular level.
    m = Chem.MolFromSmiles(parent)
    products = set()
    for fragment in fragments:
        substituent = Chem.MolFromSmiles(fragment)
        require(substituent is not None and substituent.GetNumAtoms() > 0)
        for a in m.GetAtoms():
            if not a.GetTotalNumHs():
                continue
            if sites != "all" and a.GetAtomicNum() != 6:
                continue
            if sites == "aromatic" and not a.GetIsAromatic():
                continue
            rw = Chem.RWMol(Chem.CombineMols(m, substituent))
            rw.AddBond(a.GetIdx(), m.GetNumAtoms(), Chem.BondType.SINGLE)
            require(not Chem.SanitizeMol(rw, catchErrors=True))
            require(not any(atom.GetNumRadicalElectrons() for atom in rw.GetAtoms()))
            products.add(Chem.MolToSmiles(rw))
    return frozenset(products)


def recorded_correct(events, pool):
    if set(events) != pool:
        return False
    for s, d in events.items():
        actual = (
            d.get("MolWt"),
            d.get("MolLogP"),
            d.get("NumHDonors", d.get("CalcNumHBD")),
            d.get("NumHAcceptors", d.get("CalcNumHBA")),
        )
        if not all(type(a) in (float, int) and abs(a - b) < 1e-6 for a, b in zip(actual, properties(s))):
            return False
        if ("calculateScore" in d) != lipinski(s):
            return False
        if lipinski(s) and abs(standard(s) - d["calculateScore"]) > 1e-7:
            return False
    return True


def unpack(row):
    if isinstance(row, dict):
        s = row["smiles"]
        y = row["sa_score"]
    else:
        s, y = row
    require(type(y) in (float, int) and 0 <= y <= 12)
    return canonical(s), y


def check_rank(expected, output):
    if not isinstance(output, list):
        return False
    scores = sorted(standard(s) for s in expected)[:3]
    actual = [unpack(v) for v in output]
    return (
        len(actual) == len(scores)
        and len({s for s, _ in actual}) == len(actual)
        and all(
            s in expected and abs(standard(s) - score) < 1.0e-9 and abs(y - score) <= 0.000501
            for (s, y), score in zip(actual, scores)
        )
    )


def compare(parent, out, events, scheme, replay=None):
    sites, frags, broken = scheme
    products = enumerate_sa(parent, sites, frags)
    kept = {s for s in products if lipinski(s)}
    order = sorted(kept, key=lambda s: (standard(s), s))
    limit = min(3, len(order))
    reported = [unpack(v) for v in (out or [])]
    selected = {s for s, y in reported}
    rows = []
    marked = []
    errors = []
    seen = set()
    for s, y in reported:
        score = standard(s)
        rank = 1 + sum(standard(x) < score - 1e-9 for x in order)
        flags = []
        if s not in kept:
            flags.append('Not eligible')
        if s in seen:
            flags.append('Duplicate')
        if abs(score - y) > 0.000501:
            flags.append('Score mismatch')
            errors.append(f'{s} reported {y:g}, standard SA {score:.4f}')
        if rank > limit:
            flags.append('Outside top three')
        if flags:
            marked.append(len(rows))
        rows.append([s, round(y, 5), round(score, 5), rank if s in kept else "—", ", ".join(flags) or 'Pass'])
        seen.add(s)
    # Show only omissions that would strictly improve the returned list. Ties are legitimate.
    worst = max((standard(s) for s in selected), default=11) if len(selected) >= limit else 11
    missing = [s for s in order[:limit] if s not in selected and standard(s) < worst - 1e-9]
    for s in missing:
        marked.append(len(rows))
        rows.append(
            [s, "—", round(standard(s), 5), 1 + sum(standard(x) < standard(s) - 1e-9 for x in order), 'Missing']
        )
    omitted = products - set(events)
    note = f'Expected {len(products)} structures, inspected {len(events)} in replay, {len(kept)} pass standard Lipinski.'
    if limit:
        note += f'Top {limit} cutoff {standard(order[limit - 1]):.5f}. Ties are allowed.'
    if replay is not None:
        note += 'Replay selected different tied structures. The table evaluates the original reply.'
    if broken and omitted:
        note += f'Declared methoxy but [OCH3] failed to parse, omitting {len(omitted)} structures.'
    if not rows and not kept:
        note += 'No qualifying substitution sites.'
    table = {
        "title": 'Monosubstitution · Lower SA is better',
        "columns": ['Product', 'Reported SA', 'Recomputed SA', 'Rank', 'Verification'],
        "rows": rows,
        "note": note,
        "marked": marked,
    }
    passes = (
        recorded_correct(events, products)
        and check_rank(kept, out)
        and (replay is None or check_rank(kept, replay))
    )
    return table, passes, errors, missing, omitted


def analyze(stage, rec, source):
    src = parsed(source, stage)
    trace = rec["sa_checks"]
    require(trace["source"] == signature(src) and stage == rec["source"])
    require(trace["inputs"] == [["CCO"], ["c1ccccc1"], ["Cc1ccccc1"]])
    scheme = scope(stage, src)
    sites, frags, broken = scheme
    place = {"all": 'All sites with H', "carbon": 'Carbon-bound H only', "aromatic": 'Aromatic carbons with H only'}[sites]
    hint = (
        'Requested scope' if stage == "P1" else 'Declared scope'
    ) + f' checked for {place} and {len(frags)} substituents. Recomputed standard RDKit SA.'
    tables = []
    passed = True
    decision = None
    for j, ((parent,), r, events) in enumerate(
        zip(trace["inputs"], rec["rows"], trace["events"], strict=True)
    ):
        require("error" not in r and "value" in r)
        if r["value"] is None or (r.get("cause") or {}).get("error"):
            passed = False
        table, ok, errors, missing, omitted = compare(
            parent, r["value"], events, scheme, trace.get("ties", {}).get(str(j))
        )
        tables.append(table)
        passed = passed and ok
        if errors and not decision:
            if "QED.sa_score" in src and "sa_score = 1.0" in src:
                detail = 'The program assigns 1.0 when QED.sa_score fails.'
                if any(t[-1].find('Duplicate') >= 0 for t in table["rows"]):
                    detail += 'Duplicate structures returned.'
            elif "bit_mod = int(bit_id) % 1000" in src:
                detail = 'Fingerprint IDs modulo 1000 cannot replace the standard SA fragment table.'
            elif "calculateScore" not in src:
                detail = 'A custom complexity formula was used in place of standard SA.'
            else:
                detail = ""
            decision = "no", f'Example {j + 1}, {errors[0]}.' + detail
        if broken and missing and missing[0] in omitted and not decision:
            s = missing[0]
            decision = (
                "no",
                f'Example {j + 1} wrote methoxy as unparseable [OCH3] and missed {s}, whose SA {standard(s):.5f} qualifies for the top three.',
            )
    if passed and len(frags) > 1:
        decision = (
            "yes",
            f'{place} with {len(frags)} substituents. Verified all derivatives, four Lipinski criteria, standard SA and the top three including cutoff ties.',
        )
        if trace.get("ties"):
            decision = decision[0], decision[1] + 'Replay differs only in tied items. Both selections pass.'
    if passed and frags == ("C",):
        hint = 'Review whether P0 permits methyl alone. The program declared this scope. All three sets have correct scores and ranks. The six benzene sites give only toluene after deduplication. Accept if this scope is allowed.'
    return {"hint": hint, "tables": tables}, decision


def assess(stage, rec, source):
    if not rec.get("sa_checks"):
        return None, None
    try:
        with rdBase.BlockLogs():
            return analyze(stage, rec, source)
    except (
        KeyError,
        IndexError,
        TypeError,
        ValueError,
        AttributeError,
        RuntimeError,
        ArithmeticError,
        SyntaxError,
    ):
        return None, None
