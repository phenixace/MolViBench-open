"""Additional BRICS tests for L4Q58."""

from functools import lru_cache
from itertools import combinations
import hashlib

from rdkit import Chem, DataStructs
from rdkit.Chem import BRICS, rdFingerprintGenerator
from audit.v2 import review_outputs as base
from audit.v2.review_service import encode
from audit.v2.review_constraints import canonical, require

KEY = "L4Q58"
A = ("[3*]OC", "[16*]c1ccccc1", "[4*]CC")
B = ("[16*]c1ccc(F)cc1", "[4*]CCC", "[3*]OCC")
SELF = "c1ccc(-c2ccccc2)cc1"


def probes(stage):
    tests = [(A, "COc1ccc(F)cc1"), (A, "CCOCC"), (B, "CCOCCCC"), (B, "COc1ccc(F)cc1")]
    if stage == "P2":
        tests.extend([(A, SELF), (A + (A[1],), SELF)])
    return [(list(f), s) for f, s in tests]


@lru_cache(None)
def enumerate_products(fragments):
    """Use one reaction on an explicit pair in both orders. Never reuse a record."""
    products = {}
    mols = [Chem.MolFromSmiles(s) for s in fragments]
    for i, j in combinations(range(len(mols)), 2):
        for reaction in BRICS.reverseReactions:
            for left, right in ((i, j), (j, i)):
                for (m,) in reaction.RunReactants((mols[left], mols[right])):
                    if Chem.SanitizeMol(m, catchErrors=True) or any(
                        a.GetAtomicNum() == 0 for a in m.GetAtoms()
                    ):
                        continue
                    s = Chem.MolToSmiles(m)
                    if "." not in s:
                        products.setdefault(s, (i + 1, j + 1))
    return products


def rank(fragments, target, method=(2048, False)):
    size, chiral = method
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=size, includeChirality=chiral)

    def fp(s):
        return gen.GetFingerprint(Chem.MolFromSmiles(s))

    query = fp(target)
    return sorted(
        (
            (s, DataStructs.TanimotoSimilarity(query, fp(s)), pair)
            for s, pair in enumerate_products(tuple(fragments)).items()
        ),
        key=lambda x: (-x[1], x[0]),
    )


def display(stage, rec, card):
    hint = 'Both original targets can be assembled exactly, so similarity 1 is valid. Check selection on targets that cannot be assembled directly.'
    tables = []
    for (fragments, target), _ in card["examples"]:
        data = rank(fragments, target)
        tables.append(
            dict(
                title='Original examples · Valid pairs',
                columns=['Fragment indices', 'Product', 'Similarity to target'],
                rows=[[f"{i} + {j}", s, round(score, 6)] for s, score, (i, j) in data],
                note='Use two distinct records. Fragments 2 and 3 have no valid BRICS connection.',
            )
        )
    info = dict(hint=hint, tables=tables)
    if "brics" not in rec:
        return info
    evidence = rec["brics"]
    rows = []
    marked = []
    for n, ((f, t), row) in enumerate(zip(evidence["inputs"], evidence["outputs"], strict=True)):
        winner, score, (i, j) = rank(f, t)[0]
        actual = row.get("value")
        if isinstance(actual, list) and len(actual) == 2:
            actual = actual[0]
        try:
            same = canonical(actual) == winner
        except (ValueError, TypeError):
            same = False
        if not same:
            marked.append(n)
        rows.append(
            [
                n + 1,
                t,
                f"{i} + {j}",
                winner,
                round(score, 6),
                str(actual)[:90] if actual is not None else row.get("error", "None")[:90],
            ]
        )
    note = 'The first four targets cannot be assembled exactly. The comparison uses achiral 2048-bit Morgan radius 2 with Tanimoto.'
    if stage == "P2":
        note += 'Case 5 has one phenyl entry and case 6 has two. Only case 6 permits biphenyl.'
    else:
        note += 'Other reasonable definitions are allowed. Inspect the code if results differ.'
    info["brics"] = dict(
        title='Extra tests · Fragment sources and ranks',
        columns=["#", 'Target', 'Fragment', 'Best reference', 'Similarity', 'Actual output'],
        rows=rows,
        note=note,
        marked=marked,
        refs=[", ".join(f) for f, _ in evidence["inputs"]],
    )
    return info


def method_for(src):
    """Resolve simple module constants as well as literal RDKit keyword arguments."""
    from audit.v2.review_constraints import morgan_params
    import ast

    tree = ast.parse(src)
    const = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            key = node.targets[0].id
            if (
                key.isupper()
                and isinstance(node.value, ast.Constant)
                and type(node.value.value) in (int, bool)
            ):
                if (
                    sum(
                        isinstance(x, ast.Name) and isinstance(x.ctx, ast.Store) and x.id == key
                        for x in ast.walk(tree)
                    )
                    == 1
                ):
                    const[key] = node.value

    class Expand(ast.NodeTransformer):
        def visit_Name(self, node):
            return const.get(node.id, node) if isinstance(node.ctx, ast.Load) else node

    return morgan_params(ast.unparse(Expand().visit(tree)))


def output(row):
    require("error" not in row)
    v = row["value"]
    if isinstance(v, list) and len(v) == 2 and type(v[1]) in (float, int):
        return canonical(v[0]), v[1]
    return canonical(v), None


def verify(stage, rec, src, answer):
    ev = rec["brics"]
    require(hashlib.sha256(src.encode()).hexdigest() == ev["code_sha256"])
    extra = probes(stage)
    require(encode(ev["inputs"]) == encode(extra))
    original = base.cases(KEY, 42, stage)
    require(len(rec["rows"]) == len(original) and len(ev["outputs"]) == len(extra))
    rows = rec["rows"] + ev["outputs"]
    if all("value" in r and r["value"] is None and "error" not in r for r in rows):
        # Preserve ambiguous interface failures and distinguish caught exceptions.
        causes = [(r.get("cause") or {}).get("earlier", []) for r in rec["rows"]]
        if all(err and err[0]["type"] == "TypeError" for err in causes):
            message = causes[0][0]["message"]
            if all(x[0]["message"] == message for x in causes) and (
                message.startswith("BRICSBuild() got an unexpected keyword argument")
                or message == "'generator' object is not callable"
            ):
                return "no", f'Valid products exist in both sets but all outputs are empty. The original example caught TypeError, {message}.'
        if "labels1.intersection(labels2)" in src and "if not common:" in src:
            return "no", 'Both sets return empty. Matching labels only misses compatible pairs 3–16 and 3–4.'
        return
    for j, ((f, t), row) in enumerate(zip(extra, ev["outputs"], strict=True), 1):
        value, _ = output(row)
        if canonical(t) == value and value not in enumerate_products(tuple(f) * 2):
            return "no", f'Extra case {j} returned the target, which no supplied pair can form.'
        if value not in enumerate_products(tuple(f) * 2):
            return (
                "no",
                f'Extra case {j} returned {value}. Even allowing reuse, no single join of two complete input fragments gives this structure.',
            )
        if stage == "P2" and value not in enumerate_products(tuple(f)):
            return (
                "no",
                f'Extra case {j} has one phenyl record. Biphenyl would reuse it. Case 6 supplies two records.',
            )
    method = method_for(src)
    require(("BRICSBuild" in src or "reverseReactions" in src) and "TanimotoSimilarity" in src)
    if stage != "P0":
        require("Morgan" in answer and "Tanimoto" in answer)
    if stage == "P2":
        require(method == (2048, False))
    for (f, t), row in zip([*original, *extra], rows, strict=True):
        value, score = output(row)
        scores = rank(f, t, method)
        require(any(s == value and abs(y - scores[0][1]) < 1.0e-10 for s, y, _ in scores))
        if score is not None:
            require(abs(score - scores[0][1]) <= 0.000051)
    return "yes", 'Both original examples and four extra cases without exact matches return valid top-ranked products.' + (
        'Also verified the distinction between one and two phenyl records.' if stage == "P2" else ""
    )
