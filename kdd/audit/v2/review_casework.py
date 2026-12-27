"""Review the active turn against all examples, never using a human or model score.
A positive verdict needs all witnesses. One unambiguous counterexample suffices
for a negative verdict. Do not run submissions here or import their code.
"""

import ast
import statistics
from rdkit.ML.Cluster import Butina
import re
from collections import Counter
from itertools import combinations
from datetime import datetime, timezone
from functools import lru_cache
from rdkit import Chem, DataStructs
from rdkit.Chem import BRICS
from rdkit.Chem import Descriptors as D, rdMolDescriptors as RD, rdFingerprintGenerator as FG
from evaluate.v2 import conditional, final_tasks
from evaluate.v2.edits import aromatic_sites
from .review_constraints import require, close, molecule, get, canonical, five, scaffold, morgan_params
from .review_sources import extract_code


def screen_cases(items, groups, cards, records, body):
    stamp = datetime.now(timezone.utc).isoformat()
    proposals = {}
    for i, e in items.items():
        k, s = e["task"], e["turn"]
        evidence = {}
        result = propose(k, s, records[i], cards[k + "/" + s], body(i)["answer"], evidence=evidence)
        if result:
            ch, reason = result
            proposals[i] = dict(
                origin=groups[i], choice=ch, reason=reason, rule="constraints", case_at=stamp, **evidence
            )
    return proposals


def empty(x):
    return x is None or (isinstance(x, (list, dict, str)) and len(x) == 0)


def clean(row):
    cause = row.get("cause") or {}
    return not (cause.get("error") or cause.get("earlier") or cause.get("kind") == "caught") and (
        row["value"] is not None or cause.get("kind") in {"none", "bare", "implicit"}
    )


def missed(j, row, why):
    cause = row.get("cause") or {}
    error = cause.get("error") or {}
    typ = error.get("type")
    if not typ and row.get("value") is None:
        require(cause.get("kind") in {"none", "bare", "implicit"})
    if typ:
        # Do not turn a version, dependency or interface ambiguity into a chemistry error.
        require(
            typ
            not in {
                "AttributeError",
                "ImportError",
                "ModuleNotFoundError",
                "PermissionError",
                "FileNotFoundError",
            }
        )
        require(
            not re.search(
                r"missing .*required positional|\(str\)|\(list\)|unexpected keyword|not iterable|not subscriptable|has no len|unsupported operand.*list|No registered converter|object has no attribute .(?:GetAtoms|GetNumAtoms|GetBonds|GetAtomWithIdx|HasSubstructMatch|strip|split|items|keys).",
                error.get("message", ""),
            )
        )
        evidence = f'returned empty after catching {typ}'
    else:
        evidence = 'returned empty'
    return "no", f'Example {j + 1} should {why} but {evidence}.'


def propose(k, stage, rec, card, source, *, evidence=None):
    if stage == "P0" and rec.get("source") == stage:
        if k == "L5Q55" and rec.get("binding", {}).get("summary"):
            from .review_accuracy import assess

            if verified := assess(rec, card, source):
                return "yes", verified["hint"]
        if k == "L5Q10" and rec.get("neighbor_probe"):
            from .review_neighbors import assess

            if verified := assess(rec, source):
                return verified.get("choice", "yes"), verified["reason"]
        if k == "L5Q10":
            from .review_library import execution_failure

            if error := execution_failure(rec, source):
                return error
        if k in ("L5Q33", "L5Q37") and rec.get("choice_checks"):
            from .review_choices import assess

            return assess(k, rec, source)[1]
        if k == "L5Q64" and rec.get("ad_checks"):
            from .review_ad_inputs import assess

            return assess(rec, source)[1]
    if k == "L5Q33" and stage == "P0" and rec.get("source") == "P0" and rec.get("range_checks"):
        from .review_ranges import verify

        try:
            return verify(rec["inputs"], rec["range_checks"], source)
        except (KeyError, TypeError, ValueError, RuntimeError, IndexError, SyntaxError):
            return
    if (
        rec.get("source") != stage
        or stage not in {"P0", "P1", "P2"}
        or rec.get("reason")
        or rec.get("unbound")
        or not rec.get("binding", {}).get("comparable", True)
        or rec.get("binding", {}).get("summary")
    ):
        return
    rows = rec.get("rows") or []
    examples = card["examples"]
    if k == "L4Q63" and not card["pending"]:
        from .review_more import csv63

        try:
            return csv63(examples, rows, stage)
        except (TypeError, ValueError, KeyError, AttributeError, RuntimeError):
            return
    args = rec.get("inputs", []) if card["pending"] else [a for a, _ in examples]
    if len(args) < 2 or len(rows) != len(args) or any("value" not in x or "error" in x for x in rows):
        return
    if any((x or {}).get("unverified") for x in rec.get("return_meta", [])):
        return
    values = [x["value"] for x in rows]
    if "__object_summary__" in str(values):
        return
    if k == "L4Q69" and rec.get("sa_checks"):
        from .review_sa import assess

        return assess(stage, rec, source)[1]
    q = int(k[3:])
    try:
        src = source if stage == "P0" else extract_code(source)
        if k == "L5Q64" and all(isinstance(v, dict) for v in values):
            from .review_ad_inputs import verify_vectors

            return verify_vectors(stage, args, values, src)
        if k.startswith("L4Q") and rec.get("tpsa_control"):
            from .review_tpsa import check

            if decision := check(q, stage, args, rec, src):
                if evidence is not None:
                    evidence["tpsa_verified"] = True
                return decision
        if k == "L4Q58" and rec.get("brics"):
            from .review_brics import verify

            return verify(stage, rec, src, source)
        if any(x.get("media") for x in rows):
            if k in ("L5Q31", "L5Q40") and stage == "P0" and rec.get("chart_series"):
                from .review_five import plotted

                return plotted(q, args, rows, rec, src)
            return
        if k.startswith("L4Q") and q in (23, 36, 38, 45, 50, 52, 59, 60, 65, 66, 67, 74):
            from .review_more import four

            try:
                if extra := four(q, stage, args, rows, rec, examples, src):
                    return extra
            except (
                ValueError,
                TypeError,
                RuntimeError,
                KeyError,
                IndexError,
                AttributeError,
                SyntaxError,
                ArithmeticError,
                StopIteration,
            ):
                pass
        if k == "L5Q8":
            from . import review_geometry

            events = rec.get("observations", [[]] * len(rows))
            return review_geometry.decide(
                [
                    review_geometry.report(a[0], r, obs, stage, src)
                    for a, r, obs in zip(args, rows, events, strict=True)
                ]
            )
        if k.startswith("L5Q"):
            from .review_five import five_more

            try:
                if extra := five_more(q, stage, args, rows, rec, examples, src):
                    return extra
            except (
                ValueError,
                TypeError,
                RuntimeError,
                KeyError,
                IndexError,
                AttributeError,
                SyntaxError,
                ArithmeticError,
                StopIteration,
            ):
                pass
        if k.startswith("L4Q") and (q in conditional.RULES or q in {10, 17, 23, 35, 45, 48}):
            if stage == "P0" and q < 16:
                return
            return reaction(q, stage, args, rec, src)
        if r := required(k, stage, args, rows, src, card):
            return r
        require(all(clean(row) for row in rows))
        if k.startswith("L4Q"):
            return pipeline(q, stage, args, values, examples, src, rec)
        return design(q, stage, args, values, examples, src, rec)
    except (
        ValueError,
        TypeError,
        RuntimeError,
        KeyError,
        IndexError,
        AttributeError,
        SyntaxError,
        ArithmeticError,
        StopIteration,
    ):
        return


def observed(snap):
    for name, text in snap:
        if re.search("pattern|smarts|query", name, re.I):
            continue
        m = re.fullmatch(r"Mol · [0-9]+ atoms? · (.+)", text)
        if m:
            try:
                yield canonical(m[1])
            except (RuntimeError, ValueError):
                pass


def fields(x):
    return (
        {re.sub("[^a-z0-9]", "", key.lower()): value for key, value in x.items()}
        if isinstance(x, dict)
        else {}
    )


NAMES = {
    "molecular_weight": (
        "averagemolecularweight",
        "molecularweight",
        "mw",
        "molecularweightavg",
        "productmw",
        "newmolecularweight",
        "productmolecularweight",
        "molwt",
        "averagemw",
        "mass",
    ),
    "mol_mr": ("molmr", "mr", "molarrefractivity", "molecularrefractivity"),
    "tpsa": ("tpsa", "producttpsa", "newtpsa"),
    "qed": ("qed", "productqed"),
    "logp": ("logp", "productlogp", "newlogp"),
    "total_charge": (
        "charge",
        "totalcharge",
        "formalcharge",
        "chargecount",
        "netcharge",
        "totalformalcharge",
    ),
    "molecular_formula": ("formula", "molecularformula", "productformula", "newformula"),
}


def unpack(v, field):
    d = fields(v)
    if d:
        names = [
            k
            for k in d
            if k.endswith("smiles")
            and not k.startswith(("input", "original", "source", "parent", "starting"))
        ]
        product = get(d, "product", "modifiedmolecule", "result", *names)
        return product, get(d, *NAMES[field])
    if isinstance(v, list):
        if len(v) == 2:
            return tuple(v)
        if len(v) == 3 and v[0] is True:
            return v[1], v[2]
        raise ValueError()
    return None, v


def negative(row, s, field):
    x = row["value"]
    if empty(x):
        return True
    d = fields(x)
    flag = any(
        v is False
        for k, v in d.items()
        if k.startswith(("has", "contains")) or k in ("matched", "modified", "found", "success")
    )
    flag |= any(v is True for k, v in d.items() if k in ("nomatch", "nosuchsite", "nosite"))
    status = str(get(d, "status", "flag", "message") or "").lower()
    flag |= bool(re.match(r"no[ _-]|not[ _-](?:found|matched)|unmatched", status))
    if not flag or any(
        v is True for k, v in d.items() if k.startswith(("has", "contains")) or k == "matched"
    ):
        return False
    p, value = unpack(x, field)
    return (not p or canonical(p) == canonical(s)) and value is None


@lru_cache(None)
def products(q, stage, s):
    if q == 35:
        return {
            "C=CC(=O)C": {"CC(=O)C1CC=CCC1"},
            "CC=CC": {"CC1CC=CCC1C"},
            "CCC": set(),
            "CCCCCC": set(),
            "CC(=O)Nc1ccccc1": set(),
        }[s]
    ps = conditional.allowed(q, s, stage)
    if stage == "P0" and q == 47 and s == "CCN":
        ps = ps | {"CCNC=O", "CCNC(C)=O"}
    if stage == "P0" and q == 29:
        ps = ps | {"CC(=O)OCC": {"CCNC(C)=O"}, "CCC(=O)OC": {"CCC(=O)NC"}}.get(s, set())
    if stage == "P0" and q == 22:
        ps = ps | {"CCO": {"CCOCC"}, "CCCO": {"CCCOCC"}}.get(s, set())
    return {canonical(x) for x in ps}


def value_ok(q, stage, field, p, value):
    m = molecule(p)
    ideal = conditional.COMPUTE[field](m)
    if isinstance(ideal, str):
        return ideal == value
    if field == "total_charge":
        return close(value, ideal, 0)
    if close(value, ideal, 0.00051 if field in {"qed", "logp"} else 0.00501):
        return True
    return (
        field == "molecular_weight"
        and q != 16
        and (stage == "P0" or q not in (2, 18))
        and close(value, D.ExactMolWt(m))
    )


def verify_site(q, s, p, v):
    d = fields(v)
    if q == 16:
        idx = get(d, "nitrogenindex", "site", "nitrogenidx", "atomindex")
        require(type(idx) is int and idx in conditional.amine_sites(s)[p])
    if q in (1, 5, 28, 34, 40, 44):
        sites = get(
            d,
            "sites",
            "selectedsites",
            "selectedsite",
            "substitutionsites",
            "selectedatomindices",
            "site",
            "siteatomidx",
            "atomindex",
            "inputsite",
            "siteindex",
        )
        if type(sites) is int:
            sites = [sites]
        require(
            isinstance(sites, list)
            and all(type(i) is int for i in sites)
            and tuple(sorted(sites)) in aromatic_sites(s, q)[p]
        )
    if q in (10, 48):
        bond = get(d, "brokenbond", "bond", "cleavedbond")
        if isinstance(bond, dict):
            bond = get(fields(bond), "atomindices", "atoms")
        require(isinstance(bond, list) and len(bond) == 2)
        require(set(bond) == set(conditional.ring_openings(s, q == 48)[p]))


def reaction(q, stage, args, rec, src):
    rows = rec["rows"]
    if q in {17, 45}:
        return esters(q, stage, args, rows, src)
    if q == 23:
        return disubstitute(stage, args, rows, src)
    field = conditional.RULES[q][1] if q in conditional.RULES else "molecular_weight"
    pool = [products(q, stage, s) for (s,) in args]
    require(any(pool) and not all(pool))
    for j, ((s,), ps, row) in enumerate(zip(args, pool, rows)):
        v = row["value"]
        if q == 16 and not ps and not empty(v):
            p, w = unpack(v, field)
            if s == "NC(=O)C" and p and canonical(p) == "CC(=O)[N+](=O)[O-]":
                return "no", f'Example {j + 1} contains acetamide without a free primary amine. The program replaced the amide nitrogen with nitro to give {p}.'
            if (
                isinstance(v, list)
                and len(v) == 2
                and canonical(p) == canonical(s)
                and close(w, D.MolWt(molecule(s)))
            ):
                return "no", f'Example {j + 1} has no free primary amine. The program returned the original molecule and MW.'
        if ps and empty(v):
            require("MolFromSmiles" in src or rec.get("shape") or rec.get("binding", {}).get("mol_first"))
            require(q not in {35} or stage == "P1")
            if q in (24, 38, 47) and s == "Nc1ccccc1" and stage == "P0":
                continue
            return missed(
                j,
                row,
                'replace the free primary amine on aniline'
                if q == 16 and s == "Nc1ccccc1"
                else f'transform the matched input and compute the product result ({s})',
            )
        if (
            ps
            and q in {26, 32, 36}
            and type(v) in (float, int)
            and not any(value_ok(q, stage, field, p, v) for p in ps)
        ):
            expect = conditional.COMPUTE[field](molecule(min(ps)))
            return "no", f'Example {j + 1}, input {s}. Expected product {field} = {expect:.5g}, got {v:.6g}.'
        if q == 16 and stage == "P1" and not ps and fields(v).get("status") == "no_qualifying_site":
            d = fields(v)
            require(
                d["nitrogenindex"] is None
                and d["qualifyingsites"] == []
                and canonical(d["productsmiles"]) == canonical(s)
                and close(d["averagemolecularweight"], D.MolWt(molecule(s)))
            )
    require(all(clean(row) for row in rows))
    snaps = rec.get("snapshots") or [[] for _ in args]
    require(len(snaps) == len(args))
    if q == 35:
        require("C=CC=C" in src and re.search(r"RunReactants|AddBond", src))
    traces = rec.get("descriptor_trace") or [[] for _ in rows]
    require(len(traces) == len(rows))
    for j, ((s,), ps, row, snap, trace) in enumerate(zip(args, pool, rows, snaps, traces)):
        if q in (37, 47) and ps and trace and not isinstance(row["value"], (list, dict)):
            fn, last, result = trace[-1]
            if (
                fn in {"CalcMolFormula", "MolLogP"}
                and canonical(last) == canonical(s)
                and row["value"] == result
                and all(canonical(x) == canonical(s) for _, x, _ in trace)
            ):
                return "no", f'Example {j + 1} requires transforming {s} first. The trace shows {fn} computed only on the input, matching the returned value.'

        v = row["value"]
        if not ps:
            if q == 16 and stage == "P1" and fields(v).get("status") == "no_qualifying_site":
                continue
            require(negative(row, s, field))
            continue
        p, w = unpack(v, field)
        require(
            not any(
                vv is False
                for k, vv in fields(v).items()
                if k.startswith(("has", "contains")) or k == "matched"
            )
        )
        if p:
            p = canonical(p)
            require(p in ps and value_ok(q, stage, field, p, w))
            if stage == "P1":
                verify_site(q, s, p, v)
        else:
            if stage == "P1":
                require(q in (15, 18, 22, 24, 27, 29, 30, 35, 38, 39, 46, 47))
            require(q != 16)
            matches = {x for x in ps if value_ok(q, stage, field, x, w)}
            require(matches)
            if trace:
                related = [
                    canonical(x)
                    for fn, x, result in trace
                    if (result == w if type(w) is str else close(w, result))
                ]
                if related:
                    require(related[-1] in matches)
                    continue
            if matches.intersection(observed(snap)):
                continue
            require(q in {18, 22, 26, 28, 29, 32, 36, 38} and not value_ok(q, stage, field, s, w))
            require(
                re.search(
                    r"\.(?:RunReactants|AddBond|SetFormalCharge|SetAtomicNum|ReplaceAtom|ReplaceSubstructs|AddAtom)\(",
                    src,
                )
            )
            if q == 28:
                require("N" in src and "MolMR" in src)
            if q == 29:
                require("CalcMolFormula" in src)
    explanation = {
        16: 'Checked free primary amines and average MW, excluding amides.'
        + ('Verified nitrogen indices in the original molecule.' if stage == "P1" else ""),
        29: 'Checked product formulas. P0 also allows retaining the ester alkyl group in an N-substituted amide.'
        if stage == "P0"
        else 'Only primary amides qualify.',
        35: 'Checked adduct mass for the input alkene and butadiene. An isolated amide carbonyl is not an alkene.',
    }
    n = sum(bool(ps) for ps in pool)
    return (
        "yes",
        f'For {n} positive examples, {field} agrees with the target products. All {len(pool) - n} negative cases return empty or signal no match.'
        + explanation.get(q, ""),
    )


def esters(q, stage, args, rows, src):
    # Acyl--O cleavage with water addition; the unspecified P0 fragmentation
    # convention in Q45 is not used to reject a nonempty alternative.
    pairs = {"CC(=O)OCC": ("CC(=O)O", "CCO"), "CCC(=O)OC": ("CCC(=O)O", "CO"), "CC(=O)OC": ("CC(=O)O", "CO")}
    n = 0
    for j, ((s,), row) in enumerate(zip(args, rows)):
        if s in pairs and empty(row["value"]):
            return missed(j, row, 'give both parts after ester cleavage')
    for (s,), row in zip(args, rows):
        require(clean(row))
        v = row["value"]
        if s not in pairs:
            require(
                s in {"CCC", "CC=CC", "CCCCCC"}
                and (
                    empty(v)
                    or any(fields(v).get(k) is False for k in ("hasester", "containsester"))
                    and not any(
                        fields(v).get(k)
                        for k in ("molecularformula", "formula", "weight", "molecularweight", "products")
                    )
                )
            )
            continue
        n += 1
        d = fields(v)
        require(d.get("hasester", True) and d.get("containsester", True))
        named = get(d, "acid", "carboxylicacid", "formulaacid", "acidformula")
        items = (
            [named, get(d, "alcohol", "formulaalcohol", "alcoholformula")]
            if named
            else get(d, "products", "hydrolyzedproducts", "fragments", "fragmentweights")
            if d
            else v
        )
        require(isinstance(items, list) and len(items) == 2)
        if stage == "P1" and q == 17:
            require(named)
        for item, p in zip(items, pairs[s]):
            expected = molecule(p)
            key = "molecular_formula" if q == 17 else "molecular_weight"
            product, value = unpack(item, key)
            if product:
                require(canonical(product) == canonical(p))
            if q == 17:
                require(value == RD.CalcMolFormula(expected))
            else:
                require(close(value, D.MolWt(expected)))
    require(n and n < len(rows))
    return "yes", 'acid and alcohol from ester hydrolysis' + (
        'Formula' if q == 17 else 'Mean molecular weight'
    ) + ' agree individually. Nonmatches are empty or marked.'


def disubstitute(stage, args, rows, src):
    require(stage == "P0" and all(clean(row) for row in rows))
    require("MolToSmiles" in src and ("AddBond" in src or "ReplaceAtom" in src))
    # Same substituent on a single benzene ring. Canonical deduplication also
    # collapses edits on equivalent rings in biphenyl.
    for (s,), row in zip(args, rows):
        require(s in ("c1ccccc1", "Cc1ccccc1", "c1ccccc1-c1ccccc1", "CCC", "c1ccncc1"))
        v = row["value"]
        if s in ("CCC", "c1ccncc1"):
            require(empty(v) or v == 0)
        else:
            m = Chem.MolFromSmiles(s)
            expected = set()
            for ring in m.GetRingInfo().AtomRings():
                if len(ring) != 6 or not all(
                    m.GetAtomWithIdx(j).GetIsAromatic() and m.GetAtomWithIdx(j).GetAtomicNum() == 6
                    for j in ring
                ):
                    continue
                sites = [j for j in ring if m.GetAtomWithIdx(j).GetTotalNumHs()]
                for a, b in combinations(sites, 2):
                    edit = Chem.RWMol(m)
                    for idx in (a, b):
                        edit.AddBond(idx, edit.AddAtom(Chem.Atom(17)), Chem.BondType.SINGLE)
                    Chem.SanitizeMol(edit)
                    expected.add(Chem.MolToSmiles(edit))
            require(type(v) is int and v == len(expected))
    return (
        "yes",
        'Enumerated replacement of two hydrogens on one benzene ring with identical labels. Unique counts are 3, 6 and 6 for benzene, toluene and biphenyl. Propane and pyridine lack benzene.',
    )


# P0 fixtures that actually require an answer on the stated input. Never use
# this list for file writers, ambiguous pharmacophore formats or free queries.
REQUIRED = {
    "L4Q51": 'report final product LogP',
    "L4Q52": 'report the conditional result',
    "L4Q54": 'give final structure and iteration count',
    "L4Q55": 'report the iteration result',
    "L4Q57": 'return a benzene derivative within range',
    "L4Q58": 'return the most similar valid assembly',
    "L4Q67": 'report descriptors and decisions',
    "L4Q73": 'cluster valid molecules and extract common structures',
    "L5Q1": 'generate new qualifying candidates',
    "L5Q2": 'return valid substitution products',
    "L5Q3": 'give ten distinct side-chain derivatives',
    "L5Q5": 'return the shared structure',
    "L5Q7": 'return a ring-opened or ring-closed isomer with the same formula',
    "L5Q21": 'increase TPSA in a derivative',
    "L5Q22": 'increase LogP in a derivative',
    "L5Q23": 'give a candidate with LogP in [2, 3]',
    "L5Q24": 'give a molecule with TPSA below 100',
    "L5Q26": 'give a derivative with lower MW',
    "L5Q27": 'give a larger derivative with QED > 0.5',
    "L5Q28": 'give a derivative with lower SA and both scores',
    "L5Q29": 'give a similar candidate with a replaced heterocycle',
    "L5Q35": 'give ranks and SA scores',
    "L5Q36": 'select ten molecules',
    "L5Q37": 'return the best QED member of each cluster',
    "L5Q43": 'give a constitutional isomer',
    "L5Q51": 'select 20 molecules using MaxMin',
    "L5Q53": 'give candidates after core replacement',
    "L5Q57": 'generate a focused library and report coverage',
    "L5Q62": 'report generation quality',
}


def required(k, stage, args, rows, src, card):
    for j, (a, row) in enumerate(zip(args, rows)):
        if not empty(row["value"]):
            continue
        if k == "L5Q64" and all(empty(x["value"]) for x in rows):
            if "MolFromSmiles" in src and re.search(
                r"level_function\(\s*(?:training|train)_(?:smiles|molecules)", src
            ):
                require(all(isinstance(t, list) and all(b in (0, 1) for b in t) for t in a[0]))
                return (
                    "no",
                    'Training fingerprints are supplied. The candidate expects molecules or SMILES and gave no distance or decision for either fingerprint input.',
                )
        if k == "L4Q53" and j == 1 and a == [["CCO", "CCN"]]:
            return missed(j, row, 'keep and rank ethanol and ethylamine, both free of PAINS hits')
        if k == "L4Q75" and j == 0 and a[0] == "CO" and "CCO" in a[1]:
            return missed(j, row, 'return CO matches including ethanol')
        if k not in REQUIRED:
            continue
        if k in ("L5Q36", "L5Q51") and len(a[0]) < (10 if k == "L5Q36" else 20):
            continue
        if card["pending"] and k != "L5Q36":
            continue
        if not card["pending"] and empty(card["examples"][j][1]):
            continue
        if k == "L5Q5" and j == 1:
            continue
        if k in {"L4Q54", "L4Q55", "L4Q57", "L5Q29", "L5Q53", "L5Q57"} and not all(
            empty(x["value"]) for x in rows
        ):
            continue
        if len(a) == 1 and isinstance(a[0], str):
            molecule(a[0])
            if not re.search(r"MolFromSmiles|MolFromSmarts|SmilesToMol", src):
                continue
        if len(a) == 1 and isinstance(a[0], list):
            if not all(isinstance(x, str) for x in a[0]):
                continue
            for s in a[0]:
                molecule(s)
        if re.search(r"\b(?:print|display|savefig|to_csv|write)\s*\(", src) and not (
            row.get("cause") or {}
        ).get("error"):
            continue
        if k == "L4Q58":
            require(len(a) == 2 and "BRICS" in src)
        return missed(j, row, REQUIRED[k])


def lipinski(s, v):
    m = molecule(s)
    values = (
        (("mw", "molecularweight", "molwt"), D.MolWt(m), 500),
        (("logp", "mollogp"), D.MolLogP(m), 5),
        (("hbd", "hbonddonors", "numhbonddonors"), D.NumHDonors(m), 5),
        (("hba", "hbondacceptors", "numhbondacceptors"), D.NumHAcceptors(m), 10),
    )
    d = fields(v)
    key = fields(get(d, "conditions", "rules", "criteria", "checks") or v)
    stats = fields(get(d, "descriptors", "properties") or v)
    checks = []
    for j, (names, target, threshold) in enumerate(values):
        spec = get(key, *names)
        rule = fields(spec)
        value = rule.get("value", get(stats, *names))
        flag = get(rule, "pass", "passes", "passed", "met", "satisfied")
        if flag is None:
            flag = spec if type(spec) is bool else get(d, *(s + "pass" for s in names))
        expected = target < threshold if j < 2 else target <= threshold
        require(flag is expected and rule.get("threshold", threshold) == threshold)
        require(
            close(value, target) or (j == 0 and close(value, D.ExactMolWt(m)) and (value < 500) == expected)
        )
        checks.append(expected)
    for name in ("overallpass", "passesall", "lipinskipass", "overall", "allpass"):
        if name in d:
            overall = d[name]
            if isinstance(overall, str):
                overall = {"pass": True, "fail": False, "passed": True, "failed": False}.get(overall.lower())
            require(overall is all(checks))


@lru_cache(maxsize=100)
def sa(s):
    return final_tasks.score_sa(s)


def rank_hits(args, values, mode):
    # Recompute hits and the ranking per library entry. Tied boundary is free.
    for (query, library), rows in zip(args, values):
        q = Chem.MolFromSmarts(query) if mode == "SMARTS" else molecule(query)
        hits = [canonical(s) for s in library if molecule(s).HasSubstructMatch(q)]
        if not hits:
            require(empty(rows))
            continue
        require(isinstance(rows, list) and len(rows) == min(5, len(hits)))
        remaining = Counter(hits)
        for row, target in zip(rows, sorted(sa(s) for s in hits)):
            if isinstance(row, dict):
                d = fields(row)
                s = canonical(get(d, "smiles", "molecule", "canonicalsmiles"))
                mw = get(d, "mw", "molwt", "molecularweight")
                logp = get(d, "logp", "mollogp")
                qed = d["qed"]
                sc = get(d, "sascore", "sa")
            else:
                s, mw, logp, qed, sc = row
                s = canonical(s)
            require(remaining[s] > 0)
            remaining[s] -= 1
            m = molecule(s)
            require(
                close(sa(s), target, 1e-7)
                and close(sc, sa(s))
                and close(qed, D.qed(m), 0.00051)
                and close(logp, D.MolLogP(m))
                and (close(mw, D.MolWt(m)) or close(mw, D.ExactMolWt(m)))
            )
    return f'Verified hits, ranks, MW, LogP, QED and SA for query {mode}. P has no match in the third example, so an empty result is valid.'


def pipeline(q, stage, args, values, examples, src, rec):
    if q == 51 and stage == "P0" and "BRICS" in src and rec.get("descriptor_trace"):
        for j, (((s,), ref), v, events) in enumerate(
            zip(examples, values, rec["descriptor_trace"], strict=True)
        ):
            _, p, num = [e for e in events if e[0] == "MolLogP"][-1]
            require(close(v, num) and close(v, D.MolLogP(molecule(p))))
            if ref["branch"] == "BRICS" and canonical(p) == canonical(s):
                return (
                    "no",
                    f'Example {j + 1} has MW > 300 and a cleavable BRICS bond. LogP was computed on the intact input.',
                )
            require(canonical(p) == canonical(ref["product"]))
        return "yes", 'Both growth and largest BRICS fragment branches agree on structure and LogP.'
    if q == 72 and stage == "P0":
        require(any(key in src for key in ("Lipinski", "HDonor", "HBD")) and "LogP" in src)
        for (_, ref), v in zip(examples, values, strict=True):
            target = ref["top_k"]
            require(isinstance(v, list))
            if not v and target:
                return "no", 'Lipinski-compliant combinations exist but the output is empty.'
            require(len(v) == len(target))
            for r, expected in zip(v, target):
                if isinstance(r, dict):
                    d = fields(r)
                    name, x = d["smiles"], d["qed"]
                else:
                    name, x = r
                if "." in name or "*" in name:
                    return "no", 'Output contains disconnected fragments or unused attachment points.'
                require(
                    canonical(name) == canonical(expected["smiles"])
                    and close(D.qed(molecule(name)), x, 0.00051)
                )
        return "yes", 'Verified sites, product structures and QED ranks. Return all combinations if fewer than five exist.'
    if q == 62 and stage == "P0":
        check_graph(examples, values, src)
        return "yes", 'Verified pairwise similarities, top pair and MCS. Equivalent SMARTS and a zero diagonal in the adjacency matrix are valid.'
    if q == 67 and stage == "P0":
        for (s,), v in zip(args, values):
            lipinski(s, v)
        return "yes", 'Recomputed MW, LogP and donor and acceptor counts. Checked each value and Boolean.'
    if q == 75 and stage == "P0":
        for mode in ("SMILES", "SMARTS"):
            try:
                return "yes", rank_hits(args, values, mode)
            except (KeyError, ValueError, RuntimeError, IndexError, TypeError):
                pass
    if q == 53 and stage == "P0":
        require("PAINS" in src and ("qed" in src.lower()))
        for (_, ref), v in zip(examples, values):
            targets = ref["top3"]
            if not targets:
                require(empty(v))
                continue
            require(isinstance(v, list) and len(v) == len(targets))
            for item, row in zip(v, targets):
                if isinstance(item, str):
                    s = item
                elif isinstance(item, list):
                    s, x = item
                    require(close(x, row["QED"], 0.00051))
                else:
                    d = fields(item)
                    s = d["smiles"]
                    require(close(d["qed"], row["QED"], 0.00051))
                require(canonical(s) == canonical(row["smiles"]))
        return "yes", 'Filtered PAINS hits and checked QED order. The final all-invalid group can be empty.'
    if q == 59 and stage == "P0":
        require(
            "MolFromSmiles" in src
            and "(" in src
            and ")" in src
            and ("replace" in src or "split" in src or "re.sub" in src)
        )
        for (_, ref), v in zip(examples, values):
            d = fields(v)
            if d:
                a = get(
                    d,
                    "success",
                    "successcount",
                    "successful",
                    "successfullyparsed",
                    "parsed",
                    "successfulcount",
                    "parsedcount",
                    "numsuccess",
                    "totalsuccess",
                )
                b = get(
                    d,
                    "failed",
                    "failure",
                    "failedcount",
                    "failurecount",
                    "unsuccessful",
                    "failures",
                    "numfailed",
                    "totalfailed",
                )
                for name in ("valid", "repaired"):
                    if type(d.get(name)) is int:
                        require(d[name] == ref[name])
            else:
                a, b = v
            require(
                type(a) is int
                and type(b) is int
                and a == ref["valid"] + ref["repaired"]
                and b == ref["failed"]
            )
        return "yes", 'Both sets of success and failure counts agree with parsing the entire string after repair.'
    return iterative(q, stage, args, values, src, rec)


def iterative(q, stage, args, values, src, rec):
    require(stage == "P0" and q in {54, 55, 57})
    traces = rec.get("descriptor_trace")
    require(traces and all(0 < len(t) < 60 for t in traces))
    for arg, v, events in zip(args, values, traces, strict=True):
        if q == 54:
            require(re.search(r"random|choice|shuffle|randint", src))
            final, count = v
            require(type(count) is int and count >= 0)
            path = [(s, x) for name, s, x in events if name in {"CalcTPSA", "TPSA"}]
            require(
                canonical(path[0][0]) == canonical(arg[0])
                and canonical(final) == canonical(path[-1][0])
                and len(path) == count + 1
            )
            for j, (s, x) in enumerate(path):
                m = molecule(s)
                require(close(D.TPSA(m), x) and (60 <= x <= 90) == (j == count))
                if j:
                    parent = molecule(path[j - 1][0])
                    require(
                        m.HasSubstructMatch(parent)
                        and m.GetNumHeavyAtoms() > parent.GetNumHeavyAtoms()
                        and D.NumHeteroatoms(m) > D.NumHeteroatoms(parent)
                    )
        elif q == 55:
            final, score = v
            path = [(canonical(s), x) for name, s, x in events if name == "qed"]
            require(path[0][0] == canonical(arg[0]) and len(path) >= 3)
            best = -1
            stall = 0
            for j, (s, x) in enumerate(path):
                m = molecule(s)
                require(scaffold(m) == scaffold(molecule(arg[0])) and close(x, D.qed(m), 1e-7))
                if x > best:
                    best = x
                    stall = 0
                else:
                    stall += 1
                require((stall == 2) == (j == len(path) - 1))
            require(close(score, best, 0.00051) and (canonical(final), best) in path)
        else:
            low, high = arg
            target = molecule(v)
            require(scaffold(target) == "c1ccccc1" and low <= D.MolWt(target) <= high)
            path = [(s, x) for name, s, x in events if name in {"MolWt", "ExactMolWt", "CalcExactMolWt"}]
            require(canonical(path[0][0]) == "c1ccccc1" and canonical(path[-1][0]) == canonical(v))
            require(low <= path[-1][1] <= high)
            # Check actual behavior after exceeding the limit or an explicit rejection in a search loop.
            tree = ast.parse(src)
            require(
                any(
                    isinstance(node, ast.If)
                    and any(isinstance(op, (ast.Gt, ast.GtE)) for op in ast.walk(node.test))
                    and any(
                        isinstance(st, (ast.Continue, ast.Break))
                        or (isinstance(st, ast.Call) and getattr(st.func, "attr", "") == "pop")
                        for st in ast.walk(node)
                    )
                    for node in ast.walk(tree)
                )
            )
            require(any(s != "c1ccccc1" and canonical(s) != canonical(v) and x < low for s, x in path))
    return "yes", {
        54: 'Verified polar additions, TPSA, stop range and number of steps. Zero steps are valid if already in range.',
        55: 'Recomputed QED by round. Checked the core, best structure and score, stopping after two rounds without improvement.',
        57: 'Verified benzene, substitutions, backtracking and final MW in range.',
    }[q]


def frontier(library, rows):
    # Accept either TPSA minimization under the cap or a hard cap followed
    # by minimizing distance to 2. Use a single convention on all fixtures.
    data = {}
    for s in library:
        m = molecule(s)
        if D.TPSA(m) < 120:
            data[canonical(s)] = (abs(D.MolLogP(m) - 2), D.TPSA(m))
    front = {
        s
        for s, (d, t) in data.items()
        if not any(dx <= d and tx <= t and (dx < d or tx < t) for dx, tx in data.values())
    }
    selected = set()
    require(isinstance(rows, list) and rows)
    for r in rows:
        if isinstance(r, str):
            s = r
        elif isinstance(r, dict):
            s = fields(r)["smiles"]
        else:
            s = r[0]
        m = molecule(s)
        if isinstance(r, dict):
            f = fields(r)
            for name, target in (
                ("logp", D.MolLogP(m)),
                ("tpsa", D.TPSA(m)),
                ("logpdeviation", abs(D.MolLogP(m) - 2)),
                ("logpdistance", abs(D.MolLogP(m) - 2)),
            ):
                if name in f:
                    require(close(f[name], target))
            if "index" in f:
                require(0 <= f["index"] < len(library) and canonical(library[f["index"]]) == canonical(s))
        elif isinstance(r, list):
            require(len(r) == 3 and close(r[1], D.MolLogP(m)) and close(r[2], D.TPSA(m)))
        selected.add(canonical(s))
    require(len(selected) == len(rows) and selected == front)


def diverse(library, rows, gen):
    require(isinstance(rows, list) and rows)
    options = {}
    for s in library:
        m = molecule(s)
        if D.MolWt(m) <= 500 and D.MolLogP(m) <= 5 and D.NumHDonors(m) <= 5 and D.NumHAcceptors(m) <= 10:
            options[canonical(s)] = gen.GetFingerprint(m)
    pick = [canonical(s) for s in rows]
    require(len(set(pick)) == len(pick) and set(pick) <= options.keys())
    sim = lambda s, t: DataStructs.TanimotoSimilarity(options[s], options[t])
    require(all(sim(s, t) < 0.4 for s, t in combinations(pick, 2)))
    require(all(any(sim(s, t) >= 0.4 for t in pick) for s in options))


@lru_cache(maxsize=24)
def recombinations(library):
    fragments = set().union(*(BRICS.BRICSDecompose(molecule(s)) for s in library))
    pool = [Chem.MolFromSmiles(s) for s in sorted(fragments)]
    generated = set()
    for j, m in enumerate(BRICS.BRICSBuild(pool, scrambleReagents=False)):
        if j > 2500:
            break
        if not Chem.SanitizeMol(m, catchErrors=True):
            generated.add(Chem.MolToSmiles(m))
    return generated - set(map(canonical, library))


def design(q, stage, args, values, examples, src, rec):
    if q == 7 and stage == "P1":
        for a, v in zip(args, values):
            p, formula = unpack(v, "molecular_formula")
            five(7, a, p, None)
            require(
                RD.CalcMolFormula(molecule(p)) == formula
                and all(atom.GetAtomicNum() == 6 for atom in molecule(p).GetAtoms())
            )
        return "yes", 'Verified carbon count, formula and conversion between a cycloalkane and an acyclic monoalkene.'
    require(stage == "P0")
    if q == 3:
        for j, ((s,), v) in enumerate(zip(args, values)):
            require(isinstance(v, list) and all(isinstance(x, str) for x in v))
            if len(v) < 10:
                return "no", f'Example {j + 1} requires ten distinct side-chain derivatives but gives {len(v)}.'
            require(len(v) == 10 and len(set(map(canonical, v))) == 10)
            for x in v:
                p = molecule(x)
                core = p.GetSubstructMatch(molecule(s))
                require(core and len(core) < p.GetNumHeavyAtoms())
                require(
                    sum((b.GetBeginAtomIdx() in core) != (b.GetEndAtomIdx() in core) for b in p.GetBonds())
                    == 1
                )
        return "yes", 'Each set contains ten distinct connected molecules retaining the core and one attachment per side chain. Cyclic branches are allowed.'
    if q == 23 and "MolLogP" in src:
        for j, v in enumerate(values):
            require(isinstance(v, str))
            if "." in v:
                return "no", f'Example {j + 1} returned disconnected fragments instead of one connected molecule.'
            lp = D.MolLogP(molecule(v))
            if lp < 1.99 or lp > 3.01:
                return "no", f'Example {j + 1} has recomputed Crippen LogP {lp:.4f}, outside [2, 3].'
    if q in (37, 49):
        clusters(q, args, values, src)
        return "yes", 'Recomputed Butina clusters with the supplied Morgan parameters and distance threshold.' + (
            'Selected a highest-QED molecule in each cluster.' if q == 37 else 'Removed Rule of Five failures and kept one representative per cluster.'
        )
    if q == 62:
        quality(examples, values, src)
        return "yes", 'Checked validity, uniqueness, novelty, internal diversity and distributions of MW, LogP and QED.'
    if q == 5:
        for ((library,), ref), v in zip(examples, values, strict=True):
            require(type(v) is str and 0 < len(v) < 256 and "*" not in v and "$" not in v)
            pattern = Chem.MolFromSmarts(v)
            expected = Chem.MolFromSmarts(ref["smarts"])
            require(
                pattern
                and pattern.GetNumAtoms() == expected.GetNumAtoms()
                and pattern.GetNumBonds() == expected.GetNumBonds()
            )
            require(
                len(Chem.GetMolFrags(pattern)) == 1 and all(a.GetAtomicNum() == 6 for a in pattern.GetAtoms())
            )
            require(all(molecule(s).HasSubstructMatch(pattern) for s in library))
        return (
            "yes",
            'Applied each SMARTS to every input. Verified connectivity and MCS atom and bond counts, allowing extra ring constraints.',
        )
    if q == 34:
        require("TPSA" in src and "LogP" in src)
        for (library,), v in zip(args, values):
            frontier(library, v)
        return "yes", 'Recomputed the nondominated set for absolute LogP deviation from 2 and TPSA below 120. Verified all reported properties.'
    if q == 39:
        size, chiral = morgan_params(src)
        require(re.search("HDonor|HBD", src, re.I) and re.search("HAccept|HBA", src, re.I) and "LogP" in src)
        gen = FG.GetMorganGenerator(radius=2, fpSize=size, includeChirality=chiral)
        for (library,), v in zip(args, values):
            diverse(library, v, gen)
        return (
            "yes",
            'All four Lipinski conditions hold. Pairwise Tanimoto is below 0.4 with the declared Morgan settings. Every omitted eligible item is similar to a selection.',
        )
    if q == 52:
        require("BRICSBuild" in src and ("BRICSDecompose" in src or "BreakBRICSBonds" in src))
        for (library,), v in zip(args, values):
            if isinstance(v, dict):
                v = get(v, "generated_molecules", "generated", "new_molecules", "molecules")
            require(isinstance(v, list) and v)
            allowed = recombinations(tuple(library))
            for r in v:
                if isinstance(r, dict):
                    s, x = fields(r)["smiles"], fields(r)["qed"]
                else:
                    s, x = r
                require(canonical(s) in allowed and close(x, D.qed(molecule(s)), 0.00051))
        return "yes", 'Re-enumerated BRICS fragments. All products can be assembled, exclude original inputs and have verified QED.'
    if q == 44:
        require("sascorer" in src.lower())
        for (s,), v in zip(args, values):
            m = molecule(s)
            if isinstance(v, dict):
                v = get(v, "derivatives", "screened_derivatives")
            if D.MolWt(m) >= 450 and empty(v):
                continue
            require(isinstance(v, list) and v)
            for r in v:
                d = fields(r)
                p = molecule(d["smiles"])
                require(
                    p.HasSubstructMatch(m)
                    and p.GetNumHeavyAtoms() == m.GetNumHeavyAtoms() + 1
                    and D.MolWt(p) < 450
                )
                require(sum(a.GetAtomicNum() in (9, 17, 35, 53) for a in p.GetAtoms()) == 1)
                require(close(get(d, "syntheticcomplexity", "sascore", "sa"), sa(d["smiles"])))
                mw = get(d, "mw", "molecularweight")
                if mw is not None:
                    require(close(mw, D.MolWt(p)) or close(mw, D.ExactMolWt(p)))
        return "yes", 'Verified single halogenation, MW < 450 and RDKit SA. The last parent already exceeds the limit, so an empty set is valid.'


def check_graph(examples, values, src):
    require(morgan_params(src) == (2048, False))
    for ((lib,), ref), v in zip(examples, values, strict=True):
        d = fields(v)
        matrix = d["similaritymatrix"]
        best = max(ref["graph"][a][b] for a, b in combinations(range(len(lib)), 2))
        for j, (row, expected) in enumerate(zip(matrix, ref["graph"], strict=True)):
            for k, (x, y) in enumerate(zip(row, expected, strict=True)):
                require(close(x, y, 0.000051) or j == k and x == 0)
        pair = get(d, "indexpair", "mostsimilarpair", "pair")
        if isinstance(pair, dict):
            pair = pair["indices"]
        require(sorted(pair) == sorted(ref["pair"]))
        if "maxsimilarity" in d:
            require(close(d["maxsimilarity"], best, 0.000051))
        for name in ("mostsimilarsmiles", "smilespair", "mostsimilarpairsmiles"):
            if name in d:
                require([canonical(s) for s in d[name]] == [canonical(lib[n]) for n in pair])
        smarts = get(d, "mcssmarts", "mcs")
        if isinstance(smarts, dict):
            smarts = smarts["smarts"]
        require(len(smarts) < 128 and not re.search(r"\*|\$|,|;", smarts))
        m = Chem.MolFromSmarts(smarts)
        refmol = Chem.MolFromSmarts(ref["mcs"])
        require(
            m
            and m.GetNumAtoms() == refmol.GetNumAtoms()
            and m.GetNumBonds() == refmol.GetNumBonds()
            and all(molecule(lib[n]).HasSubstructMatch(m) for n in pair)
        )


def clusters(q, args, values, src):
    size, chiral = morgan_params(src)
    gen = FG.GetMorganGenerator(radius=2, fpSize=size, includeChirality=chiral)
    tree = ast.parse(src)
    (fn,) = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "level_function"]
    defaults = {a.arg: v for a, v in zip(reversed(fn.args.args), reversed(fn.args.defaults))}
    (c,) = [
        n
        for n in ast.walk(tree)
        if isinstance(n, ast.Call) and getattr(n.func, "attr", None) == "ClusterData"
    ]
    kw = {x.arg: x.value for x in c.keywords}
    require(len(c.args) == 3 and ast.literal_eval(kw["isDistData"]) is True)
    reorder = ast.literal_eval(kw["reordering"]) if "reordering" in kw else False
    t = c.args[2]
    if isinstance(t, ast.Name):
        t = defaults[t.id]
    threshold = ast.literal_eval(t)
    require(0 < threshold < 1 and type(reorder) is bool)
    if q == 49:
        require("LogP" in src and re.search("HDonor|HBD", src, re.I) and re.search("HAccept|HBA", src, re.I))
    for (library,), v in zip(args, values):
        mols = [molecule(s) for s in library]
        if q == 49:
            mols = [
                m
                for m in mols
                if D.MolWt(m) <= 500
                and D.MolLogP(m) <= 5
                and D.NumHDonors(m) <= 5
                and D.NumHAcceptors(m) <= 10
            ]
        fps = [gen.GetFingerprint(m) for m in mols]
        dist = [1 - DataStructs.TanimotoSimilarity(x, y) for j, x in enumerate(fps) for y in fps[:j]]
        groups = Butina.ClusterData(dist, len(fps), threshold, isDistData=True, reordering=reorder)
        require(isinstance(v, list) and len(v) == len(groups))
        selected = Counter(canonical(s) for s in v)
        for g in groups:
            top = max(D.qed(mols[i]) for i in g)
            choices = {Chem.MolToSmiles(mols[i]) for i in g if q == 49 or abs(D.qed(mols[i]) - top) < 1e-8}
            (name,) = [s for s in choices if selected[s] > 0]
            selected[name] -= 1
        require(not any(selected.values()))


def quality(examples, values, src):
    require("Morgan" in src and "Tanimoto" in src)
    for ((generated, _), ref), v in zip(examples, values, strict=True):
        d = fields(v)
        metrics = fields(get(d, "metrics", "summary") or v)
        for key, value in ref["metrics"].items():
            require(close(metrics[key.replace("_", "")], value, 0.00051))
        props = fields(d["propertydistributions"])
        valid = [canonical(x) for x in generated if Chem.MolFromSmiles(x)]
        for key, fn in (("mw", D.MolWt), ("logp", D.MolLogP), ("qed", D.qed)):
            desired = sorted(fn(molecule(x)) for x in set(valid))
            values = fields(props[key])
            stats = fields(values.get("stats", props[key]))
            require(close(stats["mean"], statistics.mean(desired), 0.00051))
            for name, func in (
                ("std", statistics.pstdev),
                ("median", statistics.median),
                ("min", min),
                ("max", max),
            ):
                if name in stats:
                    require(close(stats[name], func(desired), 0.00051))
            require("std" in stats or ("min" in stats and "max" in stats))
            if "values" in values:
                require(
                    all(close(x, y, 0.00051) for x, y in zip(sorted(values["values"]), desired, strict=True))
                )
