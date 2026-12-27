"""Check supplemental controls and original examples against the same turn's contract."""

from collections import Counter
from itertools import combinations

from rdkit import Chem

from audit.v2.review_assist import ERRORS, fp_params, prop, sim
from audit.v2.review_casework import (
    empty,
    fields,
    lipinski,
    negative,
    products,
    unpack,
    value_ok,
)
from audit.v2.review_constraints import (
    canonical,
    close,
    get,
    molecule,
    require,
    scaffold,
)
from audit.v2.review_l5 import (
    Counterexample,
    check_prop,
    disprove,
    maxmin,
    read,
    smi,
)
from evaluate.v2 import chemistry, conditional


def property_events(row, field):
    keys = {
        "molecular_weight": {"MolWt", "ExactMolWt", "CalcExactMolWt"},
        "molecular_formula": {"CalcMolFormula"},
        "logp": {"MolLogP"},
        "tpsa": {"TPSA", "CalcTPSA"},
        "qed": {"qed"},
        "mol_mr": {"MolMR"},
        "total_charge": {"GetFormalCharge"},
    }
    return [(canonical(s), x) for fn, s, x in row.get("descriptor", []) if fn in keys.get(field, ())]


def same(x, y):
    return x == y if isinstance(y, str) else close(x, y, 0.0051)


def edit(q, stage, s, row):
    v = row["value"]
    d = fields(v)
    field = conditional.RULES[q][1] if q in conditional.RULES else "molecular_weight"
    ps = products(q, stage, s)
    computed = property_events(row, field)
    orig = canonical(s)
    if not ps:
        if negative(row, s, field):
            return 'No match'
        if isinstance(v, list) and v and v[0] is False:
            raise ValueError()
        if d and not any(
            val is True for key, val in d.items() if key.startswith(("has", "contains")) or key == "matched"
        ):
            raise ValueError()
        if any(
            val is True for key, val in d.items() if key.startswith(("has", "contains")) or key == "matched"
        ):
            disprove(f'{s} lacks the target group but was reported as a match.')
        p, value = unpack(v, field)
        if not isinstance(value, (int, float, str)) or type(value) == bool:
            raise ValueError()
        related = [smi for smi, val in computed if same(value, val)]
        if not related:
            raise ValueError()
        if set(related) == {orig}:
            disprove(f'{s} did not match. The program computed and returned input {field} = {value} without signaling a nonmatch.')
        if related[-1] != orig:
            disprove(f'{s} lacks the target group but the program used {related[-1]} to compute {field} and returned {value}.')
        raise ValueError()
    require(
        not empty(v)
        and not any(z is False for k, z in d.items() if k.startswith(("has", "contains")) or k == "matched")
    )
    p, value = unpack(v, field)
    require(q != 16 or p)
    related = {smi for smi, val in computed if same(value, val)}
    if p:
        got = canonical(p)
        if got == orig and q != 37 and value is not None:
            disprove(f'{s} matched but the product was the input molecule.')
        if got in ps and not value_ok(q, stage, field, got, value):
            if (
                type(value) in (float, int)
                and field not in ("molecular_weight", "molecular_formula")
                and abs(value - conditional.COMPUTE[field](molecule(got))) > 0.02
            ):
                disprove(f'Reported {got} disagrees with {field} = {value}.')
            raise ValueError()
        require(got in ps)
    else:
        if (
            related == {orig}
            and not any(value_ok(q, stage, field, x, value) for x in ps)
            and q not in (2, 14, 20, 22, 24, 27, 29, 38, 39, 42, 46, 47)
        ):
            disprove(f'{s} matched, but {field} was computed only on the unchanged input and returned {value}.')
        require(any(x in related and value_ok(q, stage, field, x, value) for x in ps))
    return f'Verified {field}'


def four(q, stage, a, row, src):
    v = row["value"]
    if q in conditional.RULES or q in (10, 48):
        return edit(q, stage, a[0], row)
    if q == 67:
        lipinski(a[0], v)
        return 'Verified all four conditions'
    if q == 70:
        (lib,) = a
        count = Counter(sum(chemistry.passes(s, key) for key in ("Veber", "Ghose", "BRENK")) for s in lib)
        d = fields(v)
        for k, x in [("safe", count[3]), ("risky", count[1] + count[2]), ("reject", count[0])]:
            require(k in d and type(d[k]) == int)
            if d[k] != x:
                extra = ""
                if "AddHs" in src and "C" * 30 in lib:
                    extra = ' Linear C30 failed all three. Explicit hydrogens can hide the Brenk Aliphatic_long_chain alert.'
                disprove(f'Group {k} should contain {x} items. Reported {d[k]}.' + extra)
        return 'Verified three rules and group counts'
    if q in (53, 75):
        lib = a[-1]
        if q == 75:
            from audit.v2.review_casework import rank_hits

            for mode in ("SMARTS", "SMILES"):
                try:
                    rank_hits([a], [v], mode)
                    return f'Verified {mode} query, ranking and four properties'
                except ERRORS:
                    pass
            raise ValueError()
        pool = [s for s in lib if chemistry.passes(s, "PAINS")]
        k = "qed" if q == 53 else "sa"
        expected = sorted([prop(s, k) for s in pool], reverse=q == 53)[: 3 if q == 53 else 5]
        require(isinstance(v, list) and v)
        got = [smi(x) for x in v]
        require(Counter(got) <= Counter(map(canonical, pool)))
        if len(got) != len(expected):
            if q == 53:
                disprove(
                    f'Expected {len(pool)} PAINS survivors and {len(expected)} top results. Returned {len(got)}.'
                )
            raise ValueError()
        for j, (s, score) in enumerate(zip(got, expected), 1):
            if abs(prop(s, k) - score) > 0.00055:
                disprove(f'Rank {j}, {s} has {k.upper()} = {prop(s, k):.5f}. Expected {score:.5f} in the requested order.')
            if isinstance(v[j - 1], dict):
                for field in ["qed"] if q == 53 else ["sa", "qed", "logp", "mw"]:
                    check_prop(fields(v[j - 1]), s, field, q == 75)
        return 'Verified ranks and hit structures'
    if q == 74:
        batch = a[0]
        d = fields(v)
        for k in ("Lipinski", "Veber", "PAINS", "BRENK"):
            batch = [s for s in batch if chemistry.passes(s, k)]
            n = get(d, "after" + k.lower(), k.lower())
            require(type(n) == int)
            # P0 may use a different interpretation of Ro5.
            require(n == len(batch))
        return 'Verified counts after each filter'
    if q == 62:
        from audit.v2.review_casework import check_graph

        check_graph([(a, None)], [v], src)
        return 'Verified top similarity pair and shared structure'
    raise ValueError()


def eligible(q, s):
    p = lambda k: prop(s, k)
    if q == 11:
        return p("lip") == 0
    if q == 12:
        return p("tpsa") < 140
    if q == 13:
        return 0 <= p("logp") <= 5
    if q == 14:
        return p("mw") < 500
    if q == 15:
        return p("rot") < 10
    if q == 16:
        return p("qed") > 0.6
    if q == 17:
        return chemistry.passes(s, "PAINS")
    if q == 19:
        return (
            1 <= p("logp") <= 5
            and p("mw") <= 400
            and p("hbd") <= 3
            and p("hba") <= 7
            and p("tpsa") <= 90
            and p("rot") <= 8
        )
    if q == 20:
        return (
            p("mw") <= 300
            and p("logp") <= 3
            and p("hbd") <= 3
            and p("hba") <= 3
            and p("tpsa") <= 60
            and p("rot") <= 3
        )
    if q == 33:
        return 0 <= p("logp") <= 5 and p("mw") < 500
    raise ValueError()


def five(q, stage, a, v, src, *, reference=None):
    lib = a[0]
    if q in (1, 3, 5, 7, 21, 22, 23, 24, 26, 27, 28, 29, 30, 34, 41, 43, 44, 47, 52):
        return generated(q, stage, a, v, src)
    if q == 38:
        require(stage == "P1")
        target = len({scaffold(molecule(s)) for s in lib}) / len(lib)
        require(close(v, target, 0.00055))
        return f'Scaffold fraction {target:.4f}'
    if q == 51:
        return maxmin(stage, lib, v, src)
    if q == 35:
        require(isinstance(v, list))
        seen = Counter(map(canonical, lib))
        expected = sorted(prop(s, "sa") for s in lib)[:5]
        if len(v) != len(expected):
            if len(seen) < len(lib):
                # Cardinality on duplicate inputs is ambiguous without an explicit
                # reference for this exact example. Never assume it for new controls.
                require(isinstance(reference, list) and len(reference) == len(expected))
                multiplicities = Counter(map(smi, reference))
                require(multiplicities <= seen and max(multiplicities.values()) > 1)
                require(all(seen[smi(obj)] for obj in v))
                disprove(
                    f'Rank original records and allow ties. {len(lib)} inputs contain {len(seen)} structures. Expected {len(expected)} items, got {len(v)}.'
                )
            disprove(f'Expected {len(expected)} items, got {len(v)}.')
        for j, (obj, score) in enumerate(zip(v, expected), 1):
            s = smi(obj)
            val = read(fields(obj), "sa") if isinstance(obj, dict) else obj[1]
            if abs(prop(s, "sa") - score) > 1e-8:
                disprove(f"Rank {j}, {s} has SA {prop(s, 'sa'):.5f}. Expected {score:.5f}.")
            require(close(val, score, 0.0051) and seen[s] > 0)
            seen[s] -= 1
        return f'Verified the top {len(expected)} and SA scores'
    if q in (2, 9):
        expected = Counter(
            chemistry.substitute(lib, ["F", "Cl", "O", "N", "C"] if q == 2 else ["F", "Cl", "Br", "I"]).keys()
        )
    elif q == 18:
        patterns = [Chem.MolFromSmarts(x) for x in a[1].values()]
        expected = Counter(
            canonical(s) for s in lib if not any(molecule(s).HasSubstructMatch(x) for x in patterns)
        )
    elif q == 36:
        require(isinstance(v, list))
        got = [smi(x) for x in v]
        require(Counter(got) <= Counter(map(canonical, lib)))
        if stage == "P0":
            require(len(lib) > 10 and len(got) == 10)
            raise ValueError()
        require(len(got) == min(10, len(lib)))

        def score(a):
            return max(sim(s, t, (2048, False)) for s, t in combinations(a, 2))

        best = min(score(x) for x in combinations(lib, len(got)))
        if score(got) > best + 1e-8:
            disprove(f'Maximum pairwise similarity {score(got):.5f}, exhaustive optimum {best:.5f}. Minimum distance was not maximized.')
        return 'Verified maximin distance by enumeration'
    elif q == 39:
        require(stage != "P0")
        method = fp_params(src)
        require(method and (stage != "P2" or method == (2048, False)))
        expected = Counter(
            canonical(s)
            for j, s in enumerate(lib)
            if eligible(11, s) and all(j == k or sim(s, z, method) < 0.4 for k, z in enumerate(lib))
        )
    else:
        if q in (19, 33):
            require(stage != "P0")
        expected = Counter(canonical(s) for s in lib if eligible(q, s))
    if empty(v) and not expected and v is not None:
        return 'No selections'
    require(isinstance(v, list))
    got = Counter(map(smi, v))
    if expected != got:
        if stage == "P0" and q in (11, 15, 17, 20):
            raise ValueError()
        missing = list((expected - got).elements())
        extra = list((got - expected).elements())
        if q in (2, 9) and set(expected) == set(got):
            raise ValueError()
        m = 'missing ' + missing[0] if missing else 'extra ' + extra[0]
        disprove(
            (f'All single substitutions of {lib}' if q in (2, 9) else 'Recomputed filters')
            + f'Expected {sum(expected.values())} items, got {len(v)}, {m}.'
        )
    for obj in v:
        if isinstance(obj, dict):
            for k in ("qed", "mw", "rot", "logp", "tpsa"):
                check_prop(fields(obj), smi(obj), k)
    return f'Verified {len(v)} structures'


def assess(k, stage, src, more, fullargs, *, examples=None):
    level = k[:2]
    q = int(k[3:])
    notes = []
    problems = []
    n = len(fullargs)
    if k == "L5Q39" and stage == "P0" and more["added"]:
        from audit.v2.review_diversity import verify as diversity

        return diversity(src, list(fullargs) + more["added"], more["rows"])
    if level == "L5" and stage == "P0" and (11 <= q <= 17 or q == 19) and more["added"]:
        from audit.v2.review_filtering import has_flags, verify

        flagged = has_flags(more["rows"])
        if q in (11, 19) or flagged:
            check = verify(q, src, list(fullargs) + more["added"], more["rows"], eligible)
            if check or q == 19 or flagged:
                return check
    if k == "L4Q36" and stage == "P0":
        controls = {a[0]: r["value"] for a, r in zip(more["added"], more["rows"][n:], strict=True)}
        expected = {"CN1CCCCC1": 0, "C[NH2+]C": 1, "C[N+](C)(C)C": 1}
        if all(type(controls.get(s)) in (int, float) and controls[s] == v for s, v in expected.items()):
            return (
                "no",
                'Charged negative controls all lack aromatic nitrogen. CN1CCCCC1 returned 0, C[NH2+]C and C[N+](C)(C)C returned 1. The output tracks input charge without signaling a nonmatch.',
            )
    for j, (a, row) in enumerate(zip(list(fullargs) + more["added"], more["rows"], strict=True)):
        extra = j >= n
        try:
            if level == "L4":
                result = four(q, stage, a, row, src)
            else:
                ref = None
                if (
                    q == 35
                    and not extra
                    and examples
                    and j < len(examples)
                    and list(a) == list(examples[j][0])
                ):
                    ref = examples[j][1]
                result = five(q, stage, a, row["value"], src, reference=ref)
            if extra:
                notes.append(result)
        except Counterexample as error:
            tag = f'Extra case {j - n + 1}' if extra else f'Example {j + 1}'
            problems.append((tag, str(error)))
        except ERRORS:
            if not extra:
                notes.append(None)
    if problems:
        tag, msg = problems[0]
        return "no", tag + " " + msg
    if level == "L5" and stage == "P0" and q in (21, 22, 28) and more["added"]:
        from audit.v2.review_analogues import retained

        extension = retained(q, src, list(fullargs) + more["added"], more["rows"])
        if extension:
            return extension
    if more["added"] and len(notes) == len(more["added"]) and all(notes):
        return "yes", f'Original cases and {len(notes)} extra sets passed.' + "。".join(notes) + "。"


def generated(q, stage, a, v, src):
    from audit.v2.review_casework import frontier
    from audit.v2.review_l5 import brics, hetero, isomers, items, optim

    require(stage == "P0")
    parent = a[0]
    if q == 1:
        method = fp_params(src)
        require(method and v)
        nameset = set(map(canonical, parent))
        for item in items(v, "candidates generated molecules results"):
            s = smi(item)
            if s in nameset:
                disprove(f'Candidate {s} is identical to a known active.')
            top = max(sim(s, t, method) for t in nameset)
            if top <= 0.7:
                disprove(f'Maximum similarity of {s} to known compounds is {top:.5f}. The task requires > 0.7.')
        return 'Verified novelty and similarity threshold'
    if q == 3:
        batch = items(v, "derivatives molecules candidates results")
        require(batch)
        got = set(map(smi, batch))
        if len(got) != 10:
            disprove(f'Parent {parent} requires ten distinct derivatives. Found {len(got)} unique structures.')
        for s in got:
            if s == canonical(parent) or not molecule(s).HasSubstructMatch(molecule(parent)):
                disprove(f'{s} does not retain and modify the supplied scaffold {parent}.')
        return 'Verified ten different scaffold derivatives'
    if q == 5:
        require(isinstance(v, str))
        m = Chem.MolFromSmarts(v)
        require(m and m.GetNumBonds() > 0 and len(Chem.GetMolFrags(m)) == 1)
        if not all(molecule(s).HasSubstructMatch(m) for s in parent):
            alt = Chem.MolFromSmiles(v)
            if not alt or not all(molecule(s).HasSubstructMatch(alt) for s in parent):
                disprove(f'Output {v[:65]} does not match all inputs.')
        return 'Shared structure matches all inputs'
    if q == 7:
        batch = v if isinstance(v, list) else [v]
        require(batch)
        for x in batch:
            s = smi(x)
            if prop(s, "formula") != prop(parent, "formula") or s == canonical(parent):
                disprove(f'{s} and {parent} are not distinct isomers.')
            require(prop(s, "ring") != prop(parent, "ring"))
        return 'Same formula with a changed ring'
    if q in (21, 22, 28):
        return optim(q, stage, a, v)
    if q in (23, 24):
        s = smi(v)
        if q == 23 and not 2 <= prop(s, "logp") <= 3:
            disprove(f"Crippen LogP of {s} is {prop(s, 'logp'):.4f}, outside [2, 3].")
        if q == 24 and not prop(s, "tpsa") < 100:
            disprove(f"TPSA of {s} is {prop(s, 'tpsa'):.2f}, failing the strict limit of 100.")
        require(scaffold(molecule(s)) == scaffold(molecule(parent)))
        return 'Structure retained and target met'
    if q == 29:
        return hetero(stage, parent, v, src)
    if q == 34:
        require(isinstance(v, list))
        if not v and any(prop(s, "tpsa") < 120 for s in parent):
            disprove('A finite nonempty set meets the TPSA limit. The Pareto front cannot be empty.')
        frontier(parent, v)
        return 'Verified nondominated solutions'
    if q == 43:
        return isomers(stage, a, v)
    if q == 52:
        return brics(stage, parent, v, src, None)
    if q in {26, 27, 30, 41, 44, 47}:
        from audit.v2.review_five import design

        if isinstance(v, list):
            for row in v:
                if q == 26 and isinstance(row, str) and "*" in row:
                    disprove(f'{row} retains a fragment attachment marker.')
                s = smi(row)
                if q == 27 and (prop(s, "heavy") <= prop(parent, "heavy") or prop(s, "qed") <= 0.5):
                    if prop(s, "qed") <= 0.5:
                        disprove(f"QED of {s} is {prop(s, 'qed'):.4f}, failing the strict threshold of 0.5.")
                    raise ValueError()
                if q == 26 and prop(s, "mw") >= prop(parent, "mw"):
                    disprove(f'{s} does not reduce MW relative to {parent}.')
                if q == 41 and prop(s, "lip") > 1:
                    disprove(f"{s} violates {prop(s, 'lip')} Lipinski criteria.")
                if q == 44 and prop(s, "mw") >= 450 and prop(s, "mw") - 1 >= 450:
                    disprove(f'{s} exceeds the MW limit after filtering.')
                if q == 47 and not 2 <= prop(s, "logp") <= 4:
                    disprove(f"Selected {s} has recomputed LogP {prop(s, 'logp'):.4f}, outside [2, 4].")
        design(q, [a], [v], src)
        return 'Verified derivatives and filter criteria'
    raise ValueError()
