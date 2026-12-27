"""Output diagnostics, not pass/fail rules. Only enumerate edits the current turn supports."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
import json

from rdkit import Chem
from rdkit.Chem import Descriptors as D
from evaluate.v2.chemistry import mol, canon
from evaluate.v2 import edits

ADD = dict(L2Q15=("F",), L2Q16=("Cl",), L2Q17=("Br",), L2Q18=("I",),
           L2Q41=("C",), L2Q42=("O",), L2Q43=("F", "Cl", "Br", "I"))
NO_SIGNALS = {"no valid swap", "no distinct valid product", "no feasible edit found"}
PRODUCT_FIELDS = ("product", "product_smiles", "perturbed_smiles", "modified_smiles",
                  "final_smiles", "final_molecule", "final", "smiles", "molecule", "mol")
NOTES = {
    "L2Q35": 'Generate one molecule per call without arguments. Repeated identical results require a randomness check.',
    "L2Q37": 'Check a single atom deletion. P0 allows multiple fragments. The follow-up requires connectivity.',
    "L2Q38": 'Check removal of one branch from a junction or ring. Inspect the code for other branch definitions.',
    "L2Q39": 'P0 allows swaps of identical elements or symmetric sites. An unchanged graph does not prove a swap. Renumbering alone leaves the structure unchanged.',
    "L2Q40": 'Check a change of one bond between single, double and triple. A single atom has no bond to change.',
    "L2Q44": 'Preserve stereochemistry and deduplicate strings. C permits one spelling. Other examples require at least two. Check the attempt limit.',
    "L3Q40": 'One element substitution is verifiable. Other atom-level edits may be valid.',
    "L3Q41": 'P0 permits bond edits. The follow-up requires one nonaromatic bond to change order by one.',
    "L3Q42": 'Check ring retention and attachment of one new side chain. For follow-ups verify old group, new group and site.',
    "L3Q43": 'Check ring opening or closure. Ring expansion or contraction may also work. CCC cannot open a ring but can close to C1CC1.',
    "L4Q54": 'Check final TPSA in [60, 90]. Verify iterations, additions and stop conditions separately.',
    "L4Q56": 'Compare final states. Keeping the input is valid without improvement. Verify mutations, decisions and ten iterations separately.',
}


def hint(k, stage):
    if k == "L2Q39" and stage != "P0":
        return 'The follow-up requires different elements, a changed product and unchanged connectivity. Check explicit reporting when no product qualifies.'
    if k in ("L3Q40", "L3Q43") and stage == "P2":
        return ('Replace one heavy atom with C, N or O and preserve bonds and connectivity.' if k == "L3Q40" else
                'Open one nonaromatic ring single bond and cap with H. The product must stay connected.') + 'Check the site description separately.'
    if k == "L2Q35" and stage == "P1":
        return 'Require net charge zero, one component, C/N/O/H only and 4–8 heavy atoms.'
    if k in ADD:
        if k in ("L2Q15", "L2Q16", "L2Q17", "L2Q18"):
            return ('P0 permits replacing any one hydrogen, including those on heteroatoms.' if stage == "P0"
                    else 'Replace a carbon-bound hydrogen only. Check the original carbon index.')
        return 'Verify replacement of H by the specified group. Carbon and heteroatom sites are listed separately. Both are allowed.' + ('Check the site description separately.' if stage != "P0" else "")
    note = NOTES[k]
    if stage != "P0" and k in {"L2Q37","L2Q38","L2Q40","L3Q40","L3Q41","L3Q43"}:
        note += 'Check the site description separately.'
    if k == "L4Q56" and stage == "P1":
        note += 'For a changed structure also check for fewer Lipinski violations.'
    return note


@lru_cache(10000)
def key(smiles):
    if not isinstance(smiles, str) or not smiles or len(smiles) > 2048 or any(c.isspace() for c in smiles):
        raise ValueError("Not a single SMILES")
    return canon(smiles)


@lru_cache(512)
def witnesses(k, stage, s):
    # A structure outside the enumerated set is an unresolved edit, never a general failure.
    m = mol(s)
    products = defaultdict(set)

    def add(rw, sites=()):
        if not rw.GetNumAtoms() or Chem.SanitizeMol(rw, catchErrors=True):
            return
        if stage != "P0" and len(Chem.GetMolFrags(rw)) != 1:
            return
        out = Chem.MolToSmiles(rw)
        if out != key(s):
            products[out].add(tuple(sites))

    if k in ADD:
        mh = Chem.AddHs(m)
        for atom in m.GetAtoms():
            i = atom.GetIdx()
            if k in ("L2Q15","L2Q16","L2Q17","L2Q18") and stage != "P0" and atom.GetAtomicNum() != 6:
                continue
            hydrogens = [a.GetIdx() for a in mh.GetAtomWithIdx(i).GetNeighbors() if a.GetAtomicNum() == 1]
            if hydrogens:
                for symbol in ADD[k]:
                    rw = Chem.RWMol(mh)
                    rw.ReplaceAtom(hydrogens[0], Chem.Atom(symbol))
                    if not Chem.SanitizeMol(rw, catchErrors=True):
                        add(Chem.RemoveHs(rw), (i,))
    elif k == "L2Q39":
        for i, j in combinations(range(m.GetNumAtoms()), 2):
            rw = Chem.RWMol(m)
            a, b = rw.GetAtomWithIdx(i), rw.GetAtomWithIdx(j)
            x, y = a.GetAtomicNum(), b.GetAtomicNum()
            if x != y:
                a.SetAtomicNum(y)
                b.SetAtomicNum(x)
                add(rw, (i, j))
    elif k == "L2Q37":
        for i in range(m.GetNumAtoms()):
            rw = Chem.RWMol(m)
            rw.RemoveAtom(i)
            add(rw, (i,))
    elif k == "L2Q38":
        for b in m.GetBonds():
            if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
                continue
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            for anchor, side in ((i, j), (j, i)):
                a = m.GetAtomWithIdx(anchor)
                if a.GetDegree() < 3:
                    continue
                rw = Chem.RWMol(m)
                rw.RemoveBond(i, j)
                branch = next(f for f in Chem.GetMolFrags(rw) if side in f)
                if any(m.GetAtomWithIdx(n).IsInRing() for n in branch):
                    continue
                for n in sorted(branch, reverse=True):
                    rw.RemoveAtom(n)
                add(rw, (side,))
    elif k == "L3Q40" and stage != "P2":
        for i in range(m.GetNumAtoms()):
            for symbol in ("C","N","O","F","S","Cl","Br","I","P","B","Si"):
                rw = Chem.RWMol(m)
                rw.ReplaceAtom(i, Chem.Atom(symbol))
                add(rw, (i,))
    elif k == "L3Q43" and stage in ("P0", "P1"):
        products.update(edits.options(k, s))
        for fragment in Chem.GetMolFrags(m):
            for i, j in combinations(fragment, 2):
                if m.GetBondBetweenAtoms(i, j) is not None:
                    continue
                if not all(m.GetAtomWithIdx(n).GetNumImplicitHs() for n in (i, j)):
                    continue
                rw = Chem.RWMol(m)
                rw.AddBond(i, j, Chem.BondType.SINGLE)
                add(rw, (i, j))
    elif k in edits.LOCAL:
        return edits.options("L2Q40" if k == "L3Q41" and stage == "P0" else k, s)
    return dict(products)


def no_site(k, stage, s):
    if k == "L2Q39":
        return not witnesses(k, stage, s)
    if k in ("L2Q37", "L2Q40", "L3Q41"):
        return mol(s).GetNumAtoms() < 2
    if k == "L2Q38":
        return all(b.IsInRing() for b in mol(s).GetBonds())
    if k == "L3Q43":
        return not witnesses(k, stage, s) if stage == "P2" else False
    return False


def unpack(value):
    if isinstance(value, dict):
        return next((value[f] for f in PRODUCT_FIELDS if f in value), value)
    if isinstance(value, list) and len(value) == 2 and type(value[1]) is int:
        return value[0]
    return value


def index_of(value):
    if isinstance(value, list) and len(value) == 2:
        return value[1]
    if isinstance(value, dict):
        return next((value[f] for f in ("carbon_index", "site", "site_atom_idx", "site_atom_index")
                     if f in value), None)


def spelling(stage, s, value):
    words = value.get("smiles", value.get("unique_smiles")) if isinstance(value, dict) else value
    if not isinstance(words, list) or not all(isinstance(w, str) for w in words):
        return "unknown", ""
    if not words:
        return "empty", ""
    if len(words) > 100 or len(set(words)) != len(words) or len(words) < (1 if s == "C" else 2):
        return "mismatch", ""
    if any(key(w) != key(s) for w in words):
        return "mismatch", ""
    if stage != "P0":
        attempts = value.get("attempts") if isinstance(value, dict) else None
        if type(attempts) is not int or not len(words) <= attempts <= 100:
            return "mismatch", ""
    return "verified", json.dumps(sorted(words))


def violations(m):
    return sum((D.MolWt(m)>500, D.MolLogP(m)>5, D.NumHDonors(m)>5, D.NumHAcceptors(m)>10))


@lru_cache(16384)
def check_structure(k, stage, s, product):
    if k == "L2Q35":
        m = mol(product)
        if stage == "P1" and not (
            4 <= m.GetNumHeavyAtoms() <= 8 and Chem.GetFormalCharge(m) == 0
            and len(Chem.GetMolFrags(m)) == 1 and all(a.GetAtomicNum() in (1,6,7,8) for a in m.GetAtoms())
        ):
            return "mismatch"
        return "verified"
    if k == "L4Q54":
        return "verified" if 60 <= D.TPSA(mol(product)) <= 90 else "outside"
    if product == key(s):
        return "same"
    if k == "L4Q56":
        if stage == "P0":
            return "changed"
        return "verified" if violations(mol(product)) < violations(mol(s)) else "mismatch"
    if k == "L3Q42":
        # All sealed examples here have one aromatic ring and one substituent.
        from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
        m = mol(product)
        if (len(Chem.GetMolFrags(m)) == 1 and MurckoScaffoldSmiles(smiles=product) == MurckoScaffoldSmiles(smiles=s)
            and sum(b.GetBeginAtom().IsInRing() != b.GetEndAtom().IsInRing() for b in m.GetBonds()) == 1):
            return "scaffold"
        return "other"
    return "verified" if product in witnesses(k, stage, s) else "other"


def classify(k, stage, s, row):
    if "error" in row:
        return "error", ""
    v = row["value"]
    x = unpack(v)
    if x is None or (isinstance(x, (str, list, dict)) and not x):
        return "empty", ""
    if isinstance(x, str) and x.lower() in NO_SIGNALS:
        return "signal", ""
    try:
        if k == "L2Q44":
            return spelling(stage, s, v)
        if not isinstance(x, str) or len(x) > 2048 or any(c.isspace() for c in x):
            return "unknown", ""
        product = key(x)
    except (ValueError, RuntimeError, OverflowError):
        return "invalid", ""
    status = check_structure(k, stage, s, product)
    if k == "L3Q43" and stage == "P1" and status == "verified":
        sites = v.get("sites") if isinstance(v, dict) else None
        if (not isinstance(sites, list) or not all(type(i) is int for i in sites)
                or tuple(sorted(sites)) not in witnesses(k, stage, s)[product]):
            return "site", product
    if k in ("L2Q15","L2Q16","L2Q17","L2Q18") and stage != "P0" and status == "verified":
        site = index_of(v)
        if type(site) is not int or (site,) not in witnesses(k, stage, s)[product]:
            return "site", product
    return status, product


def short(row):
    value = row.get("error", row.get("value"))
    text = value if isinstance(value,str) else json.dumps(value,ensure_ascii=False,separators=(",",":"))
    return text if len(text) <= 145 else text[:143] + "…"


def summarize(job, rows, seeds):
    k, stage = job["k"], job["stage"]
    if len(rows) != len(job["args"]) * seeds:
        raise ValueError("Incomplete replay")
    cases, totals = [], Counter()
    for n,arg in enumerate(job["args"]):
        s = arg[0] if arg else None
        source = mol(s) if k in ADD else None
        counts = Counter()
        sites = Counter()
        examples = {}
        structures = set()
        no = no_site(k, stage, s)
        for seed,row in enumerate(rows[n*seeds:(n+1)*seeds]):
            name,prod = classify(k,stage,s,row)
            counts[name] += 1
            if prod:
                structures.add(prod)
            if k in ADD and name == "verified":
                atoms = {source.GetAtomWithIdx(site[0]).GetAtomicNum() == 6
                         for site in witnesses(k,stage,s)[prod]}
                loc = "carbon" if atoms == {True} else "hetero" if atoms == {False} else "ambiguous"
                sites[loc] += 1
                if loc not in examples:
                    examples[loc] = [seed,short(row)]
            if name not in examples:
                examples[name] = [seed,short(row)]
        totals.update(counts)
        cases.append(dict(input=s, probe=n>=job["n"], no_site=no, counts=dict(counts), sites=dict(sites),
                          distinct=len(structures), examples=examples))
    # Signals are computed blind, before consulting human or automatic decisions.
    # Nondeterminism, or an unusual but valid alternative, is never a verdict.
    signal = ""
    if totals["invalid"] or totals["site"] or totals["mismatch"]:
        signal = "counterexample"
    elif k == "L2Q39" and stage == "P0":
        possible = [case for case in cases if not case["no_site"]]
        if (possible and all(c["counts"].get("verified") for c in possible)
                and not (set(totals) - {"verified","same","empty"})
                and not any(c["counts"].get("empty") for c in cases if not c["probe"])):
            signal = "swap_rejected" if totals["empty"] else "swap"
    elif k in ADD and stage == "P0":
        if set(totals) == {"verified"} and any(c["distinct"] > 1 for c in cases):
            signal = "alternative"
        elif totals["other"] == len(rows) or totals["same"] == len(rows):
            signal = "check_edit"
    elif k in ("L2Q35","L2Q37","L2Q38","L2Q40") and stage=="P0":
        feasible = [c for c in cases if not c["no_site"]]
        if (feasible and all(set(c["counts"])=={"verified"} for c in feasible)
                and any(c["distinct"] > 1 for c in feasible)):
            signal = "alternative"
    return dict(seeds=seeds,keyword=job["arg"],cases=cases,counts=dict(totals),
                note=hint(k,stage), signal=signal)
