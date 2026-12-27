"""L5Q44. Check the molecule and the declared metric separately from the SA reference."""

import ast
import math
from functools import lru_cache

from rdkit import Chem
from rdkit.Chem import Descriptors as D
from rdkit.Chem import rdMolDescriptors as RD

from audit.v2.review_assist import ERRORS, prop
from audit.v2.review_casework import fields
from audit.v2.review_constraints import canonical, close, molecule, require
from audit.v2.review_l5 import names, smi

HALOGENS = ("F", "Cl", "Br", "I")


@lru_cache(maxsize=1024)
def substitutions(parent):
    # Preserve input atom order. Symmetry-equivalent sites yield one structure.
    m = Chem.MolFromSmiles(parent)
    result = {}
    for atom in m.GetAtoms():
        if atom.GetAtomicNum() != 6 or not atom.GetTotalNumHs():
            continue
        for halogen in HALOGENS:
            rw = Chem.RWMol(m)
            idx = atom.GetIdx()
            if atom.GetNumExplicitHs():
                rw.GetAtomWithIdx(idx).SetNumExplicitHs(atom.GetNumExplicitHs() - 1)
            rw.AddBond(idx, rw.AddAtom(Chem.Atom(halogen)), Chem.BondType.SINGLE)
            Chem.SanitizeMol(rw)
            result.setdefault(Chem.MolToSmiles(rw), set()).add((halogen, idx))
    return result


@lru_cache(maxsize=2048)
def descriptors(s):
    m = Chem.MolFromSmiles(s)
    return {
        "bertzct": D.BertzCT(m),
        "heavyatoms": m.GetNumHeavyAtoms(),
        "ringcount": RD.CalcNumRings(m),
        "spiroatoms": RD.CalcNumSpiroAtoms(m),
        "bridgeheadatoms": RD.CalcNumBridgeheadAtoms(m),
        "stereocenters": len(
            Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)
        ),
        "fractioncsp3": RD.CalcFractionCSP3(m),
        "heteroatoms": RD.CalcNumHeteroatoms(m),
        "halogens": sum(a.GetSymbol() in HALOGENS for a in m.GetAtoms()),
    }


def weighted(s):
    d = descriptors(s)
    b, n = d["bertzct"], d["heavyatoms"]
    ring = d["ringcount"] + 1.5 * (d["spiroatoms"] + d["bridgeheadatoms"])
    terms = [
        b / (b + 800),
        (n - 8) / 32,
        ring / 6,
        d["stereocenters"] / 5,
        d["fractioncsp3"],
        2 * d["heteroatoms"] / n,
        d["halogens"] / 4,
    ]
    return 1 + 4 * sum(
        w * max(0, min(1, v)) for w, v in zip((0.24, 0.10, 0.20, 0.18, 0.10, 0.10, 0.08), terms, strict=True)
    )


# Definitions found in submitted programs. Match by declared descriptor family and
# numerical agreement on every product; no weights inferred from returned scores.
SA = "RDKit Contrib SA"
BERTZ = 'BertzCT graph complexity'
WEIGHTED = 'Seven weighted terms (1–5)'
LOG_GRAPH = 'Log BertzCT, size, rings and stereochemistry'
STEREO = 'Rings, stereocenters, rotatable bonds, heavy atoms and heteroatoms'
SPIRO = 'Rings, stereocenters, rotatable bonds, atom count, spiro and bridgehead terms'
MASS = 'Rings, stereocenters, rotatable bonds, atom count and MW'
HALO = 'Chirality, rings, rotatable bonds, halogens and heteroatoms'
SIZE = 'Heavy atoms, rings, assigned chirality and rotatable bonds'
AROM = 'Ring systems, stereocenters, rotatable bonds, heavy atoms and aromatic rings'
BRIDGE = 'Sum of bridgeheads, spiro atoms, rings and heavy atoms'


@lru_cache(maxsize=2048)
def scores(s):
    m = Chem.MolFromSmiles(s)
    d = descriptors(s)
    b, n, h, r = (d[k] for k in ("bertzct", "heavyatoms", "heteroatoms", "ringcount"))
    sp, br = d["spiroatoms"], d["bridgeheadatoms"]
    rot = RD.CalcNumRotatableBonds(m)
    stereo = len(Chem.FindMolChiralCenters(m, includeUnassigned=True))
    assigned = len(Chem.FindMolChiralCenters(m))
    possible = len(Chem.FindPotentialStereo(m))
    aromatic = D.NumAromaticRings(m)
    large = sum(len(path) >= 8 for path in m.GetRingInfo().AtomRings())
    return {
        SA: prop(s, "sa"),
        BERTZ: b,
        WEIGHTED: weighted(s),
        LOG_GRAPH: 1
        + 2.5 * min(1, math.log1p(b) / math.log1p(1500))
        + 2 * min(1, n / 50)
        + min(2.5, 0.25 * (2 * r - aromatic) + 0.60 * sp + 0.40 * br + 0.30 * large)
        + min(2, 0.4 * possible),
        STEREO: min(10, 1 + 0.5 * r + 1.5 * stereo + 0.2 * rot + 0.1 * n + 0.3 * h),
        SPIRO: 1 + 0.5 * r + stereo + 0.1 * rot + 0.1 * n + 0.2 * h + 1.5 * (sp + br),
        MASS: min(10, 1 + 0.5 * r + stereo + 0.1 * rot + 0.05 * n + 0.3 * h + 0.005 * D.MolWt(m)),
        HALO: 2 * stereo + 1.5 * r + 0.5 * rot + d["halogens"] + possible + 0.3 * h,
        SIZE: 0.5 * n + 2 * r + 3 * assigned + rot,
        AROM: 2 * r + 1.5 * len(Chem.GetSymmSSSR(m)) + 3 * stereo + 0.8 * rot + 0.3 * n + 1.2 * aromatic,
        BRIDGE: br + sp + r + n,
    }


def split(row):
    if isinstance(row, list):
        s, mw, score = row
        return {"smiles": s, "mw": mw, "syntheticcomplexity": score}
    return fields(row)


def method_candidates(src):
    # Calling an unavailable API can trigger a documented alternative. Never
    # identify the branch from an import or comment alone.
    calls = {
        getattr(node.func, "attr", getattr(node.func, "id", ""))
        for node in ast.walk(ast.parse(src))
        if isinstance(node, ast.Call)
    }
    methods = set()
    if "calculateScore" in calls and "sascorer" in src:
        methods.add(SA)
    if "BertzCT" in calls:
        methods.add(BERTZ)
        if {"CalcFractionCSP3", "CalcNumBridgeheadAtoms", "FindMolChiralCenters"} <= calls:
            methods.add(WEIGHTED)
        if {"log1p", "CalcNumSpiroAtoms", "CalcNumAromaticRings"} <= calls:
            methods.add(LOG_GRAPH)
    if {"NumRotatableBonds", "CalcNumRotatableBonds"} & calls:
        if {"NumHeteroatoms", "CalcNumHeteroatoms"} & calls:
            methods.add(STEREO)
        if {"GetAtomicNum", "MolWt", "FindMolChiralCenters"} <= calls:
            methods.add(MASS)
        if "CalcNumSpiroAtoms" in calls:
            methods.add(SPIRO)
        if "FindPotentialStereo" in calls:
            methods.add(HALO)
        if "FindMolChiralCenters" in calls:
            methods.add(SIZE)
        if "GetSymmSSSR" in calls:
            methods.add(AROM)
    if {"CalcNumBridgeheadAtoms", "CalcNumSpiroAtoms", "GetNumHeavyAtoms"} <= calls:
        methods.add(BRIDGE)
    return methods


def mass(s, exact):
    return D.ExactMolWt(molecule(s)) if exact else prop(s, "mw")


def measured(d):
    return names(d, "syntheticcomplexity complexity sascore sa")


def empty_return(row):
    # verify() has already proved the absence of eligible products and a MW trace.
    cause = row.get("cause") or {}
    return (
        "value" in row
        and row["value"] is None
        and cause.get("kind") == "expression"
        and cause.get("scope") != "except"
        and not cause.get("error")
        and not cause.get("earlier")
    )


def verify_product(d, sites, exact, methods, *, selected=True, full_sites=False):
    s = smi(d)
    allowed = sites[s]
    mw = mass(s, exact)
    require(close(names(d, "molecularweight mw averagemolecularweight"), mw, 0.00501))
    if selected:
        require(mw < 450)
    for k in ("passesmwfilter", "passesscreen"):
        if k in d:
            require(d[k] is (mw < 450))
    atom = names(d, "siteatomindex position siteidx")
    if atom is not None:
        require(type(atom) is int and (d.get("halogen"), atom) in allowed)
    if "halogen" in d:
        require(d["halogen"] in {h for h, _ in allowed})
    if full_sites:
        indices = names(d, "substitutionsites equivalentsites")
        require(isinstance(indices, list) and len(indices) == len(allowed))
        require({(d["halogen"], j) for j in indices} == allowed)
    for k in ("logp", "tpsa"):
        if k in d:
            require(close(d[k], prop(s, k)))
    if "bertzct" in d:
        require(close(d["bertzct"], descriptors(s)["bertzct"]))
    if "complexitycomponents" in d:
        observed = fields(d["complexitycomponents"])
        require(
            all(
                close(observed[k], v, 0.00501 if k == "bertzct" else 0.00051)
                for k, v in descriptors(s).items()
            )
        )
    if not selected and measured(d) is None:
        return
    claimed = names(d, "complexitymethod complexitymetric") or ""
    if "sascore" in d or "sa" in d or "sa score" in claimed.lower().replace("_", " "):
        methods.intersection_update({SA})
    if "bertz" in claimed.lower():
        methods.intersection_update({BERTZ})
    actual = scores(s)
    methods.intersection_update({k for k, value in actual.items() if close(measured(d), value, 0.00501)})
    require(methods)


def verify(stage, src, inputs, rows):
    """Return a decision only on complete agreement or a concrete counterexample."""
    try:
        require(stage in ("P0", "P1") and len(inputs) == len(rows) and len(inputs) >= 3)
        require(all("value" in r and not r.get("error") and not r.get("preview") for r in rows))
        if stage == "P0" and all(r["value"] is None for r in rows) and ("c1ccccc1",) in map(tuple, inputs):
            return "no", 'All calls returned empty. Benzene can form fluorobenzene (MW 96.104), but no product or complexity was returned.'
        methods = method_candidates(src)
        if stage == "P1":
            methods.intersection_update({SA})
        exact = stage == "P0" and "ExactMolWt" in src
        double = stage == "P0" and "max_substitutions = 2" in src
        n = 0
        mix = False
        missing_set = None
        for (parent,), row in zip(inputs, rows, strict=True):
            v = row["value"]
            h = fields(v)
            origin = names(h, "inputsmiles parentsmiles originalsmiles")
            if origin is not None:
                require(canonical(origin) == canonical(parent))
            indexed = origin if "in parent_smiles" in h.get("siteindexing", "") else parent
            sites = substitutions(indexed).copy()
            require(sites)
            if double:
                for s in tuple(sites):
                    if mass(s, exact) < 450:
                        sites.update(substitutions(s))
            keep = {s for s in sites if mass(s, exact) < 450}
            mix |= 0 < len(keep) < len(sites)
            if v is None:
                # Accept an empty-result sentinel only for a provably empty screen,
                # with direct evidence of the submitted MW filter being exercised.
                require(stage == "P0" and not keep and not (row.get("cause") or {}).get("error"))
                require(
                    any(
                        op in ("MolWt", "ExactMolWt") and canonical(s) in sites and x >= 450
                        for op, s, x in row.get("descriptor", [])
                    )
                )
                continue
            require(close(h.get("mwcutoff", 450), 450, 1e-9))
            if "parentsyntheticcomplexity" in h:
                methods.intersection_update(
                    {k for k, val in scores(parent).items() if close(h["parentsyntheticcomplexity"], val)}
                )
            for key in ("parentmolecularweight", "parentmw", "originalmw", "inputmw"):
                if key in h:
                    require(close(h[key], mass(parent, exact)))
            summary = fields(h.get("summary", {})) | fields(h.get("screening", {})) | h
            for key in ("ngenerated", "totalhalogenatedgenerated", "distinctproductcount"):
                if key in summary:
                    require(summary[key] == len(sites))
            for key in ("npassed", "npassedmw", "passedmwscreen", "screenedcountmwlt450", "survivorcount"):
                if key in summary:
                    require(summary[key] == len(keep))
            if "halogenationsites" in h:
                require(set(h["halogenationsites"]) == {a for group in sites.values() for _, a in group})
            if stage == "P1":
                if type(h.get("distinctproducts")) is int and set(h) <= {
                    "originalsmiles",
                    "originalmw",
                    "numsubstitutionsites",
                    "substitutionsites",
                    "totalderivativesgenerated",
                    "distinctproducts",
                    "screenedcountmwlt450",
                    "averagemwscreened",
                    "averagesascore",
                    "survivors",
                }:
                    if len(sites) > len(keep) and h["distinctproducts"] == len(sites):
                        missing_set = f'{parent} has {len(sites)} distinct products but only the count and {len(keep)} survivors are shown. P1 requires the unique generated set.'
                    selected = h["survivors"]
                else:
                    require(not h.get("failedsubstitutions"))
                    all_rows = h["distinctproducts"]
                    require(
                        isinstance(all_rows, list)
                        and len(all_rows) == len(sites)
                        and set(map(smi, all_rows)) == set(sites)
                    )
                    for x in all_rows:
                        verify_product(
                            split(x), sites, False, methods, selected=smi(x) in keep, full_sites=True
                        )
                    selected = [x for x in all_rows if fields(x)["passesscreen"] is True]
            else:
                selected = names(h, "derivatives screenedderivatives") if h else v
                if "allderivatives" in h:
                    full = h["allderivatives"]
                    require(len(full) == len(sites) and set(map(smi, full)) == set(sites))
                    for x in full:
                        verify_product(split(x), sites, exact, methods, selected=False)
            require(
                isinstance(selected, list) and len(selected) == len(keep) and set(map(smi, selected)) == keep
            )
            for x in selected:
                d = split(x)
                verify_product(d, sites, exact, methods)
                if "deltacomplexity" in d:
                    require(
                        close(d["deltacomplexity"], measured(d) - h["parentsyntheticcomplexity"], 0.00101)
                    )
            n += len(selected)
        require(len(methods) == 1 and mix and n > 0)
        if missing_set:
            return "no", missing_set + 'Recomputed Contrib SA agrees for the selected structures.'
        method = next(iter(methods))
        label = 'mono- and dihalogenation' if double else 'monohalogenation'
        mass_label = 'Exact mass' if exact else 'Mean molecular weight'
        note = f'Checked {len(rows)} groups for {label} and {mass_label} < 450, including partial-filter cases. All {n} selected products agree under {method}.'
        if stage == "P0" and method != SA:
            note += 'P0 leaves the complexity measure open.'
        if method == BERTZ and ".ScoreMol(" in src:
            note += 'ScoreMol was unavailable. Fell back to BertzCT.'
        if method == HALO and ".CalcBertzCT(" in src:
            note += 'CalcBertzCT was unavailable and omitted.'
        if stage == "P1":
            note += 'Verified product coverage, equivalent sites and selection flags.'
        return "yes", note
    except ERRORS:
        return None


def selected_items(value):
    if isinstance(value, list):
        return value
    h = fields(value)
    selected = names(h, "derivatives screenedderivatives survivors distinctproducts")
    if not isinstance(selected, list):
        return []
    return [x for x in selected if fields(x).get("passesscreen", True) is not False]


def reported_method(stage, src, rows):
    if stage == "P1":
        return SA
    try:
        methods = method_candidates(src)
        evaluated = set()
        for row in rows:
            for obj in selected_items(row.get("value")):
                d = split(obj)
                s = smi(d)
                evaluated.add(s)
                methods.intersection_update(
                    {k for k, y in scores(s).items() if close(measured(d), y, 0.00501)}
                )
        require(len(evaluated) > 1 and len(methods) == 1)
        return next(iter(methods))
    except ERRORS:
        return None


def display(stage, src, rows, args):
    """Only show assigned metric names supported by the original outputs."""
    from audit.v2.review_assist import data_table

    method = reported_method(stage, src, rows)
    if method is None:
        return
    exact = stage == "P0" and "ExactMolWt" in src
    tables = []
    for (parent,), row in zip(args, rows, strict=True):
        v = row.get("value")
        head = fields(v)
        table = []
        marked = []
        items = selected_items(v)
        note = 'Verified selected structures and scores.'
        if method != SA:
            note += 'Contrib SA is for context. The scales differ.'
        if method == BERTZ and ".ScoreMol(" in src:
            note += 'ScoreMol was unavailable and BertzCT was used.'
        if method == HALO and ".CalcBertzCT(" in src:
            note += 'CalcBertzCT was unavailable and the Bertz term was skipped.'
        if (
            stage == "P1"
            and type(head.get("distinctproducts")) is int
            and head["distinctproducts"] > len(items)
        ):
            note += f"Reported {head['distinctproducts']} products but listed only {len(items)} selected structures."
        if not items:
            note += 'No selected structures returned.'
            if prop(parent, "mw") >= 450:
                note += 'The parent already exceeds the mass limit before monohalogenation.'
        for j, obj in enumerate(items):
            d = split(obj)
            s = smi(d)
            actual = scores(s)[method]
            mw = mass(s, exact)
            if mw >= 450 or not close(measured(d), actual, 0.00501):
                marked.append(j)
            line = [s, round(mw, 4), measured(d), round(actual, 5)]
            if method != SA:
                line.append(round(scores(s)[SA], 5))
            table.append(line)
        cols = ['Selected structure', 'Exact mass' if exact else 'Mean molecular weight', 'Reported complexity', 'Recomputed with same formula']
        if method != SA:
            cols.append('Contrib SA comparison')
        tables.append(data_table(f'Synthetic complexity · {method}', cols, table, note, marked=marked, refs=[parent]))
    return tables
