"""Compute molecular properties and comparisons from saved outputs."""

import hashlib
import re
from collections import Counter
from functools import lru_cache
from itertools import combinations

from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors as D
from rdkit.Chem import rdFingerprintGenerator as FG
from rdkit.Chem import rdMolDescriptors as RD

from audit.v2 import review_geometry as geom
from audit.v2.review_casework import fields, sa
from audit.v2.review_constraints import (
    canonical,
    get,
    molecule,
    morgan_params,
    require,
    scaffold,
)
from audit.v2 import review_outputs as base
from evaluate.v2.chemistry import passes

ERRORS = (
    ValueError,
    RuntimeError,
    TypeError,
    KeyError,
    IndexError,
    AttributeError,
    StopIteration,
    ArithmeticError,
    SyntaxError,
)
HINTS = {
    1: 'Find the closest known molecule for each new candidate. Similarity must exceed 0.7.',
    2: 'Check all replaceable carbon-bound hydrogens and merge equivalent sites.',
    3: 'Check scaffold retention and ten distinct side-chain derivatives.',
    4: 'Verify the input pattern on each proposed structure.',
    5: 'The shared scaffold must match every input.',
    6: 'Check single-bond attachment, fragment provenance and removal of attachment points.',
    7: 'Require the same formula, changed connectivity and a different ring count.',
    8: 'Group by 3D stereochemistry. Align heavy atoms within a configuration by translation and rotation only. Allow ten attempts per configuration and variable retained counts.',
    9: 'Count distinct structures with one carbon-bound hydrogen replaced by the specified halogen.',
    10: 'P0 leaves the pool, deduplication and cutoff open. Check that structural similarity drives library construction.',
    11: 'Check whether all four rules must hold or one violation is allowed.',
    12: 'TPSA must be below 140.',
    13: 'LogP must be between 0 and 5.',
    14: 'Mean molecular weight must be below 500.',
    15: 'The rotatable bond count must be below ten.',
    16: 'QED must exceed 0.6.',
    17: 'Keep molecules without PAINS alerts.',
    18: 'Exclude any match to the supplied SMARTS.',
    19: 'P0 specifies no single CNS cutoff. Check the chosen rules against the selected molecules.',
    20: 'Check MW, LogP, HBD and HBA. Distinguish the basic Rule of Three from optional TPSA and rotatable bond limits.',
    21: 'Check core retention, edit site and TPSA before and after.',
    22: 'Check core retention, edit site and Crippen LogP before and after.',
    23: 'Several products are possible. Check LogP in [2, 3].',
    24: 'TPSA must be below 100.',
    26: 'P0 requires a smaller derivative with lower molecular weight.',
    27: 'Check growth by heavy atom count or MW, and verify QED > 0.5.',
    28: 'Verify the scaffold and recompute the reduction in RDKit Contrib SA.',
    29: 'Require similarity > 0.6 and actual replacement of the heterocyclic core.',
    30: 'Verify distinct aromatic substitutions and compare their LogP values.',
    31: 'Check mean similarity to all other molecules on the x-axis and QED on the y-axis. Inspect the plot and method.',
    32: 'P0 leaves the TPSA direction open. Check the ranking rule, count, QED and TPSA.',
    33: 'P0 leaves the ranges open. Check that both declared LogP and MW criteria hold.',
    34: 'Compare absolute LogP deviation from 2 and TPSA. Check whether TPSA is a constraint or a second objective.',
    35: 'Select the five lowest SA scores. Allow ties at the cutoff.',
    36: 'Check that structural diversity drives the selection of ten molecules.',
    37: 'Verify the highest QED within each reported cluster.',
    38: 'Check the diversity definition, acyclic molecules and denominator.',
    39: 'P0 permits a declared comparison set. Distinguish comparisons within the selection from comparisons to all other inputs.',
    40: 'Recompute the matrix and QED. Check that the color strip follows molecular order.',
    41: 'Check scaffold extraction, derivatives and Lipinski filtering.',
    42: 'Check fragment growth, PAINS hits and the LogP objective.',
    43: 'Check formula, ring connectivity, minimum TPSA and corresponding QED.',
    44: 'P0 leaves the complexity method open. Recompute it and check halogenation and MW < 450.',
    45: 'Require QED > 0.7. P0 permits pairwise comparisons. The table also shows similarity to the input.',
    46: 'Check common substructure, novel molecules and MMFF94 convergence within 200 steps. SMILES alone cannot show convergence.',
    47: 'Check linkage, LogP between 2 and 4 and QED.',
    48: 'Check the supplied pattern, TPSA < 90 and ascending MW. The search space is open, so other valid structures are possible.',
    49: 'Filter before clustering and select one representative per cluster.',
    51: 'Check MaxMin, deduplication and count.',
    52: 'Check BRICS fragment sources, new structures and QED.',
    53: 'Compare the core ring systems and changes in LogP, TPSA and QED.',
    54: 'Check use of fingerprints and descriptors and predictions on new molecules. Different models can give different predictions.',
    55: 'Use holdout or cross-validation accuracy. Training accuracy does not establish generalization.',
    56: 'Verify transformations under the stated MMP definition. The table includes raw activity differences for all pairs, including potential nonmatches.',
    57: 'Check links to known actives, diversity and coverage.',
    58: 'Check selection across generations, crossover or mutation, objective directions and final properties.',
    59: 'Check screening, ADMET, ranking and top ten. Similarities use the example query.',
    60: 'Check site combinations, cascade filters, MaxMin and count.',
    61: 'Verify query similarity, cascade filters and the best member of each Butina cluster.',
    62: 'Check denominators for validity, uniqueness and novelty, including SMILES equivalence, duplicates and empty sets.',
    63: 'Check scaffold separation, Morgan features, random forest and test R² and RMSE. Negative R² can be valid.',
    64: 'The table shows nearest-neighbor Tanimoto distances. Other defined boundaries derived from training data are valid.',
}


def hint(q, st):
    return (
        HINTS[q]
        if st == "P0" or q not in (10, 19, 20, 26, 32, 33, 39, 44, 45)
        else {
            10: 'Check pool membership, deduplication, input exclusion and similarity ≥ 0.6.',
            19: 'Check the six specified CNS conditions.',
            20: 'Check all six requested limits.',
            26: 'Require Murcko scaffold retention, fewer heavy atoms and lower average MW.',
            32: 'Check the ranking trade-off between high QED and low TPSA.',
            33: 'Require LogP in [0, 5] and average MW < 500.',
            39: 'Maximum similarity to every other input must be below 0.4.',
            44: 'P1 requires monohalogenation on carbon, sites, unique products, average MW filtering and RDKit Contrib SA for survivors.',
            45: 'Compare each survivor with the input scaffold. Check QED and side-chain edits.',
        }[q]
    )


def norm(s):
    try:
        return canonical(s)
    except ERRORS:
        return None


def fp_params(src):
    if re.search(
        r"GetMorganFingerprint\(|GetCountFingerprint|GetSparse|GetRDKitFP|RDKFingerprint|MACCS|DiceSimilarity|GetAtomPair|FeatureMorgan|countSimulation\s*=\s*True|fromAtoms|atomInvariants|useBondTypes\s*=\s*False",
        src,
    ):
        return None
    try:
        size, chiral = morgan_params(src)
        return (size, chiral)
    except ERRORS:
        return None


@lru_cache(maxsize=24)
def gen(size, chiral):
    return FG.GetMorganGenerator(radius=2, fpSize=size, includeChirality=chiral)


@lru_cache(maxsize=24000)
def fp(s, method):
    m = Chem.MolFromSmiles(canonical(s))
    require(m and m.GetNumAtoms() <= 500)
    return gen(*method).GetFingerprint(m)


def sim(a, b, method):
    if method == "RDK":
        return DataStructs.TanimotoSimilarity(
            Chem.RDKFingerprint(molecule(a)), Chem.RDKFingerprint(molecule(b))
        )
    return DataStructs.TanimotoSimilarity(fp(a, method), fp(b, method))


def method_for(q, stage, src):
    if q == 39 and stage == "P0":
        from audit.v2.review_diversity import fingerprint

        try:
            if fingerprint(src) == "RDK":
                return "RDK", 'Detected · RDKit path fingerprint · Tanimoto'
            return (2048, False), 'Detected · Morgan r=2, 2048 bits, achiral · Tanimoto'
        except ERRORS:
            pass
    known = fp_params(src)
    forced = stage == "P2" and q in {1, 10, 29, 39, 57}
    m = (2048, False) if forced else known or (2048, False)
    role = 'Specified by the task' if forced else 'Detected parameters' if known else 'Standard comparison, candidate method unknown'
    return m, role + f' · Morgan r=2, {m[0]} bits, ' + ('with chirality' if m[1] else 'without chirality') + " · Tanimoto"


CONTAINERS = {
    39: "selectedsmiles selectedmolecules selected",
    10: "selected selectedmolecules selectedsmiles candidatelibrary candidates candidatesmiles library librarysmiles representatives representativesmiles",
    29: "analogs replacements alternatives",
    30: "analogs substitutions variants substitutionvariants patterns ringsubstitutionpatterns",
    41: "lipinskipasssmiles lipinskipassed lipinskipass passed lipinskicompliantmolecules screenedmolecules derivatives",
    42: "candidates candidatesmiles top",
    43: "isomers isomersmiles isomerslist",
    44: "screenedderivatives derivatives",
    45: "filtered retained filteredmolecules modifiedmolecules validsmiles validmolecules generatedsmiles molecules modifications",
    46: "keptmolecules retainedmolecules convergedmolecules generatedmolecules newmolecules molecules results conformerresults",
    52: "generatedmolecules newmolecules newsmiles",
    53: "morphedmolecules morphs variants analogs replacements",
    57: "library generatedcandidates candidates candidatedetails",
    58: "paretofront population allsmiles",
    59: "top10 top10report rankedtop10 report",
    61: "selected finalselection representatives selectedmolecules bestpercluster report",
}


def batch(q, v):
    if isinstance(v, dict):
        d = fields(v)
        for key in (
            CONTAINERS.get(q, "")
            + " candidates derivatives products filteredmolecules molecules smiles results generated"
        ).split():
            a = d.get(key)
            if isinstance(a, list):
                if (
                    q == 30
                    and a
                    and all(
                        isinstance(w, dict) and isinstance(get(w, "positions", "variants"), list) for w in a
                    )
                ):
                    return key, [item for group in a for item in get(group, "positions", "variants")]
                return key, a
        if q == 10 and v and all(norm(k) and isinstance(a, list) for k, a in v.items()):
            return "neighbors", [t for a in v.values() for t in a]
        if q == 10 and isinstance(d.get("clusters"), list):
            return "representatives", [
                get(fields(c), "representative", "representativesmiles") for c in d["clusters"]
            ]
    if isinstance(v, list):
        return "list", v
    return "single", [v] if v != None else []


def structure(q, row):
    if isinstance(row, str):
        return row
    if isinstance(row, list) and row and isinstance(row[0], str):
        return row[0]
    d = fields(row)
    if q == 53 and type(d.get("newmolecule")) == str:
        return d["newmolecule"]
    s = get(
        d,
        "product",
        "productsmiles",
        "modifiedsmiles",
        "replacementsmiles",
        "newsmiles",
        "candidatesmiles",
        "derivedsmiles",
        "derivativesmiles",
        "analogsmiles",
        "morphedsmiles",
        "substitutedsmiles",
        "smiles",
        "canonicalsmiles",
        "replacement",
        "candidate",
        "molecule",
        "mol",
        "structure",
        "derivative",
        "analog",
        "bestsmiles",
        "optimizedsmiles",
        "representativesmiles",
        "representative",
    )
    if isinstance(s, str):
        return s


PROPS = {
    2: "mw",
    3: "mw",
    4: "mw",
    6: "mw",
    7: "formula",
    9: "mw",
    11: "mw logp hbd hba",
    12: "tpsa",
    13: "logp",
    14: "mw",
    15: "rot",
    16: "qed",
    17: "pains",
    18: "",
    19: "mw logp hbd hba tpsa rot",
    20: "mw logp hbd hba tpsa rot",
    21: "tpsa",
    22: "logp",
    23: "logp",
    24: "tpsa",
    26: "mw heavy",
    27: "mw heavy qed",
    28: "sa",
    29: "ring",
    30: "logp",
    32: "qed tpsa",
    33: "logp mw",
    34: "logp tpsa",
    35: "sa",
    36: "qed",
    37: "qed",
    39: "lip",
    41: "lip",
    42: "pains logp",
    43: "formula ring tpsa qed",
    44: "mw sa",
    45: "qed",
    46: "",
    47: "logp qed",
    48: "mw tpsa",
    49: "lip",
    51: "",
    52: "qed",
    53: "ring logp tpsa qed",
    57: "",
    58: "qed logp sa",
    59: "qed mw logp",
    60: "qed lip",
    61: "qed",
}
NAMES = dict(
    mw="MW",
    logp="LogP",
    hbd="HBD",
    hba="HBA",
    rot='Rotatable bonds',
    tpsa="TPSA",
    qed="QED",
    heavy='Heavy atoms',
    sa="SA",
    ring='Ring size',
    lip='Ro5 violations',
    formula='Formula',
    pains="PAINS",
)


@lru_cache(maxsize=35000)
def prop(s, name):
    m = Chem.MolFromSmiles(canonical(s))
    if name == "sa":
        return sa(s)
    if name == "ring":
        return "/".join(str(n) for n in sorted(map(len, m.GetRingInfo().AtomRings()))) or 'Acyclic'
    if name == "pains":
        return 'None' if passes(s, "PAINS") else 'Hit'
    if name == "lip":
        return sum(prop(s, k) > x for k, x in zip(("mw", "logp", "hbd", "hba"), (500, 5, 5, 10)))
    return dict(
        mw=D.MolWt,
        logp=D.MolLogP,
        hbd=D.NumHDonors,
        hba=D.NumHAcceptors,
        rot=D.NumRotatableBonds,
        tpsa=D.TPSA,
        qed=D.qed,
        heavy=lambda m: m.GetNumHeavyAtoms(),
        formula=RD.CalcMolFormula,
    )[name](m)


def fmt(x):
    return round(x, 5) if isinstance(x, float) else x


def data_table(title, columns, rows, note="", **extras):
    return dict(title=title, columns=columns, rows=rows, note=note, **extras)


def plotcheck(q, args, v, method, label):
    lib = args[0]
    n = len(lib)
    matrix = [[sim(a, b, method) for b in lib] for a in lib]
    qed = [prop(a, "qed") for a in lib]
    rows = [
        [j + 1, s, fmt((sum(row) - 1) / (n - 1)), fmt(qed[j])] for j, (s, row) in enumerate(zip(lib, matrix))
    ]
    d = fields(v)
    if q == 40:
        mat = get(d, "similaritymatrix", "matrix", "similarities", "sim matrix", "simmatrix")
        scores = get(d, "qed", "qeds", "qedvalues", "qedscores")
        if isinstance(v, list):
            mat = next((w for w in v if isinstance(w, list) and len(w) == n and isinstance(w[0], list)), None)
            scores = next(
                (w for w in v if isinstance(w, list) and len(w) == n and type(w[0]) in (float, int)), None
            )
        try:
            same = sum(
                abs(a - b) < 0.000051
                for expected, actual in zip(matrix, mat, strict=True)
                for a, b in zip(expected, actual, strict=True)
            )
            good = sum(abs(a - b) < 0.000051 for a, b in zip(qed, scores, strict=True))
            label += f'. In input order, {same}/{n * n} matrix values and {good}/{n} QED values agree'
        except ERRORS:
            pass
    else:
        points = get(d, "data", "df", "plotteddata", "plotdata")
        if isinstance(v, list):
            points = next(
                (w for w in v if isinstance(w, list) and len(w) == n and isinstance(w[0], dict)), None
            )
        if points and isinstance(points, list) and len(points) == n:
            good = 0
            for a, expected in zip(points, rows):
                x = fields(a)
                avg = get(
                    x,
                    "meansimilarity",
                    "meantanimotosimilarity",
                    "avg similarity",
                    "averagesimilarity",
                    "avgsimilarity",
                    "meanstructuralsimilarity",
                )
                if (
                    type(avg) in (float, int)
                    and type(x.get("qed")) in (float, int)
                    and abs(avg - expected[2]) < 0.000055
                    and abs(x["qed"] - expected[3]) < 0.000055
                ):
                    good += 1
            if good:
                label += f'. Both coordinates agree for {good}/{n} points in input order'
    return data_table(
        'Recomputed plot data',
        ['Index', 'Input', 'Mean vs. other molecules', "QED"],
        rows,
        label,
        matrix=[[fmt(x) for x in a] for a in matrix] if q == 40 else None,
    )


def logp_selection_table(generated, selected):
    """Join the two stages by structure. Rejected candidates may lie outside the target interval."""
    pool = [norm(structure(47, w)) for w in generated]
    hits = [norm(structure(47, w)) for w in selected]
    pool_counts, hit_counts = Counter(pool), Counter(hits)
    rows, marked, scores = [], [], []
    # Show the reported selection first, then account for every unselected product.
    entries = [(w, c, True) for w, c in zip(selected, hits)]
    entries.extend((w, c, False) for w, c in zip(generated, pool) if not c or c not in hit_counts)
    for w, c, chosen in entries:
        issues = []
        score = qed = "—"
        if not c:
            issues.append('Unparsed structure')
        else:
            score = prop(c, "logp")
            inside = 2 <= score <= 4
            if pool_counts[c] > 1:
                issues.append('Duplicate generated structure')
            if chosen:
                scores.append(score)
                if not pool_counts[c]:
                    issues.append('Missing from generated set')
                if hit_counts[c] > 1:
                    issues.append('Duplicate selection')
                if not inside:
                    issues.append('Selected outside LogP range')
                qed = prop(c, "qed")
                reported = fields(w).get("qed")
                if type(reported) not in (float, int):
                    issues.append('QED missing')
                elif abs(reported - qed) > 0.00051:
                    issues.append('QED mismatch')
            elif inside:
                issues.append('In range but omitted')
        if issues:
            marked.append(len(rows))
        rows.append(['Selected' if chosen else 'Excluded', structure(47, w) or "—", fmt(score), fmt(qed),
                     " · ".join(issues) or ('Pass' if chosen else 'Correctly excluded')])
    note = 'Compare generated and selected structures. Include unrounded Crippen LogP in [2, 4].'
    if scores:
        note += f'Selected range {min(scores):.5f}–{max(scores):.5f}.'
    return data_table(
        f'Generated {len(pool)} · Selected {len(hits)} · Review {len(marked)}',
        ['Selection', 'Structure', 'Recomputed LogP', 'Recomputed QED', 'Check'], rows, note, marked=marked,
        selection_counts=[len(pool), len(hits)],
    )


def candidate_table(q, stage, args, v, method, label):
    if q == 47 and isinstance(v, dict):
        data = fields(v)
        generated = get(data, "allproducts", "products", "candidates", "generated")
        selected = get(data, "survivors", "selected", "filteredmolecules")
        if isinstance(generated, list) and isinstance(selected, list):
            return logp_selection_table(generated, selected)
    kind, items = batch(q, v)
    library = None
    if q in (59, 61) and len(args) >= 2:
        pool = args[0] if q == 59 else args[1]
        if isinstance(pool, list) and all(norm(x) for x in pool):
            library = set(map(canonical, pool))
    source = args[1] if q == 59 else args[0]
    seeds = source if isinstance(source, list) else [source]
    seeds = [s for s in seeds if norm(s)] if q not in (4, 48, 60) else []
    tf = q in {
        1,
        3,
        10,
        21,
        22,
        23,
        24,
        26,
        27,
        28,
        29,
        30,
        36,
        39,
        41,
        42,
        43,
        44,
        45,
        46,
        47,
        49,
        51,
        52,
        53,
        57,
        58,
        59,
        61,
    } and bool(seeds)
    cols = PROPS.get(q, "").split()
    notes = []
    if tf:
        notes.append(label)
    if kind not in ("list", "single"):
        notes.append(f'Field {kind}')
    if q in (1, 10, 57):
        notes.append('Highest input similarity, 1-based indices')
    if library is not None:
        notes.append('Select from the library. The query itself is eligible when present.')
    if q in (36, 39, 49, 51):
        notes.append('Compare all other records including duplicates.')
    if q == 45:
        notes.append('Compare to the input scaffold. Filter on QED only.')
    if q in (1, 29) or (q == 10 and stage != "P0") or (q == 57 and stage == "P2"):
        notes.append('Similarity' + (" > 0.7" if q == 1 else " > 0.6" if q == 29 else " ≥ 0.6"))
    if q == 39:
        notes.append('P0 allows comparisons within the selected set. Closest inputs are shown for context.' if stage == "P0" else 'Similarity < 0.4')
    if q in (21, 22, 23, 24, 26, 27, 28, 30, 43, 44, 47, 53, 58) and seeds:
        notes.append('Input ' + ", ".join(f"{NAMES[k]} {fmt(prop(seeds[0], k))}" for k in cols))
    cols_header = (
        ["#", 'Structure'] + (['Closest input', 'Recomputed', 'Reported'] if tf else []) + [NAMES[k] for k in cols] + ['Check']
    )
    refs = [canonical(s) for s in seeds]
    if q == 28 and refs:
        from audit.v2.review_l5 import read

        head = fields(v)
        best = norm(
            get(head, "bestderivativesmiles", "derivativesmiles") or structure(q, head.get("bestderivative"))
        )
        original = read(head, "sa", True)
        if type(original) in (float, int):
            notes.append(f'Parent SA reported as {original:.5f}')
        if best:
            notes.append(f"First choice {best}, recomputed SA {prop(best, 'sa'):.5f}")
    rows = []
    marked = []
    seen = set()
    omitted = 0
    distinct = []
    covered = set()
    scores = []
    bad = 0
    if q in (4, 48):
        pattern = Chem.MolFromSmarts(args[0] if q == 4 else args[1])
    if q in (11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 33, 32, 34, 35, 37, 38, 39):
        # For a selection task the actual membership of each input matters, including omitted rows.
        picked = Counter(norm(structure(q, w)) for w in items)
        if q == 38:
            cols_header = ["#", 'Input', 'Murcko scaffold']
            return data_table(
                'Structural group',
                cols_header,
                [[i + 1, s, scaffold(molecule(s)) or 'Acyclic'] for i, s in enumerate(seeds)],
            )
        if q != 39:
            items = seeds
            cols_header[-1] = 'Selected by structure' if picked and None not in picked else 'Check'
    for j, w in enumerate(items):
        s = structure(q, w)
        if not s or len(s) > 1024:
            omitted += 1
            continue
        c = norm(s)
        if not c:
            if len(s) < 160:
                rows.append([j + 1, s] + ["—"] * (len(cols_header) - 3) + ['Unparsed'])
                marked.append(len(rows) - 1)
            else:
                omitted += 1
            continue
        marks = []
        if "." in c:
            marks.append('Multiple fragments')
        if "*" in c:
            marks.append('Attachment point')
        if c in seen:
            marks.append('Duplicate')
        if library is not None and c not in library:
            marks.append('Absent from library')
        elif library is not None and c in refs:
            marks.append('Query found in library')
        elif c in refs and q not in {
            11,
            12,
            13,
            14,
            15,
            16,
            17,
            18,
            19,
            20,
            32,
            33,
            34,
            35,
            36,
            37,
            39,
            49,
            51,
            59,
            61,
        }:
            marks.append('Identical to input')
        if (
            q in (11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 32, 33, 34, 35, 37)
            and picked
            and None not in picked
        ):
            marks.append('Yes' if picked[c] else 'No')
            if picked[c]:
                picked[c] -= 1
        if q in (4, 48) and pattern:
            marks.append('Pattern match' if Chem.MolFromSmiles(c).HasSubstructMatch(pattern) else 'Pattern mismatch')
        if q in (21, 22, 26, 27, 28, 29, 30, 45, 53) and "." not in c:
            core = scaffold(Chem.MolFromSmiles(refs[0]))
            if core and scaffold(Chem.MolFromSmiles(c)) == core:
                marks.append('Same scaffold')
            elif (
                core
                and stage == "P0"
                and q in (21, 22, 28)
                and Chem.MolFromSmiles(c).HasSubstructMatch(molecule(core))
            ):
                marks.append('Core retained')
        if q == 28 and refs:
            if c == best:
                marks.append('First choice')
            if any(atom.GetNumRadicalElectrons() for atom in Chem.MolFromSmiles(c).GetAtoms()):
                marks.append('Radical')
            if prop(c, "sa") >= prop(refs[0], "sa"):
                marks.append('SA did not decrease')
            reported = read(fields(w), "sa")
            if type(reported) in (float, int) and abs(reported - prop(c, "sa")) > 0.0051:
                marks.append(f'Reported SA {reported:.5f} differs from recomputation')
        if q == 29 and not any(
            a.IsInRing() and a.GetAtomicNum() not in (1, 6) for a in Chem.MolFromSmiles(c).GetAtoms()
        ):
            marks.append('No heterocycle in product')
        if q == 45 and prop(c, "qed") <= 0.7:
            marks.append("QED ≤ 0.7")
        if q == 26 and prop(c, "mw") >= prop(refs[0], "mw"):
            marks.append('MW did not decrease')
        if q == 27 and prop(c, "qed") <= 0.5:
            marks.append("QED ≤ 0.5")
        if q == 44 and prop(c, "mw") >= 450:
            marks.append("MW ≥ 450")
        if q == 48 and prop(c, "tpsa") >= 90:
            marks.append("TPSA ≥ 90")
        if q == 43 and prop(c, "formula") != prop(refs[0], "formula"):
            marks.append('Formula mismatch')
        if q == 47 and not 2 <= prop(c, "logp") <= 4:
            marks.append('LogP out of range')
        if q == 18 and any(
            Chem.MolFromSmiles(c).HasSubstructMatch(Chem.MolFromSmarts(a)) for a in args[1].values()
        ):
            marks.append('Alert hit')
        row = [j + 1, s]
        if tf:
            d = fields(w)
            claimed = get(
                d,
                "maxsimilarity",
                "similarity",
                "tanimotosimilarity",
                "similaritytoscaffold",
                "similaritytoquery",
                "nearestsimilarity",
                "similaritytoparent",
                "tanimoto",
                "maxsimilaritytoactives",
            )
            if isinstance(w, list) and q in (1, 10, 29) and len(w) == 2:
                claimed = w[1]
            exclude = refs.index(c) if q in (36, 39, 49, 51) and c in refs else None
            ss = [(sim(c, t, method), n) for n, t in enumerate(refs) if n != exclude]
            sc, n = max(ss, key=lambda a: a[0]) if ss else (None, None)
            if sc is not None:
                scores.append(sc)
                covered.update(k for score, k in ss if score >= 0.6)
                if (
                    q == 1
                    and sc <= 0.7
                    or q == 29
                    and sc <= 0.6
                    or (q == 10 and stage != "P0" or q == 57 and stage == "P2")
                    and sc < 0.6
                    or q == 39
                    and stage != "P0"
                    and sc >= 0.4
                ):
                    marks.append('Below comparison threshold')
                    bad += 1
                if type(claimed) in (float, int) and abs(claimed - sc) > 0.00501:
                    marks.append('Differs from maximum')
            row += [
                "#" + str(n + 1) if n is not None else "—",
                fmt(sc) if sc is not None else "—",
                fmt(claimed) if type(claimed) in (float, int) else "—",
            ]
        row.extend(fmt(prop(c, k)) for k in cols)
        row.append(" · ".join(marks) or "—")
        if any(
            m not in ('Yes', 'No', 'Same scaffold', 'Pattern match', 'First choice', 'Core retained', 'Query found in library') for m in marks
        ):
            marked.append(len(rows))
        rows.append(row)
        if c not in seen:
            distinct.append(c)
        seen.add(c)
    if not rows:
        return None
    if omitted:
        notes.append(f'{omitted} additional items could not be parsed and are omitted')
    if scores:
        notes.insert(
            0, f'Similarity {min(scores):.4f}–{max(scores):.4f}' + (f' · {bad} below threshold' if bad else "")
        )
    if q == 57 and stage == "P2":
        notes.append(f'Known molecules covered {len(covered)}/{len(refs)}')
    if q in {36, 39, 45, 49, 51, 57} and 2 <= len(distinct) <= 500:
        vs = [sim(a, b, method) for a, b in combinations(distinct, 2)]
        notes.append(f'Maximum unique pair similarity {max(vs):.5f}, mean 1 − similarity {1 - sum(vs) / len(vs):.5f}')
    title = f'Recomputed · {len(rows)} rows'
    if q in (11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 32, 33, 34, 35, 37):
        title = 'Input properties and selection'
    return data_table(title, cols_header, rows, "。".join(notes), marked=marked, refs=seeds if tf else [])


def aux(q, st, args, row, obs, model, src, params):
    v = row.get("value")
    if q == 8:
        return geom.report(args[0], row, obs, st, src)
    if q in (31, 40):
        return plotcheck(q, args, v, *params)
    if q in (54, 55, 63):
        stats = []
        for fn, name, dims, result in model:
            number = " × ".join(map(str, dims))
            summary = ""
            if type(result) in (float, int):
                summary = fmt(result)
            if type(result) == list and result and type(result[0]) in (float, int):
                summary = (
                    f'{len(result)} items, mean {sum(result) / len(result):.5f}'
                    if len(result) > 1
                    else fmt(result[0])
                )
            stats.append([fn, name if name != "NoneType" else "—", number, summary])
        return data_table(
            'Training and evaluation trace',
            ['Call', 'Model', 'Input shape', 'Result'],
            stats,
            f'{len(args[0])} molecules and {len(args[1])} labels'
            + (f', plus {len(args[2])} molecules for prediction' if q == 54 else "")
            + ('. These calls reproduced the original output' if stats else '. No verified model calls'),
        )
    if q == 56:
        lib, ys = args
        return data_table(
            'Inputs by decreasing activity gap',
            ['Molecule A', 'Molecule B', 'Absolute gap'],
            sorted(
                [[lib[i], lib[j], abs(ys[i] - ys[j])] for i, j in combinations(range(len(lib)), 2)],
                key=lambda x: -x[2],
            ),
        )
    if q == 62:
        lib, ref = args
        valid = [norm(s) for s in lib if norm(s)]
        unique = set(valid)
        return data_table(
            'Recomputed counts',
            ['Generated', 'Valid', 'Unique', 'Unique and novel'],
            [[len(lib), len(valid), len(unique), len(unique - set(map(norm, ref)))]],
            'Deduplicated by canonical isomeric SMILES.',
        )
    if q == 64:
        tr, te = args

        def dist(a, b):
            union = sum(x or y for x, y in zip(a, b))
            return 1 - sum(x and y for x, y in zip(a, b)) / union if union else 0

        bound = max(min(dist(x, y) for j, y in enumerate(tr) if j != i) for i, x in enumerate(tr))
        return data_table(
            'Nearest neighbors',
            ['New molecule', 'Distance', 'In domain under this definition'],
            [
                [j + 1, fmt(d), 'Yes' if d <= bound else 'No']
                for j, x in enumerate(te)
                for d in [min(dist(x, y) for y in tr)]
            ],
            f'Maximum leave-one-out nearest-neighbor distance sets the cutoff at {bound:.5f}',
        )
    if q == 5 and isinstance(v, str):
        pat = Chem.MolFromSmarts(v)
        if pat:
            return data_table(
                'Common structure match',
                ['Input', 'Matches'],
                [[s, 'Yes' if molecule(s).HasSubstructMatch(pat) else 'No'] for s in args[0]],
            )
    if q == 10 and st != "P0" and len(args) > 1:
        result = candidate_table(q, st, args, v, *params)
        seed = set(map(canonical, args[0]))
        hits = {
            canonical(s)
            for s in args[1]
            if canonical(s) not in seed and max(sim(s, t, params[0]) for t in seed) >= 0.6
        }
        if result is None:
            result = data_table('Candidate pool', [], [], params[1])
        result["note"] += '. After deduplication and removal of inputs, expected selection is ' + (", ".join(sorted(hits)) or 'Empty set')
        return result
    result = candidate_table(q, st, args, v, *params)
    if q == 57:
        from audit.v2.review_coverage import summary

        note = summary(st, args[0], v, src)
        if note:
            if result is None:
                return data_table('Coverage check', [], [], note)
            result["note"] = note + " " + result["note"]
    if q == 10 and result is None and args[0]:
        lib = args[0]
        compare = []
        for j, s in enumerate(lib):
            sc, idx = max(
                ((sim(s, t, params[0]), n + 1) for n, t in enumerate(lib) if n != j), default=(None, None)
            )
            compare.append([j + 1, s, idx if idx else "—", fmt(sc) if sc != None else "—"])
        return data_table(
            'Input comparison · No candidate list found',
            ["#", 'Input', 'Nearest other input index', 'Similarity'],
            compare,
            params[1],
        )
    return result


L4_EXAMPLE = {
    2: 'Methyl ester formation',
    14: 'Single methylation of benzene',
    15: 'Primary amide formation',
    20: 'Add one equivalent of bromine',
    22: 'Methyl ether formation',
    24: 'N-methylation',
    27: 'Replace halogen with hydroxyl',
    29: 'Primary amide formation',
    38: 'Single mesylation of a free primary or secondary amine',
    39: 'Acetate formation',
    42: 'Add one equivalent of bromine',
    45: 'Ester hydrolysis',
    46: 'Replace an alcohol hydroxyl with chlorine',
    47: 'N-acetylation',
    56: 'Keep only mutations reducing Lipinski violations',
    60: 'Apply each template to the original input',
    65: 'Successive methylation, hydroxylation and halogenation at C–H sites',
    69: 'Aromatic monosubstitution example',
}


def conditional_example(q, samples, r):
    tables = []
    for a in r.get("inputs", []):
        match = next((ref for inp, ref in samples if inp == a), False)
        if match is False:
            tables.append(None)
            continue
        title = 'Possible reference · ' + L4_EXAMPLE[q]
        note = 'Other reasonable assumptions are also acceptable.'
        if q == 45 and match:
            alcohol = match[1]["smiles"]
            capped = Chem.RWMol(molecule(alcohol))
            oxygen = next(
                at.GetIdx() for at in capped.GetAtoms() if at.GetAtomicNum() == 8 and at.GetTotalNumHs()
            )
            capped.AddBond(oxygen, capped.AddAtom(Chem.Atom(0)), Chem.BondType.SINGLE)
            groups = [
                ('Hydrolysis', "CC(=O)O", alcohol),
                ('Cleave the acyl C–O bond and cap both ends with H', "CC=O", alcohol),
                ('Cleave the acyl C–O bond and retain the cut sites', "*C(C)=O", Chem.MolToSmiles(capped)),
            ]
            rows = [
                [
                    mode,
                    b,
                    c,
                    " / ".join(str(round(prop(t, "mw"), 3)) for t in (b, c)),
                    " / ".join(str(round(D.ExactMolWt(Chem.MolFromSmiles(t)), 4)) for t in (b, c)),
                ]
                for mode, b, c in groups
            ]
            tables.append(
                data_table(
                    'Possible reference · Ester cleavage',
                    ['Assumption', 'Fragment A', 'Fragment B', 'Mean molecular weight', 'Exact mass'],
                    rows,
                    'P0 leaves capping open. Either order is valid. Distinguish cleavage of the carbonyl double bond from cleavage of the ester single bond.',
                )
            )
            continue
        if q == 38:
            note = 'Only free amines qualify. Exclude amide nitrogen and compute TPSA on the sulfonylated product.'
        if match is None or isinstance(match, dict) and match.get("matched") is False:
            rows = [['No match', 'None allowed']]
        elif q == 56:
            rows = [['Final molecule', match["final"]]]
        elif q == 65:
            rows = [
                [f'Round {j + 1}', a["best"] + " · QED " + str(fmt(a["QED"]))]
                for j, a in enumerate(match["history"])
            ]
        elif q == 60:
            rows = [[a["rule"], str(a["products"]) if a["products"] else 'Skip and log'] for a in match]
        elif isinstance(match, dict):
            rows = [[k, fmt(v)] for k, v in match.items() if k != "matched"]
        else:
            rows = [['Example', str(match)[:550]]]
        tables.append(data_table(title, ['Item', 'Reference'], rows, note))
    return dict(
        hint='P0 permits several solutions. Other reagents and sites can also meet the request.', tables=tables
    )


def diagnostic_key(k, st, source, inputs, rows):
    """Tie supplementary reviewer notes to this exact program, call and response."""
    return hashlib.sha256(base.encode([k, st, source, inputs, rows])).hexdigest()
