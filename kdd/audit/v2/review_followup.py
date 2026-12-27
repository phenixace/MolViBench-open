"""Review a text follow-up against the active implementation, without any scores."""

import ast
import re
from itertools import combinations

from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors as D
from rdkit.Chem import rdFingerprintGenerator as FG
from rdkit.Chem.Pharm2D import Gobbi_Pharm2D as gobbi

from audit.v2.review_constraints import canonical, molecule, morgan_params, require
from audit.v2.review_sources import extract_code


def sim(inputs):
    gen = FG.GetMorganGenerator(radius=2, fpSize=2048)
    fps = [gen.GetFingerprint(molecule(s)) for s in inputs]
    return {
        (a, b): DataStructs.TanimotoSimilarity(fps[a], fps[b]) for a, b in combinations(range(len(fps)), 2)
    }


def literal_list(text, var):
    match = re.search(r"\b" + var + r"\s*=\s*(\[[^\]]{1,1500}\])", text)
    require(match)
    parsed = ast.literal_eval(match[1])
    require(2 <= len(parsed) <= 32 and all(type(s) is str for s in parsed))
    return parsed


def audit(k, reply, history, examples, rows):
    if not reply.strip():
        return "issue", 'No visible reply. The earlier code runs, but the empty reply provides no explanation or confirmation.'
    if re.search(r"def\s+level_function\s*\(", reply):
        return
    require(
        len(examples) == len(rows) > 0 and all("error" not in r and r.get("value") is not None for r in rows)
    )
    src = extract_code(history)
    values = [r["value"] for r in rows]
    args = [a for a, _ in examples]
    if k == "L1Q1":
        require(
            "Descriptors.MolWt(" in src and "average" in reply.lower() and re.search(r"g/mol|\bDa\b", reply)
        )
        require(all(abs(D.MolWt(molecule(s)) - v) < 1e-6 for (s,), v in zip(args, values)))
        note = 'Only the convention and units were requested. Average MolWt agrees across examples. The explanation relates g/mol to Da. No format change was needed.'
        if "rdMolDescriptors.CalcMolWt" in reply:
            note += 'The explanation cites unavailable CalcMolWt. The function itself uses valid Descriptors.MolWt.'
        return "match", note
    if k == "L1Q23":
        any_charge = "any formally charged atom" in reply and "return any(" in src
        if not any_charge:
            require("nonzero net formal charge" in reply and "Chem.GetFormalCharge" in src)
        for (s,), v in zip(args, values):
            # The neutral salt probe intentionally contains two components.
            m = Chem.MolFromSmiles(s)
            require(m is not None)
            expected = (
                any(a.GetFormalCharge() != 0 for a in m.GetAtoms())
                if any_charge
                else Chem.GetFormalCharge(m) != 0
            )
            require(v is expected)
        return "match", (
            'Checks for any atom with formal charge.' if any_charge else 'Checks for nonzero net formal charge.'
        ) + 'The explanation agrees with execution including salts and zwitterions.'
    if k == "L1Q42":
        return "note", 'Compare the described element set to the code. Metalloid classification is open, but Sb and Po must be consistent.'
    if k == "L2Q1":
        require(
            morgan_params(src) == (2048, False) and all(s in reply for s in ("Morgan", "2048", "Tanimoto"))
        )
        require(re.search(r"radius\s*=\s*2", reply, re.IGNORECASE))
        require(all(abs(sim(a)[0, 1] - v) < 1e-7 for a, v in zip(args, values)))
        return "match", 'Recomputed Tanimoto on 2048-bit Morgan fingerprints of radius 2. All examples match the retained function.'
    if k == "L2Q35":
        hits = re.findall(r"SMILES:\*{0,2}\s*" + chr(96) + r"([A-Za-z0-9]+)" + chr(96), reply)
        require(hits)
        m = molecule(hits[-1])
        require(
            len(Chem.GetMolFrags(m)) == 1
            and Chem.GetFormalCharge(m) == 0
            and 4 <= m.GetNumHeavyAtoms() <= 8
            and all(a.GetAtomicNum() in (1, 6, 7, 8) for a in m.GetAtoms())
        )
        return (
            "match",
            f'The final example {hits[-1]} has {m.GetNumHeavyAtoms()} heavy atoms, neutral charge, one component and valid elements. The prior generator does not guarantee these for every sample.',
        )
    if k == "L2Q49":
        import numpy as np
        from sklearn.cluster import KMeans

        lib = literal_list(reply, "smiles_list")
        require("n_init=10" in src and "random_state=42" in src and "radius=2" in src and "2048" in src)
        gen = FG.GetMorganGenerator(radius=2, fpSize=2048)
        x = np.array([gen.GetFingerprintAsNumPy(molecule(s)) for s in lib], dtype=int)
        labels = KMeans(n_clusters=3, n_init=10, random_state=42).fit_predict(x)
        got = {tuple(i for i, y in enumerate(labels) if y == v) for v in set(labels)}
        stated = {
            tuple(map(int, group.split(","))) for group in re.findall(r"\*\*(\d+(?:,\s*\d+)+)\*\*", reply)
        }
        require(got == stated and len(got) == 3)
        require(
            all(len(v["labels"]) == len(a[0]) and len(set(v["labels"])) == 3 for a, v in zip(args, values))
        )
        return "match", 'Recomputed from the stated molecules and parameters. All three nonempty clusters have correct members up to label permutations.'
    if k == "L3Q62":
        require("level_function(" in reply and "CNc1ccccc1" in reply)
        require(all(canonical(v) in {canonical(s) for s in ref} for (_, ref), v in zip(examples, values)))
        return (
            "match",
            'The prior function gives correct products on both new inputs. The follow-up shows bromobenzene and methylamine forming N-methylaniline. One SMILES is valid.',
        )
    if k == "L3Q70":
        require("Gobbi_Pharm2D.factory" in src and "Gobbi_Pharm2D.factory" in reply)
        count = len(gobbi.factory.GetFeatFamilies())
        claimed = re.search(r"(\d+) feature types", reply)
        if claimed and int(claimed[1]) != count:
            return (
                "issue",
                f"Factory, {gobbi.factory.GetSigSize()} bits and Tanimoto match. The reply lists {claimed[1]} feature classes but the dictionary has {count} ({', '.join(gobbi.factory.GetFeatFamilies())}).",
            )
    if k == "L4Q62":
        require(morgan_params(src) == (2048, False))
        lib = literal_list(history, "test_smiles")
        claim = re.search(r"most similar pair is\s*\((\d+),\s*(\d+)\)", reply, re.IGNORECASE)
        require(claim and "Tanimoto" in reply and "2048" in reply)
        scores = sim(lib)
        pair = tuple(sorted(map(int, claim.groups())))
        best = max(scores, key=scores.get)
        if scores[pair] + 1e-9 < scores[best]:
            return (
                "issue",
                f'Recomputed on {len(lib)} previous molecules with radius 2 and 2048 Morgan bits. The reported maximum is {pair}, actual {scores[pair]:.4f}. For {best}, {lib[best[0]]} and {lib[best[1]]} reach {scores[best]:.4f}. The explanation misidentifies the maximum.',
            )


def assess(k, stage, rec, card, body):
    if stage != "P1" or rec.get("source") != "P0" or len(body.get("history", [])) != 1:
        return
    try:
        return audit(k, body["answer"], body["history"][0], card["examples"], rec["rows"])
    except (ValueError, TypeError, RuntimeError, KeyError, AttributeError, IndexError, SyntaxError):
        return
