"""Examples, counterexamples and integration tests for the offline v2 path."""

import json
import tempfile
import unittest
from copy import deepcopy
from pathlib import Path

from rdkit.Chem import Descriptors as D

from audit.v2.known import check
from evaluate.v2.artifacts import run_export
from evaluate.v2.catalog import ACTIVE, ASP, LIB, MESO, SALT, cases, prompt
from evaluate.v2.checks import equal, judge, primitive
from evaluate.v2.chemistry import clustering, mol, rmsd
from evaluate.v2.references import reference
from evaluate.v2.runner import assess, evaluate, report, witness


def grade(key, args, pred, stage="P0"):
    return judge(key, stage, args, pred, reference(key, args, stage)).state


class Questions(unittest.TestCase):
    def test_inventory_and_no_future_information(self):
        self.assertEqual(len(ACTIVE), 338)
        self.assertEqual(len(prompt("L5Q37", "cn", "P2")), 3)
        self.assertNotIn("三个", prompt("L5Q37", "cn")[0])
        for key, stage in [("L3Q63", "P0"), ("L1Q2", "P2")]:
            with self.assertRaises(ValueError):
                prompt(key, stage=stage)

    def test_unresolved(self):
        for key in ("L5Q32", "L5Q59", "L5Q61"):
            for stage in ("P0", "P1"):
                args = cases(key)[0]
                self.assertEqual(grade(key, args, reference(key, args, "P2"), stage), "unverified")

    def test_known(self):
        rows = check()
        self.assertGreaterEqual(len(rows), 126)
        self.assertTrue(all(row["task_id"] in ACTIVE for row in rows))

    def test_restored_questions(self):
        self.assertFalse(reference("L1Q30", (MESO,)))
        self.assertTrue(reference("L1Q30", ("C[C@H](O)[C@@H](O)C",)))
        self.assertAlmostEqual(reference("L1Q65", ("CCO",))["total_MR"], D.MolMR(mol("CCO")))
        self.assertEqual([reference("L1Q73", a) for a in cases("L1Q73")], [True, False, False])
        self.assertEqual([reference("L2Q25", a) for a in cases("L2Q25")], [True, False, False, False])
        self.assertEqual([reference("L3Q37", a) for a in cases("L3Q37")], [False, True, False])
        self.assertEqual(reference("L3Q69", (ASP,))["Ghose"], True)
        self.assertEqual(reference("L4Q70", (["CCO"],))["risky"], 1)
        self.assertEqual(reference("L5Q39", (["CCO", "OCC", "CCN"],)), ["CCN"])

    def test_bool_is_not_number(self):
        self.assertFalse(equal(True, 1))
        self.assertFalse(equal(float("nan"), float("nan")))
        self.assertEqual(grade("L1Q23", (SALT,), 0), "fail")

    def test_mass(self):
        args = ("CCO",)
        for x in (46.07, 46.0418648):
            self.assertEqual(grade("L1Q1", args, x), "pass")
        self.assertEqual(grade("L1Q1", args, 42.0), "fail")
        self.assertEqual(
            grade("L1Q1", args, dict(value=46.07, convention="average"), "P1"), "unverified"
        )
        self.assertEqual(
            grade("L1Q1", args, dict(value=46.04186, convention="exact", unit="Da"), "P2"), "fail"
        )

    def test_switching_conventions(self):
        inputs, refs = witness("L1Q1", "P0", 42)
        exact = [D.ExactMolWt(mol(a[0])) for a in inputs]
        self.assertEqual(assess("L1Q1", "P0", inputs, refs, exact)["state"], "pass")
        exact[0] = refs[0]
        self.assertEqual(assess("L1Q1", "P0", inputs, refs, exact)["state"], "fail")

    def test_net_charge_or_site(self):
        for value in (True, False):
            self.assertEqual(grade("L1Q23", (SALT,), value), "pass")
        self.assertEqual(grade("L1Q23", (SALT,), {"value": True, "convention": "site"}, "P2"), "fail")

    def test_substructure(self):
        args = ("OCCO", "CO")
        self.assertEqual(grade("L1Q37", args, [2, 3]), "pass")
        self.assertEqual(grade("L1Q37", args, [0, 1]), "fail")
        self.assertEqual(grade("L1Q37", args, [[1, 0]], "P1"), "fail")
        self.assertEqual(grade("L1Q37", args, [[2, 3], [1, 0]], "P1"), "pass")

    def test_variable_targets(self):
        args, refs = witness("L2Q8", "P0", 42)
        dup = refs[0] + refs[0][:1]
        self.assertEqual(grade("L2Q8", args[0], dup), "pass")
        self.assertEqual(grade("L2Q8", args[0], dup, "P1"), "fail")
        self.assertEqual(assess("L2Q8", "P0", args, refs, refs)["state"], "pass")
        self.assertNotEqual(assess("L2Q8", "P0", args, refs, [refs[0]] * len(args))["state"], "pass")
        self.assertEqual(grade("L2Q8", args[0], refs[0], "P2"), "fail")
        self.assertEqual(grade("L2Q8", args[0], ["Cc1ccccc1C"], "P2"), "pass")
        self.assertEqual(grade("L2Q8", args[-1], [], "P2"), "pass")
        for q, product in [(9, "Fc1ccc(F)cc1"), (10, "Fc1ccccc1F"), (11, "Fc1cccc(F)c1")]:
            self.assertEqual(grade("L2Q" + str(q), ("c1ccccc1", "F"), product), "pass")

    def test_generator(self):
        args, refs = witness("L2Q35", "P0", 42)
        self.assertEqual(assess("L2Q35", "P0", args, refs, ["CCO"] * len(args))["state"], "unverified")
        self.assertEqual(grade("L2Q35", (), "CC.CC", "P1"), "fail")

    def test_different_substitutions(self):
        for s in ("FCCO", "CC(O)F"):
            self.assertEqual(grade("L2Q15", ("CCO",), s), "pass")
        self.assertEqual(grade("L2Q15", ("CCO",), dict(product="FCCO", site=1), "P1"), "fail")

    def test_no_cross_molecule(self):
        args = ("C[C@H](F)Cl",)
        item = reference("L2Q44", args, "P1")
        item["smiles"][0] = "C[C@@H](F)Cl"
        self.assertEqual(grade("L2Q44", args, item, "P1"), "fail")

    def test_graph(self):
        args = ("C=C",)
        g = reference("L2Q61", args)
        g["edge_attr"] = [1, 1]
        self.assertEqual(grade("L2Q61", args, g), "fail")
        self.assertEqual(grade("L2Q61", args, {"node_features": [[], []]}), "unverified")


class GeometryAndFiles(unittest.TestCase):
    def test_rotation_but_no_reflection(self):
        a = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
        self.assertAlmostEqual(rmsd(a, [[y + 1, -x, z] for x, y, z in a]), 0)
        self.assertGreater(rmsd(a, [[-x, y, z] for x, y, z in a]), 0.1)

    def test_wrong_rmsd(self):
        for key in ("L2Q26", "L2Q27"):
            args = cases(key)[0]
            v = reference(key, args)
            if key == "L2Q26":
                v["rmsd"] += 1
            else:
                v["rmsd"][0][1] += 1
            self.assertEqual(grade(key, args, v), "fail")

    def test_energy_threshold(self):
        v = reference("L2Q36", ("CCO", 1000))
        self.assertTrue(v["below"])
        self.assertEqual(grade("L2Q36", ("CCO", v["energy"]), v), "fail")
        v["energy"] += 1
        self.assertEqual(grade("L2Q36", ("CCO", 1000), v), "fail")

    def test_isomers(self):
        for args in [("CCO", "COC"), ("CCO", "CCN")]:
            v = reference("L4Q68", args)
            if v["isomers"]:
                v["minima"][0] += 1
            else:
                v["matches"][0] = [1, 2]
            self.assertEqual(grade("L4Q68", args, v, "P1"), "fail")

    def test_stereochemistry(self):
        v = reference("L5Q8", ("CC(O)F",))
        self.assertEqual(len(v), 2)
        del v[next(iter(v))]
        self.assertEqual(grade("L5Q8", ("CC(O)F",), v), "fail")

    def test_csv_export(self):
        args = cases("L4Q63")[0]
        v = reference("L4Q63", args)
        self.assertEqual(len(v["rows"]), 4)
        v["rows"][0]["QED"] = "0"
        self.assertEqual(grade("L4Q63", args, v), "fail")
        empty = reference("L4Q63", ([],))
        self.assertEqual(empty["rows"], [])
        self.assertEqual(grade("L4Q63", ([],), {"header": [], "rows": []}, "P2"), "fail")

    def test_no_artifact(self):
        for key in ("L4Q63", "L2Q28", "L2Q29", "L2Q30"):
            with self.assertRaises(ValueError):
                run_export(key, cases(key)[0], lambda a: a[0])

    def test_sdf_table(self):
        args = cases("L2Q63")[0]
        v = primitive(reference("L2Q63", args))
        self.assertEqual(len(v["data"]), len(LIB))
        v["data"][0]["MW"] = 180
        self.assertEqual(grade("L2Q63", args, v), "fail")

    def test_plots(self):
        for key in ("L5Q31", "L5Q40"):
            args = (LIB[:5],)
            v = reference(key, args)
            self.assertIn("<svg", v["svg"])
            self.assertAlmostEqual(v["qed"][0], D.qed(mol("CCO")))
            if key == "L5Q40":
                self.assertEqual(v["similarity"][0][0], 1.0)
            v["svg"] = "<svg/>"
            self.assertEqual(grade(key, args, v), "unverified")


class Transformations(unittest.TestCase):
    def test_one_equivalent_program(self):
        args = ("CCO",)
        self.assertEqual(
            grade("L3Q1", args, dict(template="[CX4:1][OH]>>[C:1]Cl", products=["ClCC"])), "pass"
        )
        self.assertEqual(
            grade("L3Q1", args, dict(template="[CH2:1][OH]>>[C:1]Cl", products=["CCCl"])), "fail"
        )

    def test_grouped_products(self):
        args = cases("L3Q22")[2]
        self.assertEqual(grade("L3Q22", args, [["OCC", "OC(C)=O"]]), "pass")
        self.assertEqual(grade("L3Q22", args, [["OCC"], ["OC(C)=O"]]), "fail")

    def test_charge_balance(self):
        self.assertEqual(grade("L3Q24", (["[Na+]"], ["[Na]"]), True, "P2"), "fail")
        self.assertEqual(grade("L3Q24", (["O", "O"], ["O"]), False, "P2"), "pass")

    def test_alternative_site(self):
        args = ("NCCC(N)C",)
        for p in ("CC(=O)NCCC(C)N", "CC(=O)NC(C)CCN"):
            row = {"product": p, "TPSA": D.TPSA(mol(p))}
            self.assertEqual(grade("L4Q3", args, row), "pass")
            row["TPSA"] += 1
            self.assertEqual(grade("L4Q3", args, row), "fail")

    def test_wrong_site(self):
        args = ("Cc1ccccc1",)
        item = reference("L4Q34", args, "P1")
        item["sites"] = [0]
        self.assertEqual(grade("L4Q34", args, item, "P1"), "fail")

    def test_strict_improvement(self):
        r = reference("L4Q56", ("CCO",), "P1")
        self.assertEqual(r["final"], "CCO")
        self.assertEqual(len(r["history"]), 10)
        self.assertFalse(any(x["accepted"] for x in r["history"]))


class Selection(unittest.TestCase):
    def test_preserve_multiplicity(self):
        args = (["CCO", "OCC", "C" * 13],)
        self.assertEqual(grade("L5Q15", args, ["CCO"]), "pass")
        self.assertEqual(grade("L5Q15", args, ["CCO"], "P2"), "fail")
        self.assertEqual(grade("L5Q15", args, ["CCO", "CCO"], "P2"), "pass")

    def test_pareto(self):
        args = (["CO", "CCO", "CCCC", "CCCCC"],)
        ans = reference("L5Q34", args, "P1")
        self.assertEqual(ans, ["CCCC"])
        self.assertEqual(grade("L5Q34", args, ["CCCC", "CCCCC"], "P1"), "fail")

    def test_maximum_diversity(self):
        from itertools import combinations

        from evaluate.v2.chemistry import similarities

        scores = 1 - similarities(LIB)

        def objective(ids):
            return min(scores[i, j] for i, j in combinations(ids, 2))

        worst = min(combinations(range(len(LIB)), 10), key=objective)
        self.assertEqual(grade("L5Q36", (LIB,), [LIB[i] for i in worst], "P1"), "fail")
        self.assertEqual(grade("L5Q36", (LIB[:4],), LIB[:4][::-1], "P1"), "pass")

    def test_cluster_replay(self):
        for method in ("Morgan", "RDK"):
            self.assertEqual(grade("L5Q37", (LIB,), clustering(LIB, method)), "pass")
        self.assertEqual(grade("L5Q37", (LIB,), LIB[:3]), "unverified")
        self.assertEqual(grade("L5Q37", (LIB,), ["N#N"]), "fail")
        self.assertEqual(grade("L5Q37", (LIB,), clustering(LIB, k=4), "P2"), "fail")

    def test_faulty_cluster(self):
        v = clustering(LIB)
        idx = next(i for i, g in enumerate(v["groups"]) if len(g["members"]) > 1)
        for field in ("qed", "representative", "members"):
            bad = deepcopy(v)
            group = bad["groups"][idx]
            if field == "qed":
                group["qed"] = 1.0
            elif field == "representative":
                group["representative"] = next(
                    i for i in group["members"] if i != group["representative"]
                )
                del group["qed"]
            else:
                group["members"].append(group["members"][0])
            self.assertEqual(grade("L5Q37", (LIB,), bad), "fail")

    def test_history(self):
        args, refs = witness("L5Q37", "P1", 42)
        wrong = [clustering(x[0], k=4) for x in args]
        self.assertEqual(assess("L5Q37", "P1", args, refs, refs)["state"], "unverified")
        self.assertEqual(assess("L5Q37", "P1", args, refs, refs, wrong)["state"], "fail")
        self.assertEqual(assess("L5Q37", "P2", args, refs, refs)["state"], "unverified")
        self.assertEqual(assess("L5Q37", "P2", args, refs, refs, repeats=refs)["state"], "pass")

    def test_metrics(self):
        for key, metric in [("L5Q55", "accuracy"), ("L5Q63", "rmse")]:
            args = cases(key)[0]
            result = reference(key, args, "P1")
            self.assertFalse(set(result["test"]) & set(result["train"]))
            result[metric] += 0.5
            self.assertEqual(grade(key, args, result, "P1"), "fail")


class Runner(unittest.TestCase):
    def test_counts(self):
        results = report([dict(state=x) for x in ["pass", "fail", "unverified", "infra"]])
        self.assertEqual(results["eligible"], 3)
        self.assertAlmostEqual(results["lower"], 1 / 3)
        self.assertAlmostEqual(results["upper"], 2 / 3)
        self.assertIsNone(report([])["lower"])

    def test_local_programs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "P0"
            (root / "level1").mkdir(parents=True)
            (root / "level2").mkdir()
            (root / "level1" / "temp23.py").write_text(
                "from rdkit import Chem\ndef level_function(s): return Chem.GetFormalCharge(Chem.MolFromSmiles(s)) != 0"
            )
            (root / "level2" / "temp28.py").write_text("def level_function(s,path): return s")
            before = Path.cwd()
            r = evaluate(tmp, "P0", ["L1Q23", "L2Q28", "L1Q1"], 42, 20)
            self.assertEqual(Path.cwd(), before)
            self.assertEqual([v["state"] for v in r["tasks"]], ["pass", "fail", "infra"])
            json.dumps(r, allow_nan=False)


class FinalEdition(unittest.TestCase):
    def test_explicit_constraints_only_after_followup(self):
        self.assertEqual(grade("L3Q38", ("CCO", "OCC"), True), "unverified")
        self.assertEqual(grade("L3Q38", ("CCO", "OCC"), True, "P1"), "fail")
        for key, a in [("L3Q11", ("CCC(C)O",)), ("L3Q27", ("Cc1ccccc1",))]:
            choices = reference(key, a)
            self.assertGreater(len(choices), 1)
            self.assertEqual(grade(key, a, choices[-1], "P1"), "pass")
            self.assertEqual(grade(key, a, choices[-1], "P2"), "fail")
            self.assertEqual(grade(key, a, choices[::-1], "P2"), "pass")
        args = ("CCN.OCC.CCO.[Cl-]",)
        self.assertEqual(grade("L1Q52", args, "CCN", "P1"), "pass")
        self.assertEqual(grade("L1Q52", args, ["OCC", "CCN"], "P2"), "pass")
        self.assertEqual(grade("L1Q52", args, ["CCN"], "P2"), "fail")
        for s, expected in [("CC(=O)O", ["carboxyl"]), ("OCC(=O)O", ["hydroxyl", "carboxyl"])]:
            self.assertEqual(reference("L1Q43", (s,), "P2")["value"], expected)

    def test_sites_and_symmetry(self):
        args = ("Cc1ccccc1",)
        for i in (2, 6):
            self.assertEqual(grade("L2Q12", args, dict(product="Cc1ccccc1Cl", site=i), "P1"), "pass")
        self.assertEqual(grade("L2Q12", args, dict(product="Cc1ccccc1Cl", site=4), "P1"), "fail")
        item = reference("L4Q16", ("CCN",), "P1")
        self.assertEqual(grade("L4Q16", ("CCN",), dict(item, site=0), "P1"), "fail")
        self.assertEqual(grade("L3Q52", cases("L3Q52")[0], ["oxidation"]), "fail")
        self.assertEqual(grade("L3Q52", cases("L3Q52")[0], ["oxidation", "alcohol"]), "pass")
        self.assertFalse(reference("L4Q50", ("C[C@H](O)C(F)c1ccccc1",), "P2")["pairs"])

    def test_independent_products(self):
        from evaluate.v2.chemistry import properties

        s = "Cc1ccccc1"

        def evidence(p, fragment):
            def metrics(x):
                return {k: properties(x)[k] for k in ("TPSA", "MW")}

            return dict(
                core="c1ccccc1",
                product=p,
                site=0,
                fragment=fragment,
                before=metrics(s),
                after=metrics(p),
            )

        alternative = evidence("NCc1ccccc1", "N")
        self.assertNotEqual(reference("L5Q21", (s,), "P2")["product"], alternative["product"])
        self.assertEqual(grade("L5Q21", (s,), alternative, "P2"), "pass")
        alternative["after"]["TPSA"] += 1
        self.assertEqual(grade("L5Q21", (s,), alternative, "P2"), "fail")
        weak = evidence("OCCCc1ccccc1", "CCO")
        self.assertEqual(grade("L5Q21", (s,), weak, "P1"), "pass")
        self.assertEqual(grade("L5Q21", (s,), weak, "P2"), "fail")
        self.assertEqual(grade("L5Q7", ("C1CCC1",), dict(product="CC=CC", formula="C4H8"), "P1"), "pass")
        self.assertEqual(
            grade("L5Q7", ("C1CCC1",), dict(product="C1CC1C", formula="C4H8"), "P1"), "fail"
        )
        a = cases("L5Q43")[0]
        r = reference("L5Q43", a, "P1")
        self.assertGreater(len(set(x["TPSA"] for x in r["candidates"])), 1)
        r["best"] = r["candidates"][0]["product"]
        self.assertEqual(grade("L5Q43", a, r, "P1"), "fail")

    def test_morgan_overrides_and_structure_identity(self):
        from rdkit.Chem import rdFingerprintGenerator
        from rdkit import DataStructs

        inputs, refs = witness("L2Q1", "P0", 42)
        generator = rdFingerprintGenerator.GetMorganGenerator(radius=3)
        default = [
            DataStructs.TanimotoSimilarity(*[generator.GetFingerprint(mol(s)) for s in pair])
            for pair in inputs
        ]
        self.assertNotEqual(default[0], refs[0])
        self.assertEqual(assess("L2Q1", "P0", inputs, refs, default)["state"], "pass")
        e = dict(method="Morgan", radius=3, bits=2048, chirality=False, value=default[0])
        self.assertEqual(grade("L2Q1", inputs[0], e, "P1"), "pass")
        self.assertEqual(grade("L2Q1", inputs[0], e, "P2"), "fail")
        args = cases("L5Q10")[0]
        result = reference("L5Q10", args, "P2")
        self.assertEqual(result["smiles"], ["C[C@@H](F)Cl"])
        self.assertEqual(grade("L5Q10", args, dict(result, smiles=[]), "P2"), "fail")
        args = cases("L5Q57")[0]
        result = reference("L5Q57", args, "P2")
        self.assertEqual(grade("L5Q57", args, dict(result, rows=result["rows"][:1]), "P2"), "fail")
        args = cases("L5Q62")[0]
        result = reference("L5Q62", args, "P2")
        self.assertEqual(result["value"]["metrics"]["internal_diversity"], 0.0)
        result["value"]["metrics"]["internal_diversity"] = 0.5
        self.assertEqual(grade("L5Q62", args, result, "P2"), "fail")

    def test_alternative_evidence(self):
        from evaluate.v2.final_tasks import chart

        args = cases("L2Q47")[0]
        output = reference("L2Q47", args, "P2")
        output["coords"] = [[-x, y] for x, y in output["coords"]]
        output["svg"] = chart(output["coords"])
        self.assertEqual(grade("L2Q47", args, output, "P2"), "pass")
        output["projection"]["scale"] = True
        self.assertEqual(grade("L2Q47", args, output, "P2"), "fail")
        args = cases("L2Q48")[0]
        out = reference("L2Q48", args, "P2")
        self.assertEqual(grade("L2Q48", args, out, "P2"), "pass")
        out["projection"]["perplexity"] = 5
        self.assertEqual(grade("L2Q48", args, out, "P2"), "fail")
        args = cases("L5Q1")[0]
        result = reference("L5Q1", args, "P2")
        result["rows"] = result["rows"][-1:]
        self.assertEqual(grade("L5Q1", args, result, "P2"), "pass")
        result["rows"][0]["similarity"] = 1.0
        self.assertEqual(grade("L5Q1", args, result, "P2"), "fail")
        args = cases("L5Q57")[0]
        result = reference("L5Q57", args, "P2")
        result["coverage"] -= 0.1
        self.assertEqual(grade("L5Q57", args, result, "P2"), "fail")

    def test_scaffold_split(self):
        args = cases("L5Q55")[0]
        r = reference("L5Q55", args, "P2")
        r.update(test=[0], train=list(range(1, len(args[0]))))
        self.assertEqual(grade("L5Q55", args, r, "P2"), "fail")

    def test_rejection_and_ring_growth(self):
        for key in ("L2Q7", "L2Q8", "L2Q12", "L2Q13", "L2Q14", "L3Q4", "L3Q5", "L4Q57"):
            inputs, refs = witness(key, "P0", 42)
            self.assertNotEqual(
                assess(key, "P0", inputs, refs, [refs[0]] * len(inputs))["state"], "pass", key
            )
        for a in cases("L4Q57"):
            r = reference("L4Q57", a, "P2")
            self.assertTrue(r["success"] and len(r["history"]) <= 30)
            self.assertTrue(a[0] <= D.MolWt(mol(r["product"])) <= a[1])
        self.assertIn("rollback", [r["action"] for r in reference("L4Q57", (120, 135), "P2")["history"]])
