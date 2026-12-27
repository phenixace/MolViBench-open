"""Regressions for chemistry evidence, incomplete screens and paired scoring."""

import hashlib
import unittest
from audit.v2 import evaluation_compare as comparison, review_binding, review_casework
from audit.v2 import review_geometry as geom, review_more, review_five, review_ranges
from audit.v2.review_assist import candidate_table, prop, sim
from audit.v2.review_chart import WORKER
from evaluate.v2.chemistry import conformers
from evaluate.v2.references import reference


class Semantics(unittest.TestCase):
    def test_rotor_screen_before_duplicate_policy(self):
        examples = [([["CCO", "OCC", "CCN"]], ["CCO", "CCO", "CCN"])]

        def check(v):
            return review_five.five_more(15, "P0", [], [dict(value=v)], {}, examples, "")[0]

        self.assertEqual(check(["CCO", "CCN"]), "yes")
        self.assertEqual(check(["OCC", "CCO", "CCN"]), "yes")
        self.assertEqual(check(["CCO"]), "no")
        self.assertEqual(check(["CCO", "CCN", "CCN"]), "no")

    def test_duplicate_geometry_and_omitted_isomer(self):
        s = "CC(O)F"
        v = conformers(s, 42)
        events = [["embed", key, 10, 10] for key in v]
        self.assertTrue(geom.verify(s, v, events)["ok"])
        self.assertFalse(geom.verify(s, v, [])["ok"])
        one = v[next(iter(v))]["xyz"]
        # An exact rigid rotation and translation cannot create a new conformer.
        one.append([[-y + 3, x - 2, z + 2] for x, y, z in one[0]])
        self.assertIn("0.000000", geom.verify(s, v, events)["issue"])
        one.pop()
        v.pop(next(iter(v)))
        self.assertIn("omitted", geom.verify(s, v, events)["issue"])
        self.assertEqual(geom.verify(s, v, [])["issue"], "")

    def test_ring_symmetry(self):
        biphenyl = "c1ccccc1-c1ccccc1"
        self.assertEqual(len(review_more.disub("c1ccccc1")), 3)
        self.assertEqual(len(review_more.disub(biphenyl)), 6)
        self.assertEqual(len(review_more.disub(biphenyl, cross=True)), 12)

    def test_reference_matrix_is_over_paired_structures(self):
        s = "C[C@H](O)C(F)c1ccccc1"
        ref = reference("L4Q50", (s,), "P0")
        self.assertFalse(ref["pairs"])
        self.assertEqual(len(ref["isomers"]), 2)
        rows = [dict(value={"similarity_matrix": [[1.0, 1.0], [1.0, 1.0]]})]
        self.assertEqual(review_more.pairs50([([s], ref)], rows, "")[0], "no")
        s = "CC(O)c1ccccc1"
        ref = reference("L4Q50", (s,), "P0")
        rows = [
            dict(
                value=dict(similarity_matrix=[[1.0, 1.0], [1.0, 1.0]], pairs=ref["pairs"], order=ref["order"])
            )
        ]
        code = "fp = Chem.RDKFingerprint(m)\nDataStructs.TanimotoSimilarity(x, y)"
        self.assertEqual(review_more.pairs50([([s], ref)], rows, code)[0], "yes")
        rows[0]["value"]["order"] *= 2
        with self.assertRaises(ValueError):
            review_more.pairs50([([s], ref)], rows, code)

    def test_conditional_empty_and_unwritten_csv(self):
        examples = [([["CCO"]], dict(rows=[{}])), ([["invalid"]], dict(rows=[]))]
        missing = dict(error="FileNotFoundError · result1.csv", artifact_status=dict(csv_written=False))
        rows = [dict(value=dict(rows=[dict(SMILES="CCO")])), missing]
        self.assertEqual(review_more.csv63(examples, rows, "P0")[0], "no")
        rows[1] = dict(value=dict(rows=[]), artifact_status=dict(csv_written=True))
        self.assertIsNone(review_more.csv63(examples, rows, "P0"))
        rows[0]["value"]["rows"].append(dict(SMILES="OCC"))
        self.assertIn("eduplicat", review_more.csv63(examples, rows, "P0")[1])

    def test_future_table_does_not_replace_cutoff(self):
        src = "def level_function(lib, query, top_n=10):return lib[:top_n]"
        b = review_binding.adapt("L5Q59", "P0", src, [(["CCC"], "CO", {})])
        self.assertEqual(b.args, [(["CCC"], "CO")])
        self.assertFalse(b.comparable)
        self.assertIsNone(review_binding.adapt("L5Q59", "P1", src, [(["CCC"], "CO", {})]))

    def test_recomputed_similarity_and_claim(self):
        tab = candidate_table(1, "P0", [["CCO", "CCC"]], [["OCC", 0.1], ["c1ccccc1", 1.0]], (2048, False), "")
        self.assertEqual(tab["rows"][0][3], 1)
        self.assertIn("Identical to input", tab["rows"][0][-1])
        self.assertIn("Below comparison threshold", tab["rows"][1][-1])
        self.assertIn("Differs from maximum", tab["rows"][1][-1])

    def test_q47_rejected_products_are_not_out_of_range_hits(self):
        hit = "CCc1ccccc1"
        selected = [{"smiles": "c1ccccc1CC", "qed": round(prop(hit, "qed"), 4)}]
        for key, pool in [("all_products", ["CCO", hit]), ("products", [{"smiles": "CCO"}, {"smiles": hit}])]:
            tab = candidate_table(47, "P1", ["C"], {key: pool, "survivors": selected}, None, "")
            self.assertEqual(tab["marked"], [])
            self.assertEqual([row[-1] for row in tab["rows"]], ["Pass", "Correctly excluded"])
            self.assertIn("Generated 2 · Selected 1", tab["title"])

    def test_q47_selection_checks_both_directions_and_empty_set(self):
        v = {"products": ["CCO", "CCc1ccccc1"], "survivors": [{"smiles": "OCC", "qed": prop("CCO", "qed")}]}
        tab = candidate_table(47, "P1", ["C"], v, None, "")
        self.assertEqual(tab["marked"], [0, 1])
        self.assertEqual([r[-1] for r in tab["rows"]], ["Selected outside LogP range", "In range but omitted"])
        v["survivors"] = []
        self.assertEqual(candidate_table(47, "P1", ["C"], v, None, "")["marked"], [1])
        v["products"] = ["CCO"]
        self.assertEqual(candidate_table(47, "P1", ["C"], v, None, "")["marked"], [])

    def test_filter_probe_checks_both_directions(self):
        src = "def level_function(lib, logp_range, mw_range): return (D.MolWt, D.MolLogP)"
        args = [[["CCO", "c1ccccc1"]]] * 2
        rec = dict(
            source="P0",
            unbound=True,
            inputs=args,
            range_checks=dict(
                source=hashlib.sha256(src.encode()).hexdigest(),
                ranges=review_ranges.TESTS,
                outputs=[["CCO", "c1ccccc1"], ["CCO"], ["CCO", "c1ccccc1"], ["c1ccccc1"]] * 2,
            ),
        )

        def check():
            return review_casework.propose("L5Q33", "P0", rec, {}, src)

        self.assertEqual(check()[0], "yes")
        rec["range_checks"]["outputs"][-1] = ["CCO", "c1ccccc1"]
        self.assertIsNone(check())

    def test_heatmap_bad_alignment_cannot_pass(self):
        compile(WORKER, "chart", "exec")
        lib = ["CCO", "CCN"]
        mat = [[sim(a, b, (2048, False)) for b in lib] for a in lib]
        scores = [prop(s, "qed") for s in lib]
        edges = [30, 20, 10]
        series = [["image", mat, edges, [0, 10, 20]], ["image", [[x] for x in scores], edges, [21, 31]]]
        rows = [dict(value=[{}, mat, scores, "Morgan Tanimoto"], media=[{}])]
        src = "fp=FG.GetMorganGenerator(radius=2)\nDataStructs.TanimotoSimilarity(x,y)"

        def check():
            return review_five.plotted(40, [(lib,)], rows, {"chart_series": [series]}, src)

        self.assertEqual(check()[0], "yes")
        series[1][2] = list(reversed(edges))
        with self.assertRaises(ValueError):
            check()

    def test_top_five_not_just_list_shape(self):
        lib = ["CCO", "CCN"]
        values = [[[s, prop(s, "qed"), prop(s, "tpsa")] for s in lib]]
        self.assertEqual(review_five.ranking32([(lib,)], values)[0], "yes")
        values[0].reverse()
        with self.assertRaises(ValueError):
            review_five.ranking32([(lib,)], values)


class Comparison(unittest.TestCase):
    def test_special_routes_are_task_and_direction_specific(self):
        from audit.v2.review_service import validate_routes

        tasks = {"a": "L4Q63", "b": "L5Q33"}
        groups = dict(a="error", b="unbound")
        choices = dict(a="no", b="yes")
        screen = {
            i: dict(origin=route, rule="constraints", choice=choices[i], case_at="2026-12-24")
            for i, route in groups.items()
        }
        data = dict(uid="sample", groups=groups, screen=screen)
        validate_routes(data, "sample", tasks)
        screen["a"]["choice"] = "yes"
        with self.assertRaises(ValueError):
            validate_routes(data, "sample", tasks)
        screen["a"]["choice"] = "no"
        screen["b"].pop("case_at")
        with self.assertRaises(ValueError):
            validate_routes(data, "sample", tasks)

    def test_abstention_zero_but_hybrid_still_pending(self):
        r = comparison.rule_result("no_reference")
        self.assertEqual((r["strict"], r["rule_state"]), (0, "insufficient"))
        self.assertIsNone(comparison.adjudicate(r, {})["hybrid"])
        human = comparison.adjudicate(r, {"choice": "yes"})
        self.assertEqual((human["manual"], human["hybrid"], r["strict"]), (1, 1, 0))
        self.assertEqual(comparison.rule_result("api_fail")["rule_state"], "fail")
        with self.assertRaises(ValueError):
            comparison.rule_result("null", dict(origin="different", choice="yes"))

    def test_automatic_never_implies_human_vote(self):
        r = comparison.rule_result("pass")
        self.assertEqual(comparison.adjudicate(r, {}), dict(manual=None, hybrid=1, source="automatic"))
        self.assertIsNone(comparison.adjudicate(r, {"choice": "hold"})["hybrid"])
        self.assertIsNone(comparison.adjudicate(r, {"flag": True})["hybrid"])
        self.assertEqual(comparison.adjudicate(r, {"choice": "no"})["hybrid"], 0)
        length = comparison.adjudicate(comparison.rule_result("length"), dict(choice="hold"))
        self.assertEqual((length["manual"], length["hybrid"]), (None, 0))

    def test_agreement_ignores_missing_data(self):
        pair = comparison.pair([dict(a=1, b=1), dict(a=0, b=1), dict(a=0, b=None)], "a", "b")
        self.assertEqual((pair["agreement"], pair["n"], pair["right_only"]), (0.5, 2, 1))
        self.assertIsNone(comparison.pair([dict(a=1, b=1)], "a", "b")["kappa"])
