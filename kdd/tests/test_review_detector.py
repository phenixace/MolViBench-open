"""Regression tests for blind detector integration and adjudication."""

import unittest

from rdkit import Chem
from rdkit.Chem import QED, Crippen, rdMolDescriptors

from audit import evaluation_compare as scores
from audit import review_controls, review_detector, review_pipeline
from audit import review_witnesses as rules


class OfflineDetectorTest(unittest.TestCase):
    def test_current_checks_and_explicit_review_take_priority_over_screening(self):
        changed = dict(scores.rule_result("pass"), board_state="fail", board_strict=0)
        self.assertEqual(scores.adjudicate(changed, {})["hybrid"], 1)
        self.assertEqual(scores.adjudicate(changed, {"choice": "no"})["hybrid"], 0)
        changed.update(rule_state="fail", strict=0, board_state="pass", board_strict=1)
        self.assertEqual(scores.adjudicate(changed, {})["hybrid"], 0)
        self.assertEqual(scores.adjudicate(changed, {"choice": "yes"})["hybrid"], 1)
        changed["rule_state"] = "insufficient"
        self.assertEqual(scores.adjudicate(changed, {})["source"], "pending")
        self.assertIsNone(scores.adjudicate(changed, {})["hybrid"])
        self.assertIsNone(scores.adjudicate(changed, {"choice": "hold"})["hybrid"])

    def test_incomplete_data_are_not_negative_labels(self):
        rule = scores.rule_result("different")
        row = rule | scores.adjudicate(rule, {}) | {"astra_system": 1}
        result = scores.counts([row])
        self.assertEqual(result["strict_rate"], 0)
        self.assertIsNone(result["hybrid_rate"])
        self.assertEqual(result["insufficient"], 1)

    def test_atom_order_and_precision(self):
        ref = {"0": 1.2345, "1": -0.12}
        self.assertTrue(rules.atom_output("L1Q57", [1.234548, -0.12], ref))
        with self.assertRaises(ValueError):
            rules.atom_output("L1Q57", [-0.12, 1.234548], ref)
        with self.assertRaises(ValueError):
            rules.atom_output("L1Q63", ["SP3"], {"0": "SP2"})

    def test_sparse_does_not_imply_binary(self):
        args = [["CCCC"], ["CCCO"]]

        def row(a):
            fp = rdMolDescriptors.GetTopologicalTorsionFingerprint(Chem.MolFromSmiles(a[0]))
            return {
                "value": {
                    "__rdkit_fp__": "LongSparseIntVect",
                    "length": fp.GetLength(),
                    "counts": {str(i): n for i, n in fp.GetNonzeroElements().items()},
                }
            }

        rec = {"source": "P0", "rows": [row(a) for a in args]}
        card = {"pending": False, "examples": [(a, None) for a in args]}
        self.assertEqual(rules.verify("L2Q54", "P0", rec, card, "")[0], "yes")
        rec["rows"][0]["value"]["counts"] = {}
        self.assertIsNone(rules.verify("L2Q54", "P0", rec, card, ""))
        rec["source"] = "P1"
        self.assertIsNone(rules.verify("L2Q54", "P1", rec, card, ""))

    def test_smiles_and_metadata_cannot_replace_geometry(self):
        row = dict(task="L2Q19", stage="P0", route="different", blind_id="probe")
        case = dict(value="CCO")
        rec = dict(rows=[case, case], source="P0", control_rows=[case, case])
        card = dict(examples=[(("CCO",), None), (("CCC",), None)])
        self.assertIsNone(review_detector.decide(row, rec, card, dict(answer=""), None))

    def test_no_partial_receipts(self):
        rec = {"rows": [{"value": "CCO"}]}
        self.assertFalse(review_controls.compatible([{"value": "CCO"}], rec, 1))
        self.assertFalse(review_controls.compatible([{"value": "CCN"}, {"value": 0}], rec, 1))
        self.assertIs(review_detector.full_preview(rec, [{"value": "CCC"}]), rec)

    def test_seed_replay_must_be_complete(self):
        c = {"input": "CCO", "no_site": False, "probe": False, "counts": {"verified": 60}, "distinct": 2}
        r = {"random_replay": {"seeds": 60, "cases": [c], "counts": {"verified": 60}}}
        self.assertEqual(rules.random_edit("L2Q15", "P0", r, [["CCO"]])[0], "yes")
        c["counts"]["verified"] = 59
        with self.assertRaises(ValueError):
            rules.random_edit("L2Q15", "P0", r, [["CCO"]])

    def test_maxmin_allows_ties_but_requires_indices(self):
        good = {"input_indices": [0, 1], "starting_point": 0, "distance_measure": "1 - Tanimoto"}
        rules.greedy(["CCO", "CCN"], good, "P2")
        with self.assertRaises(ValueError):
            rules.greedy(["CCO", "CCN"], dict(good, input_indices=[0, 0]), "P2")
        with self.assertRaises(ValueError):
            rules.greedy(["CCO", "CCN"], dict(good, input_indices=[1, 0], starting_point=1), "P2")

    def test_intermediate_logp_may_be_out_of_bounds(self):
        smiles = "CCc1ccccc1"
        mol = Chem.MolFromSmiles(smiles)
        v = {
            "products": ["Oc1ccccc1", "Cc1ccccc1", smiles],
            "source_fragment": "c1ccccc1",
            "partner_fragments": ["O", "C", "CC"],
            "survivors": [{"smiles": smiles, "logp": Crippen.MolLogP(mol), "qed": QED.qed(mol)}],
        }
        self.assertLess(Crippen.MolLogP(Chem.MolFromSmiles("Cc1ccccc1")), 2)
        self.assertEqual(rules.joined("c1ccccc1", v), 1)
        v["survivors"] = []
        with self.assertRaises(ValueError):
            rules.joined("c1ccccc1", v)

    def test_mmp_gap_tracks_activities(self):
        a = review_controls.controls("L5Q56")
        self.assertEqual([review_pipeline.mmp_gap(t) for t in a], [3.0, 3.0, 3.0, 8.0])
        rows = [{"value": {"mean_delta": n}} for n in (3, -3, 3, -8)]
        self.assertIsNone(review_pipeline.mmp_counterexample(a, rows))
        rows[1]["value"]["mean_delta"] = 1
        self.assertEqual(review_pipeline.mmp_counterexample(a, rows)[0], "no")

    def test_no_implicit_shared_admet_cutoff(self):
        lib = review_controls.controls("L5Q61")[-1][1]
        self.assertFalse(review_pipeline.bypasses("return_result = hits", lib, [lib[0]]))
        src = "if mw>500 or logp>5:\n    if violations>1:\n        filtered = top_hits[:10]"
        self.assertTrue(review_pipeline.bypasses(src, lib, [lib[0]]))
        self.assertFalse(review_pipeline.bypasses(src, lib, []))

    def test_unknown_stage_and_stale_inputs_are_not_reused(self):
        rec = {"source": "P0", "rows": [{"value": 1}, {"value": 2}]}
        self.assertIsNone(rules.verify("L1Q57", "P1", rec, {}, ""))
        self.assertIsNone(rules.verify("L1Q57", "P0", rec, {"pending": True}, ""))
