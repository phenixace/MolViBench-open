"""Synthetic witnesses for additional L4 and L5 checks; no deck or reviewer required."""

import unittest

from audit.v2 import review_audit as audit
from audit.v2 import review_l5 as five
from audit.v2 import review_stress as stress
from audit.v2.review_assist import prop


class ConditionalControls(unittest.TestCase):
    def test_ester_not_acid(self):
        more = {
            "added": [["CCOC(=O)CC"]],
            "rows": [{"value": None}, {"value": 88.15, "descriptor": [["MolWt", "CCCOCC", 88.15]]}],
        }
        choice, note = stress.assess("L4Q25", "P0", "", more, [["CCC"]])
        self.assertEqual(choice, "no")
        self.assertIn("CCOC(=O)CC", note)
        self.assertIn("CCCOCC", note)
        more["rows"][1] = {"value": None}
        self.assertEqual(stress.assess("L4Q25", "P0", "", more, [["CCC"]])[0], "yes")

    def test_status_disambiguates_raw_logp(self):
        row = {"value": 1.4163, "descriptor": [["MolLogP", "CCC", 1.4163]]}
        with self.assertRaises(five.Counterexample):
            stress.edit(1, "P0", "CCC", row)
        row["value"] = {"matched": False, "logp": 1.4163}
        try:
            stress.edit(1, "P0", "CCC", row)
        except five.Counterexample:
            self.fail("explicit negative status must not trigger a bare-property failure")
        except ValueError:
            pass

    def test_charge_control_and_one_reopening_per_counterexample(self):
        args = [["CN1CCCCC1"], ["C[NH2+]C"], ["C[N+](C)(C)C"]]

        def check(values):
            more = {"added": args, "rows": [{"value": x} for x in values]}
            return stress.assess("L4Q36", "P0", "", more, [])

        self.assertIsNone(check([0, 0, 0]))
        self.assertIsNone(check([False, True, True]))
        proposal = check([0, 1, 1])
        self.assertEqual(proposal[0], "no")
        old = {"origin": "different", "choice": "no", "case_at": "old"}
        changed = audit.change("different", old, proposal, "now")
        self.assertTrue(changed["charge_verified"])
        self.assertIsNone(audit.change("different", changed, proposal, "later"))
        self.assertEqual(old["case_at"], "old")

    def test_no_revoke_on_missing_evidence(self):
        self.assertIsNone(audit.change("pass", None, None, "now"))
        self.assertIsNone(audit.change("null", {"origin": "null", "choice": "yes"}, None, "now"))
        self.assertEqual(audit.change("pass", None, ("no", "counterexample"), "now")["origin"], "different")
        self.assertIsNone(audit.change("api_fail", None, ("yes", "other"), "now"))

    def test_ambiguous_output_blocks_positive(self):
        more = {"added": [["CCC"]], "rows": [{"value": {"unknown": "logp"}}, {"value": None}]}
        self.assertIsNone(stress.assess("L4Q1", "P0", "", more, [["c1ccccc1"]]))


class LevelFiveControls(unittest.TestCase):
    def test_canonical_deduplication(self):
        parent = "c1ccccc1"
        got = ["C" * i + parent for i in range(1, 11)]
        self.assertTrue(stress.generated(3, "P0", [parent], got, ""))
        got[-1] = "c1ccccc1C"
        with self.assertRaisesRegex(five.Counterexample, "9 unique"):
            stress.generated(3, "P0", [parent], got, "")

    def test_no_dedup_assumption_for_ranking(self):
        with self.assertRaises(ValueError) as err:
            stress.five(35, "P0", [["CCO", "OCC"]], [["CCO", 1.98]], "")
        self.assertNotIsInstance(err.exception, five.Counterexample)

    def test_search_trace_is_not_the_final_choice(self):
        parent = "Oc1ccccc1"
        result = {"original_tpsa": prop(parent, "tpsa"), "derivatives": [{"smiles": "c1ccccc1", "tpsa": 0.0}]}
        with self.assertRaises(five.Counterexample):
            five.optim(21, "P0", [parent], result)
        result["best_derivative_smiles"] = "Oc1ccccc1O"
        with self.assertRaises(ValueError) as err:
            five.optim(21, "P0", [parent], result)
        self.assertNotIsInstance(err.exception, five.Counterexample)

    def test_isomer_is_not_the_parent(self):
        with self.assertRaisesRegex(five.Counterexample, "parent"):
            five.isomers("P0", ["OC1CCCC1"], {"isomers": ["C1CCC(O)C1"]})

    def test_reordering_does_not_establish_top_five_membership(self):
        lib = ["CC", "CCC", "CCO", "C", "CN", "CCF"]
        events = [[op, s, prop(s, key)] for s in lib for op, key in [("qed", "qed"), ("TPSA", "tpsa")]]
        control = {"qed": lib[4::-1], "tpsa": lib[1:]}
        self.assertEqual(five.ranking("P0", lib, lib[:5], events, control), [False, True])

    def test_cluster_membership_not_just_representatives(self):
        prev = {"rows": [{"value": ["CC", "O"]}], "l5_trace": {"events": [[["fit_predict", [0, 1, 0]]]]}}
        new = {
            "representatives": ["CC", "O"],
            "clusters": [{"member_indices": [0, 2]}, {"member_indices": [1]}],
        }
        rec = {"rows": [{"value": new}]}
        self.assertTrue(five.retained_groups(prev, rec))
        prev["l5_trace"]["events"][0][0][1] = [0, 1, 1]
        self.assertFalse(five.retained_groups(prev, rec))

    def test_geometry_requires_convergence_and_bounded_budget(self):
        v = {"mcs_smarts": "[#6]-[#6]", "generated_molecules": [{"smiles": "CCC", "converged": True}]}

        def check(n, status):
            return five.geometry([["CCO", "CCN"]], v, [["opt", "CCC", n, "MMFF94", [status], True]])

        self.assertTrue(check(200, 0))
        with self.assertRaises(ValueError):
            check(200, 1)
        with self.assertRaises(ValueError):
            check(201, 0)

    def test_unavailable_inputs_are_not_silent_negatives(self):
        self.assertIsNone(
            five.check_null(
                51,
                "P0",
                [["CC"] * 22],
                {"value": None, "cause": {"kind": "none"}},
                "isinstance(mol,Chem.Mol)",
                [],
            )
        )
        self.assertIsNone(five.examine(60, "P0", {"source": "P0", "unbound": True}, {}, ""))
