import unittest
from copy import deepcopy
from unittest.mock import patch

from audit.v2 import review_casework as cases
from audit.v2 import review_tpsa as tp


class ConditionalTPSA(unittest.TestCase):
    def setUp(self):
        self.src = "def level_function(s): return Descriptors.TPSA(mol)"
        self.args = [["c1ccncc1"], ["CCC"]]
        self.card = {"pending": False, "examples": [[a, None] for a in self.args]}
        self.rec = {
            "source": "P0",
            "rows": [{"value": 26.94}, {"value": 0.0}],
            "tpsa_control": {
                "source": tp.signature(self.src),
                "inputs": self.args,
                "index": 1,
                "control": "CC(=O)C",
                "value": 17.07,
                "original_calls": [["TPSA", "CCC", 0.0]],
                "control_calls": [["CalcTPSA", "CC(C)=O", 17.07]],
            },
        }

    def test_both_are_negative_and_source_bound(self):
        for q in tp.GROUPS:
            for stage in ("P0", "P1"):
                r = dict(self.rec, source=stage)
                result = tp.check(q, stage, self.args, r, self.src)
                self.assertEqual(result[0], "no")
                self.assertIn("17.07", result[1])
                self.assertIsNone(tp.check(q, stage, self.args, r, self.src + " "))
        self.assertIsNone(tp.check(12, "P0", self.args, self.rec, self.src))

    def test_ambiguous_or_explicit_no_match(self):
        for value in [None, False, {"matched": False, "tpsa": 0.0}, [0], "0"]:
            r = deepcopy(self.rec)
            r["rows"][1] = {"value": value}
            self.assertIsNone(tp.check(49, "P0", self.args, r, self.src))
        for update in [
            {"value": 0},
            {"original_calls": []},
            {"control_calls": []},
            {"control_calls": [["CalcTPSA", "CC=O", 17.07]]},
        ]:
            r = deepcopy(self.rec)
            r["tpsa_control"].update(update)
            self.assertIsNone(tp.check(49, "P0", self.args, r, self.src))

    def test_must_match_archived_outputs(self):
        job = ("id", "L4Q49", "P0", self.args, 1, self.rec, self.src)
        t = self.rec["tpsa_control"]
        rows = [
            {"value": 26.94},
            {"value": 0.0, "descriptor": t["original_calls"]},
            {"value": 17.07, "descriptor": t["control_calls"]},
        ]
        with patch.object(tp.base, "execute", return_value=rows):
            self.assertEqual(tp.replay(job)[2], t)
            rows[0]["value"] = 0
            self.assertIsNone(tp.replay(job))

    def test_screen_flag_only_for_verified_controls(self):
        out = cases.screen_cases(
            {"a": {"task": "L4Q49", "turn": "P0"}},
            {"a": "different"},
            {"L4Q49/P0": self.card},
            {"a": self.rec},
            lambda _: {"answer": self.src},
        )
        self.assertTrue(out["a"]["tpsa_verified"])
        self.assertEqual(out["a"]["choice"], "no")
