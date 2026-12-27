"""Ensure the second turn cannot constrain L4Q6 before it is presented."""

import unittest

from evaluate.v2.checks import judge
from evaluate.v2.conditional import allowed
from evaluate.v2.references import reference


class HydrogenationTests(unittest.TestCase):
    def test_amide_switches_branch_after_followup(self):
        args = ("CC(=O)Nc1ccccc1",)
        first = reference("L4Q6", args, "P0")
        later = reference("L4Q6", args, "P1")
        self.assertEqual(first, dict(matched=True, product="CC(O)Nc1ccccc1", molecular_weight=137.182))
        self.assertEqual(later, dict(matched=False, product=None))
        for stage, ref, wrong in [("P0", first, later), ("P1", later, first)]:
            self.assertEqual(judge("L4Q6", stage, args, ref, ref).state, "pass")
            self.assertEqual(judge("L4Q6", stage, args, wrong, ref).state, "fail")

    def test_accept_alternative_sites_only_when_in_scope(self):
        args = ("C=CC=O",)
        self.assertEqual(allowed(6, *args, "P0"), {"C=CCO", "CCC=O"})
        self.assertEqual(allowed(6, *args, "P1"), {"CCC=O"})
        for stage in ("P0", "P1"):
            ref = reference("L4Q6", args, stage)
            for smi in ("C=CCO", "CCC=O"):
                pred = dict(matched=True, product=smi, molecular_weight=58.08)
                ok = stage == "P0" or smi == "CCC=O"
                self.assertEqual(judge("L4Q6", stage, args, pred, ref).state, "pass" if ok else "fail")
                pred["molecular_weight"] = 56.064
                self.assertEqual(judge("L4Q6", stage, args, pred, ref).state, "fail")

    def test_bond_types(self):
        for smi in ("CCC", "CC#N", "c1ccccc1", "C1=CC=CC=C1"):
            self.assertFalse(allowed(6, smi, "P0"))
        self.assertEqual(allowed(6, "CC=N", "P0"), {"CCN"})
        self.assertEqual(allowed(6, "CC=[NH2+]", "P0"), {"CC[NH3+]"})
        self.assertFalse(allowed(6, "CC=N", "P1"))
        for stage in ("P0", "P1"):
            self.assertEqual(allowed(6, "C=CC", stage), {"CCC"})
        self.assertEqual(allowed(6, "F/C=C/F", "P0"), {"FCCF"})
