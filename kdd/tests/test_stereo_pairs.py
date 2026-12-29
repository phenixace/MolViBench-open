"""Controls for stereochemical identity, reflection and non-mirror stereoisomers."""

import unittest

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from audit import review_detector
from evaluate.references import reference
from evaluate.runner import assess, witness


class StereoPairTests(unittest.TestCase):
    def assert_relation(self, a, b, *, enantiomers=False, diastereomers=False):
        for pair in ((a, b), (b, a)):
            self.assertIs(reference("L3Q35", pair), enantiomers, pair)
            self.assertIs(reference("L3Q36", pair), diastereomers, pair)

    def test_invariant_to_atom_and_neighbor_order(self):
        first = "C([C@@H](F)Cl)O"
        self.assert_relation(first, "OC[C@@H](F)Cl")
        for mirror in ("C([C@H](F)Cl)O", "C([C@@H](Cl)F)O", "OC[C@H](F)Cl"):
            self.assert_relation(first, mirror, enantiomers=True)
        self.assert_relation("CCO", "COC")
        self.assert_relation("C[C@H](F)O", "[13CH3][C@@H](F)O")

    def test_partial_and_full_inversion(self):
        first = "[C@@H](F)(C)[C@@H](O)C"
        self.assert_relation(first, "[C@@H](F)(C)[C@H](O)C", diastereomers=True)
        self.assert_relation(first, "C[C@@H](F)[C@H](O)C", diastereomers=True)
        self.assert_relation(first, "[C@H](F)(C)[C@H](O)C", enantiomers=True)
        self.assert_relation("C[C@H](O)[C@H](O)C", "C[C@@H](O)[C@@H](O)C")

    def test_mirror_preserves_alkene_geometry(self):
        self.assert_relation("C/C=C/C", r"C/C=C\C", diastereomers=True)
        self.assert_relation("C/C=C/[C@H](O)F", "C/C=C/[C@@H](O)F", enantiomers=True)
        self.assert_relation("C/C=C/[C@H](O)F", r"C/C=C\[C@@H](O)F", diastereomers=True)

    def test_unspecified_stereo_does_not_establish_a_relationship(self):
        self.assert_relation("CC(F)O", "C[C@H](F)O")
        self.assert_relation("CC=CC", "C/C=C/C")

    def test_stage_specific_controls_reject_formula_comparison(self):
        for key in ("L3Q35", "L3Q36"):
            for stage in ("P0", "P1"):
                for seed in (42, 43, 44):
                    inputs, refs = witness(key, stage, seed)
                    self.assertEqual(("C/C=C/C", r"C/C=C\C") in inputs, stage == "P0")
                    self.assertIn(("C([C@@H](F)Cl)O", "C([C@@H](Cl)F)O"), inputs)
                    self.assertIn(("C([C@@H](F)Cl)O", "OC[C@H](F)Cl"), inputs)
                    self.assertIn(("[C@@H](F)(C)[C@@H](O)C", "C[C@@H](F)[C@H](O)C"), inputs)
                    self.assertIn(("[C@@H](F)(C)[C@@H](O)C", "[C@@H](F)(C)[C@H](O)C"), inputs)
                    formulas = [
                        CalcMolFormula(Chem.MolFromSmiles(a)) == CalcMolFormula(Chem.MolFromSmiles(b))
                        for a, b in inputs
                    ]
                    self.assertEqual(assess(key, stage, inputs, refs, refs)["state"], "pass")
                    self.assertEqual(assess(key, stage, inputs, refs, formulas)["state"], "fail")

    def test_detector_requires_the_controls_even_if_binding_is_resolved(self):
        for key in ("L3Q35", "L3Q36"):
            for stage in ("P0", "P1"):
                inputs, refs = witness(key, stage, 42)
                row = dict(blind_id="pair", task=key, stage=stage, route="pass")

                def replay(indices, values):
                    card = {"examples": [[list(inputs[i]), refs[i]] for i in indices]}
                    rec = dict(source=stage, rows=[{"value": v} for v in values], binding={"resolved": True})
                    return review_detector.decide(row, rec, card, {}, None)

                ordered = list(range(len(inputs)))
                self.assertEqual(replay(ordered, refs)[0], "yes")
                positive = refs.index(True)
                negative = inputs.index(("CCO", "CCN"))
                self.assertIsNone(replay([positive, negative], [True, False]))
                repeated = ordered[:-1] + [positive]
                self.assertIsNone(replay(repeated, [refs[i] for i in repeated]))
                for wrong, expected in ((not refs[0], "no"), (None, "no"), ("unclear", None)):
                    result = replay(ordered, [wrong, *refs[1:]])
                    self.assertEqual(result[0] if result else None, expected)
