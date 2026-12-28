"""Offline review checks. No submissions, progress store or API required."""

import unittest
from unittest.mock import patch

from audit import review_constraints as checks, review_sources, review_hydrogenation
from audit.review_service import automatic_choice


class ConstraintTests(unittest.TestCase):
    def setUp(self):
        self.parent = "CC(=O)Nc1ccc(OCCOc2ccccc2)cc1"
        self.derivative = "O=C(Cl)Nc1ccc(OCCOc2ccccc2)cc1"
        self.inputs = [[[self.parent]]]
        self.src = (
            "fp=AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)\nTanimotoSimilarity(fp, other)"
        )
        self.card = dict(pending=False, examples=[(self.inputs[0], None)] * 2)
        self.rec = dict(source="P0", rows=[dict(value=[self.derivative]) for _ in range(2)])

    def test_focus_all_witnesses_and_threshold(self):
        self.assertEqual(checks.propose("L5Q1", "P0", self.rec, self.card, self.src)[0], "yes")
        for invalid in (
            [],
            [self.parent],
            [self.derivative] * 2,
            [self.derivative, "C"],
            ["C.C"],
            ["[CH3]"],
            [dict(smiles=self.derivative, similarity=0)],
        ):
            with self.assertRaises(ValueError):
                checks.focus(self.inputs, [invalid], 2048, False)
        with patch.object(checks.DataStructs, "BulkTanimotoSimilarity", return_value=[0.7]):
            with self.assertRaises(ValueError):
                checks.focus(self.inputs, [[self.derivative]], 2048, False)

    def test_incomplete_or_old_run_and_unsupported_fingerprint(self):
        for replacement in (
            dict(source="P1"),
            dict(unbound=True),
            dict(binding=dict(comparable=False)),
            dict(rows=self.rec["rows"][:1]),
            dict(rows=[dict(value=None)] * 2),
            dict(rows=[dict(value=[self.derivative], cause=dict(error="exception"))] * 2),
        ):
            self.assertIsNone(checks.propose("L5Q1", "P0", {**self.rec, **replacement}, self.card, self.src))
        self.assertIsNone(checks.propose("L5Q1", "P1", self.rec, self.card, self.src))
        self.assertIsNone(
            checks.propose("L5Q1", "P0", self.rec, self.card, self.src.replace("mol, 2", "mol, 3"))
        )

    def test_negatives_and_explicit_false(self):
        inputs = [["CC#C"], ["CCC"], ["CCCCCC"]]
        card = dict(pending=False, examples=[(v, None) for v in inputs])
        rec = dict(
            source="P0",
            rows=[
                dict(value=dict(product="CC=C", molecular_weight=42.081)),
                dict(value=None, cause=dict(kind="none")),
                dict(value=dict(matched=False, product=None)),
            ],
        )

        def check():
            return checks.propose("L4Q18", "P0", rec, card, "")

        self.assertEqual(check()[0], "yes")
        rec["rows"][0]["value"]["molecular_weight"] = 40
        self.assertIsNone(check())
        rec["rows"][1:] = [dict(value=44.097), dict(value=86.178)]
        self.assertEqual(check()[0], "no")
        rec["rows"][2]["value"] = dict(matched=False, molecular_weight=86.178)
        self.assertIsNone(check())
        self.assertIsNone(checks.bare_property(36, [["c1ccncc1"], ["CCC"], ["CC"]], [1, 0, 0]))
        self.assertEqual(review_hydrogenation.compare(dict(value=44.097), "CCC", dict(matched=False))[0], "noop")

    def test_zero_is_not_necessarily_a_descriptor(self):
        args = [["CC=O"], ["CCC"], ["CC=CC"]]
        card = dict(pending=False, examples=[(v, None) for v in args])
        rec = dict(
            source="P0",
            rows=[dict(value=v) for v in [37.3, 0.0, 0.0]],
            snapshots=[[], [["mol", "Mol · 3 atoms · CCC"]], [["mol", "Mol · 4 atoms · CC=CC"]]],
        )
        src = "def level_function(mol):\n    tpsa = rdMolDescriptors.CalcTPSA(mol)\n    return float(tpsa)"
        self.assertEqual(checks.propose("L4Q26", "P0", rec, card, src)[0], "no")
        for guard in ("if no_hit: return 0", "if no_hit: tpsa = 0"):
            altered = src.replace("return float", guard + "\n    return float")
            self.assertIsNone(checks.propose("L4Q26", "P0", rec, card, altered))
        rec["snapshots"][1] = []
        self.assertIsNone(checks.propose("L4Q26", "P0", rec, card, src))

    def test_side_chain_orientation_and_scores(self):
        examples = [
            (
                ["CCOc1ccccc1", "CCc1ccncc1"],
                dict(rows=[dict(product="CCc1ccccc1"), dict(product="CCOc1ccncc1")]),
            )
        ]
        good = ["CCc1ccccc1", "CCOc1ccncc1", 0.4090909091, 0.4583333333]
        self.assertTrue(checks.side_chains(examples, [good], self.src))
        for altered in ([good[0], "OCCc1ccncc1", *good[2:]], good[:2] + good[2:][::-1]):
            with self.assertRaises(ValueError):
                checks.side_chains(examples, [altered], self.src)

    def test_fragment_provenance_and_diversity(self):
        args = ["c1ccccc1[*:1]", ["[*:1]F", "[*:1]O"]]
        row = dict(smiles="Fc1ccccc1", fragment_used="[*:1]F", fragment_id=0)
        self.assertTrue(checks.five(6, args, [row], None))
        self.assertTrue(checks.five(6, args, [["Fc1ccccc1"], [0]], None))
        with self.assertRaises(ValueError):
            checks.five(6, args, [["Fc1ccccc1"], [1]], None)
        with self.assertRaises(ValueError):
            checks.five(6, args, [{**row, "fragment_id": 1}], None)
        self.assertTrue(checks.five(36, [["CCC", "CC"]], [1, 0], None))
        with self.assertRaises(ValueError):
            checks.five(36, [["CCC", "CC"]], [1, 1], None)
        with self.assertRaises(ValueError):
            checks.five(
                36,
                [["CC", "CC", "CCC", "O", "CCN", "CN", "CCO", "CCCC", "N", "Cl", "CO"]],
                list(range(10)),
                None,
            )

    def test_syntax_and_overrides(self):
        code = "from rdkit.Chem importfingerprint\ndef level_function(x): return x"
        fenced = chr(96) * 3 + "python\n" + code + "\n" + chr(96) * 3
        self.assertTrue(review_sources.confirmed_syntax(code, [("receipt", fenced)]))
        for sources in (
            None,
            [("archive", fenced)],
            [("receipt", fenced[:-3])],
            [("receipt", fenced + fenced)],
        ):
            self.assertFalse(review_sources.confirmed_syntax(code, sources))
        decision = dict(origin="no_reference", rule="constraints", choice="yes")
        self.assertEqual(automatic_choice({}, 0, "no_reference", decision), "yes")
        for state in (dict(choice="no"), dict(choice="hold"), dict(note="note"), dict(flag=True)):
            self.assertEqual(automatic_choice(state, 0, "no_reference", decision), "")
