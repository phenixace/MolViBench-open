import unittest

from paired_qa import compare, correct
from reproduce import read


class ChemistryComparisonTests(unittest.TestCase):
    def test_published_counts(self):
        rows = [{k: str(v) for k, v in row.items()} for row in compare()]
        self.assertEqual(rows, read("results/qa_comparison.csv"))

    def test_counts_and_booleans(self):
        q = {"task_id": "L1Q25", "example_answer": 1}
        self.assertFalse(correct(q, True))
        self.assertFalse(correct(q, None))
        self.assertTrue(correct(q, 1))

    def test_equivalent_structures_and_multiplicity(self):
        q = {"task_id": "L5Q18", "example_answer": ["CCN", "CCN"]}
        self.assertTrue(correct(q, ["NCC", "CCN"]))
        self.assertFalse(correct(q, ["CCN"]))
        self.assertFalse(correct(q, ["CCN", "CCC"]))
        self.assertFalse(correct(q, []))

    def test_screening_outputs(self):
        q = {"task_id": "L5Q14", "args": [["CCO", "C" * 40]], "example_answer": ["CCO"]}
        self.assertTrue(correct(q, [{"smiles": "OCC", "mw": 46.069}]))
        self.assertTrue(correct(q, [True, False]))
        self.assertFalse(correct(q, [False, True]))
        self.assertFalse(correct(q, [True]))
