import unittest

from audit.v2.review_neighbors import check


class NeighborMaps(unittest.TestCase):
    def test_empty_is_possible(self):
        self.assertEqual(check(["CCN", "NCCN"], {"CCN": [], "NCCN": []}, 0.4)[0], [])
        with self.assertRaises(ValueError):
            check(["CCO", "CCCO"], {"CCO": [], "CCCO": []}, 0.4)

    def test_duplicates_and_sorting(self):
        inputs = ["CCO", "OCC", "CCCO", "CCCCO", "c1ccccc1"]
        got = {
            "CCO": [["CCCO", 5 / 9], ["CCCCO", 5 / 12]],
            "CCCO": [["CCCCO", 7 / 12], ["CCO", 5 / 9]],
            "CCCCO": [["CCCO", 7 / 12], ["CCO", 5 / 12]],
            "c1ccccc1": [],
        }
        self.assertEqual(len(check(inputs, got, 0.4)[0]), 3)
        got["CCO"].reverse()
        with self.assertRaises(ValueError):
            check(inputs, got, 0.4)
        got["CCO"] = [["CCO", 1], ["CCCO", 5 / 9]]
        with self.assertRaises(ValueError):
            check(inputs, got, 0.4)
