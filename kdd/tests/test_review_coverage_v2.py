"""Test the direction of coverage and the distinction between screening and generation."""

import unittest

from audit.v2 import review_coverage as coverage
from audit.v2.review_assist import candidate_table, diagnostic_key, sim


class CoverageTests(unittest.TestCase):
    src = """def level_function(actives, similarity_threshold=0.3):
        f=AllChem.GetMorganFingerprintAsBitVect(m, 2, nBits=2048)
        return DataStructs.TanimotoSimilarity(f,f)"""

    def test_active_axis_and_final_library(self):
        lib = ["CCO", "c1ccccc1"]
        v = {"candidates": lib, "library": ["CCCO", "CCN"], "coverage": 0.5, "similarity_threshold": 0.3}
        facts = coverage.coverage("P0", lib, v, self.src)
        self.assertEqual(facts["counts"], [2, 0])
        self.assertEqual(facts["actual"], 0.5)
        self.assertNotIn("verified", facts)

    def test_verify_all_rows(self):
        lib = ["CCO", "c1ccccc1"]
        ps = ["CCCO", "CCN"]
        hi = max(sim("CCO", p, (2048, False)) for p in ps)
        v = {
            "actives": lib,
            "library": ps,
            "n_selected": 2,
            "n_actives": 2,
            "coverage": 0.5,
            "similarity_threshold": 0.3,
            "covered_actives": 1,
            "uncovered_actives": [lib[1]],
            "internal_diversity": 1 - sim(*ps, (2048, False)),
            "mean_max_similarity": hi / 2,
            "per_active": {
                lib[0]: {"max_similarity": hi, "n_similar": 2, "covered": True},
                lib[1]: {"max_similarity": 0, "n_similar": 0, "covered": False},
            },
            "scaffold_coverage": 0.5,
            "n_scaffolds": 1,
            "novelty": 1,
        }
        rows = [{"value": v}, {"value": v}]
        self.assertEqual(coverage.verify([(lib,)] * 2, rows, self.src)[0], "yes")
        v["per_active"][lib[1]]["n_similar"] = 1
        self.assertIsNone(coverage.verify([(lib,)] * 2, rows, self.src))

    def test_no_self_coverage(self):
        v = {"library": ["OCC", "CCN"], "coverage": 1.0}
        self.assertIn("Only the original actives", coverage.summary("P0", ["CCO", "CCN"], v, self.src))

    def test_query_in_library_is_valid(self):
        for q, args in [(59, [["CCO", "CCCO"], "CCO"]), (61, ["CCO", ["CCO", "CCCO"]])]:
            table = candidate_table(q, "P0", args, ["OCC", "CCN"], (2048, False), "")
            self.assertEqual(table["marked"], [1])
            self.assertIn("Query found in library", table["rows"][0][-1])
            self.assertIn("Absent from library", table["rows"][1][-1])

    def test_diagnostic_is_bound_to_outputs(self):
        self.assertNotEqual(
            diagnostic_key("L5Q63", "P0", "code", [], [1]), diagnostic_key("L5Q63", "P0", "code", [], [2])
        )
