import unittest
import hashlib

from audit.v2 import review_brics as b
from evaluate.v2.references import reference


class PairwiseBRICS(unittest.TestCase):
    def test_independent_answer_and_identity_shortcut(self):
        self.assertEqual(b.enumerate_products(b.A), {"COc1ccccc1": (1, 2), "CCOC": (1, 3)})
        for stage in ("P0", "P1", "P2"):
            for f, t in list(b.base.cases(b.KEY, 42, stage)) + b.probes(stage):
                result = reference(b.KEY, (f, t), stage)
                self.assertEqual(b.rank(f, t)[0][0], result if stage == "P0" else result["value"])
        for f, t in b.probes("P0"):
            self.assertNotIn(t, b.enumerate_products(tuple(f) * 2))
            self.assertLess(b.rank(f, t)[0][1], 1.0)

    def test_distinct_records_does_not_mean_distinct_structures(self):
        (_, t), (f, _) = b.probes("P2")[-2:]
        self.assertNotIn(t, b.enumerate_products(b.A))
        self.assertEqual(b.enumerate_products(tuple(f))[t], (2, 4))
        self.assertNotIn("CCCOCCC", b.enumerate_products(b.B * 2))

    def test_return_target_and_self_pair_fail(self):
        src = "from rdkit.Chem import BRICS\nfp = FG.GetMorganGenerator(radius=2)\nBRICS.BRICSBuild(pair)\nDataStructs.TanimotoSimilarity(fp,fp)"
        for stage in ("P0", "P2"):
            args = b.probes(stage)
            rows = [dict(value=b.rank(f, t)[0][0]) for f, t in args]
            rec = dict(
                rows=[dict(value=t) for f, t in b.base.cases(b.KEY, 42, stage)],
                brics=dict(inputs=args, outputs=rows, code_sha256=hashlib.sha256(src.encode()).hexdigest()),
            )
            self.assertEqual(b.verify(stage, rec, src, src)[0], "yes")
            j = 0 if stage == "P0" else 4
            rows[j]["value"] = args[j][1]
            self.assertEqual(b.verify(stage, rec, src, src)[0], "no")
            with self.assertRaises(ValueError):
                b.verify(stage, rec, src + " # changed", src)
