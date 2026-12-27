import unittest

from audit.v2 import review_sa as sa


class SubstitutionRanking(unittest.TestCase):
    def test_worker_and_site_conventions(self):
        compile(sa.WORKER, "<isolation>", "exec")
        self.assertEqual(sa.enumerate_sa("CCO", "aromatic", sa.P1_GROUPS), set())
        self.assertEqual(sa.enumerate_sa("CCO", "all", ("C",)), {"CCCO", "CC(C)O", "CCOC"})
        self.assertEqual(sa.enumerate_sa("CCO", "carbon", ("C",)), {"CCCO", "CC(C)O"})
        self.assertEqual(sa.enumerate_sa("c1ccccc1", "all", ("C",)), {"Cc1ccccc1"})
        self.assertEqual(sa.scope("P1", ""), ("aromatic", sa.P1_GROUPS, False))

    def test_tie_at_cutoff(self):
        pool = sa.enumerate_sa("c1ccccc1", "aromatic", sa.P1_GROUPS)
        tied = [{"smiles": s, "sa_score": 1.0} for s in sorted(pool) if sa.standard(s) == 1]
        self.assertEqual(len(tied), 4)
        self.assertTrue(sa.tied_equivalent(tied[:3], tied[1:]))
        self.assertTrue(sa.check_rank(pool, tied[:3]))
        self.assertTrue(sa.check_rank(pool, tied[1:]))
        for bad in ([tied[0]] * 3, tied[:2] + [{"smiles": "Oc1ccccc1", "sa_score": 1}]):
            self.assertFalse(sa.check_rank(pool, bad))
            self.assertFalse(sa.tied_equivalent(tied[:3], bad))

    def test_missing_methoxy(self):
        scheme = sa.scope("P0", "substituents={'CH3':'[CH3]', 'OCH3':'[OCH3]'}")
        out = [[s, round(sa.standard(s), 4)] for s in ["CCc1ccccc1", "Cc1ccc(C)cc1", "Cc1ccccc1C"]]
        events = {s: {} for s in sa.enumerate_sa("Cc1ccccc1", "all", ("[CH3]",))}
        table, ok, errors, missing, omitted = sa.compare("Cc1ccccc1", out, events, scheme)
        self.assertFalse(ok)
        self.assertFalse(errors)
        self.assertIn("COc1ccc(C)cc1", omitted)
        self.assertIn("COc1ccc(C)cc1", missing)
        self.assertIn("failed to parse", table["note"])

    def test_complete_calls_and_unrounded_order(self):
        pool = sa.enumerate_sa("CCO", "all", ("C",))
        events = {}
        for s in pool:
            mw, logp, hbd, hba = sa.properties(s)
            events[s] = {
                "MolWt": mw,
                "MolLogP": logp,
                "NumHDonors": hbd,
                "NumHAcceptors": hba,
                "calculateScore": sa.standard(s),
            }
        self.assertTrue(sa.recorded_correct(events, pool))
        self.assertFalse(sa.recorded_correct({}, pool))
        events["CCCO"]["calculateScore"] = 1.0
        self.assertFalse(sa.recorded_correct(events, pool))
        out = [[s, round(sa.standard(s), 3)] for s in sorted(pool, key=sa.standard)]
        self.assertTrue(sa.check_rank(pool, out))
        self.assertFalse(sa.check_rank(pool, list(reversed(out))))
        out[1][1] += 0.002
        self.assertFalse(sa.check_rank(pool, out))
