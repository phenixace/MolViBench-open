import unittest
from rdkit import rdBase

from audit.v2 import review_random as replay, review_random_checks as checks


class RandomReviewTests(unittest.TestCase):
    def setUp(self):
        self.block = rdBase.BlockLogs()

    def test_common_inputs(self):
        self.assertEqual(len(replay.TASKS), 19)
        self.assertEqual(replay.inputs("L2Q35", "P0"), ([()], 1))
        args, count = replay.inputs("L2Q39", "P0")
        self.assertEqual((len(args), count), (10, 4))
        self.assertIn(("CC(C)CO",), args[count:])
        self.assertNotIn("L3Q71", replay.TASKS)

    def test_seed_binding(self):
        arg = replay.seed_arg
        self.assertEqual(arg("def level_function(s,*,seed=None): pass", 1), "seed")
        self.assertEqual(arg("def level_function(seed): pass", 1), "")
        self.assertEqual(arg("def level_function(s,random_seed=99): pass", 1), "random_seed")
        self.assertEqual(arg("def level_function(s,seed=None,/): pass", 1), "")
        with self.assertRaises(ValueError):
            replay.seeded_worker("unknown")
        for name in ("", "seed","random_seed"):
            src = replay.seeded_worker(name, 5)
            self.assertIn("seed=(i+5)%60",src)
            self.assertIn("np.random.seed(seed)",src)
            compile(src, "<test>", "exec")

    def test_replay_only_explicit_supplemental_params(self):
        src = "def level_function(mol, num_bonds_to_perturb, max_bond_order): pass"
        self.assertEqual(replay.supplemental_params("L3Q41", "P0", src),
                         {"num_bonds_to_perturb":1, "max_bond_order":3})
        self.assertEqual(replay.supplemental_params("L3Q41", "P1", src), {})
        self.assertEqual(replay.supplemental_params("L3Q41", "P0",
                         "def level_function(mol, max_radius): pass"), {})
        worker = replay.seeded_worker("seed",trace=True)
        self.assertIn("traced(func,args",worker)
        self.assertIn("seed=seed",worker)
        compile(worker,"<test>","exec")

    def test_swap_witnesses(self):
        self.assertEqual(set(checks.witnesses("L2Q39","P0","CCO")), {"COC"})
        self.assertEqual(checks.witnesses("L2Q39","P1","CCC"), {})
        self.assertEqual(self.read("L2Q39","CCO","OCC"),"same")
        self.assertEqual(self.read("L2Q39","CCO","COC"),"verified")
        self.assertEqual(self.read("L2Q39","CCO","CNC"),"other")
        self.assertEqual(self.read("L2Q39","CC(C)O","CO(C)C"),"invalid")
        self.assertEqual(self.read("L2Q39","CCC","No valid swap","P1"),"signal")
        self.assertEqual(self.read("L2Q39","CCC",None,"P1"),"empty")

    @staticmethod
    def read(k,s,v,stage="P0"):
        return checks.classify(k,stage,s,dict(value=v))[0]

    def test_no_confusion_between_empty_and_invalid(self):
        for v in (None, "", [], {}):
            self.assertEqual(self.read("L2Q37","C",v),"empty")
        for v in (False, 0):
            self.assertEqual(self.read("L2Q37","C",v),"unknown")
        self.assertEqual(checks.classify("L2Q37","P0","C",dict(error="fail"))[0],"error")
        self.assertFalse(checks.no_site("L3Q43","P0","CCC"))
        self.assertTrue(checks.no_site("L3Q43","P2","CCC"))
        self.assertFalse(checks.no_site("L3Q43","P0","C1CCC1"))

    def test_turn_scope(self):
        self.assertEqual(self.read("L3Q43","CCC","C1CC1"),"verified")
        self.assertEqual(self.read("L3Q43","CCC",{"product":"C1CC1","sites":[2,0]},"P1"),"verified")
        self.assertEqual(self.read("L3Q43","CCC",{"product":"C1CC1","sites":[1,2]},"P1"),"site")
        self.assertEqual(self.read("L3Q43","CCC","C1CC1","P2"),"other")
        self.assertNotIn("CCC", checks.witnesses("L3Q43","P0","C.CC"))
        self.assertEqual(self.read("L2Q15","CCO","CCOF"),"verified")
        self.assertEqual(self.read("L2Q15","CCO",["CCOF",2],"P1"),"other")
        self.assertEqual(self.read("L2Q15","CCO",["FCCO",0],"P1"),"verified")
        self.assertEqual(self.read("L2Q15","CCO",["FCCO",1],"P1"),"site")
        self.assertEqual(self.read("L2Q43","CCO","CCOBr"),"verified")
        self.assertEqual(self.read("L2Q43","CCO","CCF"),"other")
        self.assertEqual(self.read("L2Q37","CCC","C.C"),"verified")
        self.assertEqual(self.read("L2Q37","CCC","C.C","P1"),"other")
        self.assertEqual(self.read("L3Q41","CCC","C#CC"),"verified")
        self.assertEqual(self.read("L3Q41","CCC","C#CC","P1"),"other")
        self.assertEqual(self.read("L3Q43","C1CCC1","CCCC","P2"),"verified")
        self.assertEqual(self.read("L2Q38","CCc1ccccc1","c1ccccc1"),"verified")

    def test_generation_and_spelling(self):
        self.assertEqual(self.read("L2Q35",None,"CCO"),"verified")
        self.assertEqual(self.read("L2Q35",None,"CCO","P1"),"mismatch")
        self.assertEqual(self.read("L2Q44","CCO",["CCO","OCC"]),"verified")
        self.assertEqual(self.read("L2Q44","CCO",["CCO","CCO"]),"mismatch")
        self.assertEqual(self.read("L2Q44","C",dict(smiles=["C"], attempts=101),"P1"),"mismatch")
        self.assertEqual(self.read("L2Q44","C[C@H](F)Cl",["C[C@H](F)Cl","C[C@@H](F)Cl"]),"mismatch")
        self.assertEqual(self.read("L4Q54","CCO",["CCO",1]),"outside")
        self.assertEqual(self.read("L4Q56","CCO","CCO","P1"),"same")

    def test_summary_and_recheck(self):
        job=dict(k="L2Q39",stage="P0",args=[("CCO",),("CCC",),("CC(C)CO",)],n=2,arg="")
        rows=[dict(value=x) for x in ("CCO","COC","CCC","CCC","CCC(C)O","CC(C)CO")]
        d=checks.summarize(job,rows,2)
        self.assertEqual(d["counts"],{"same":4,"verified":2})
        self.assertTrue(replay.review_signal(d["signal"],"no"))
        self.assertFalse(replay.review_signal(d["signal"],"yes"))
        self.assertTrue(d["cases"][1]["no_site"])
        self.assertTrue(d["cases"][2]["probe"])
        rows[-1] = dict(value=None)
        self.assertEqual(checks.summarize(job,rows,2)["signal"],"swap_rejected")
        rows[-1] = dict(value="CO(C)C")
        self.assertEqual(checks.summarize(job,rows,2)["signal"],"counterexample")
        with self.assertRaises(ValueError):
            checks.summarize(job,rows[:-1],2)

    def test_counts_do_not_double_count_hetero(self):
        job=dict(k="L2Q43",stage="P0",args=[("CCO",)],n=1,arg="seed")
        rows=[dict(value=x) for x in ("OCCCl","CCOBr","CCOBr")]
        d=checks.summarize(job,rows,3)
        self.assertEqual(d["counts"],{"verified":3})
        self.assertEqual(d["cases"][0]["sites"],{"carbon":1,"hetero":2})
        self.assertEqual(d["cases"][0]["distinct"],2)
        self.assertEqual(d["cases"][0]["examples"]["hetero"],[1,"CCOBr"])
