import unittest

from audit.review_binding import adapt
from audit.review_detector import replay
from evaluate.interfaces import convert_inputs, resolve


class TaskInputs(unittest.TestCase):
    def test_fixed_and_variable_ring(self):
        args = [("c1ccccc1",), ("c1ccccc1", "F"), ("c1ccccc1", "Cl")]
        for key in ("L2Q9", "L2Q10", "L2Q11"):
            plan = resolve(key, "P0", "def level_function(substituent='C'): pass", args)
            self.assertEqual(plan.args, [(), ("F",), ("Cl",)])
            self.assertIsNone(resolve(key, "P0", "def level_function(smiles, substituent='C'): pass", args))
            self.assertIsNone(resolve(key, "P0", "def level_function(substituent='C'): pass", [("CC",)]))
            named = "def level_function(substituent='methyl'):\n return {'methyl':'C','chloro':'Cl','fluoro':'F'}[substituent]"
            self.assertEqual(resolve(key, "P0", named, args).args, [(), ("fluoro",), ("chloro",)])

    def test_types(self):
        mol = "def level_function(mol): return QED.qed(mol)"
        self.assertEqual(resolve("L1Q27", "P0", mol, [("OCC",)]).conversion, "mol")
        self.assertIsNone(resolve("L1Q27", "P0", mol.replace("qed(mol)", "qed(Chem.MolFromSmiles(mol))"), [("OCC",)]))
        self.assertEqual(convert_inputs(("CCO",), "mol")[0].GetNumAtoms(), 3)
        fp = "def level_function(fp1, fp2): return (fp1 ^ fp2).GetNumBits()"
        plan = adapt("L2Q6", "P0", fp, [("OCC", "CCO")])
        x, y = convert_inputs(plan.args[0], plan.conversion)
        self.assertEqual((x.GetNumBits(), (x ^ y).GetNumOnBits()), (2048, 0))
        self.assertIn("ExplicitBitVect", plan.calls()[0]["types"])
        a = ("CC", [[1, 2, 3], [4, 0, 0]], [[1, 2, 4], [4, 0, 0]])
        fn = "def level_function(m, a, b): return isinstance(a, np.ndarray)"
        self.assertEqual(convert_inputs(a, resolve("L2Q25", "P0", fn, [a]).conversion)[1].tolist(), a[1])

    def test_roles_and_alerts(self):
        a = [(["Cc1ccccc1"], "c1ccccc1")]
        self.assertEqual(resolve("L2Q56", "P0", "def level_function(scaffold, molecules): pass", a).args, [a[0][::-1]])
        self.assertIsNone(resolve("L2Q56", "P0", "def level_function(molecules, scaffold): pass", a))
        code = "def level_function(molecules, smarts_list): return [isinstance(m, Chem.Mol) for m in molecules]"
        rows = [(["CO", "CCN", "CCN"], {"oxygen": "[#8]"})]
        plan = adapt("L5Q18", "P0", code, rows)
        mols, alerts = convert_inputs(plan.args[0], plan.conversion)
        self.assertEqual((len(mols), alerts), (3, ["[#8]"]))
        self.assertEqual(rows[0][1], {"oxygen": "[#8]"})
        self.assertIn("list[Mol]", plan.calls()[0]["types"])

    def test_turns_and_optional_library(self):
        rows = [("Aromatic ring", "a1aaaaa1")]
        code = "def level_function(pharmacophore, library=None): return Chem.MolFromSmarts(pharmacophore)"
        self.assertEqual(resolve("L5Q48", "P0", code, rows).args, [("a1aaaaa1",)])
        self.assertIsNone(resolve("L5Q48", "P1", code, rows))
        self.assertIsNone(resolve("L5Q48", "P0", code.replace("=None", ""), rows))
        code = "def level_function(p): return p['name'], p['pattern']"
        self.assertEqual(resolve("L5Q48", "P1", code, rows).args, [({"name":"Aromatic ring", "pattern":"a1aaaaa1"},)])
        self.assertIsNone(resolve("L5Q64", "P0", "def level_function(smiles): pass", [([[0,1]],)]))

    def test_controls_do_not_supply_an_answer(self):
        fn = "def level_function(xs, reference_matrix): pass"
        xs = ["CC", "CC"]
        self.assertEqual(resolve("L2Q50", "P2", fn, [(xs,)]).args[0], (xs, [[1,0],[0,1]]))
        self.assertIsNone(resolve("L2Q50", "P1", fn, [(xs,)]))
        table = {"MW":[0, 400], "LogP":[-1,4]}
        fn = "def level_function(lib, query, rule_table): return ['descriptor','operator','threshold']"
        plan = resolve("L5Q59", "P2", fn, [(["CC"], "CC", table)])
        self.assertEqual([(r["operator"], r["threshold"]) for r in plan.args[0][2]],
                         [(">=",0),("<=",400),(">=",-1),("<=",4)])
        self.assertIsNone(resolve("L5Q59", "P0", fn, [(["CC"], "CC", table)]))

    def test_replay_rescores_the_actual_calls(self):
        row = dict(blind_id="fixture", task="L1Q12", stage="P0", route="null")
        record = dict(source="P0", binding={"resolved":True}, rows=[{"value":"CCO","matches":True}])
        card = dict(pending=False, examples=[(["OCC"], "CCO")])
        self.assertEqual(replay(row, record, card, {"answer":""}, None)[0], "yes")
        record["source"] = "P1"
        self.assertIsNone(replay(row, record, card, {"answer":""}, None))
