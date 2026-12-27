"""Case checks use frozen inputs, anonymous observations and no reviewer labels."""

import unittest
from audit.v2 import review_casework as rules, review_binding as binding
from audit.v2.review_descriptor_trace import WORKER
from evaluate.v2.references import reference


def evidence(k, strings, values):
    card = dict(examples=[[[s], reference(k, (s,), "P0")] for s in strings], pending=False)
    rec = dict(
        source="P0",
        rows=[dict(value=v, **({"cause": {"kind": "none"}} if v is None else {})) for v in values],
    )
    return card, rec


class PerExampleTests(unittest.TestCase):
    def test_amine_and_amide(self):
        k = "L4Q16"
        strings = ["CCN", "NC(=O)C", "Nc1ccccc1", "CCC"]
        card, r = evidence(
            k, strings, [["CC[N+](=O)[O-]", 75.067], None, ["O=[N+]([O-])c1ccccc1", 123.111], None]
        )

        def verdict():
            return rules.propose(k, "P0", r, card, "Chem.MolFromSmiles(s)")

        self.assertEqual(verdict()[0], "yes")
        r["rows"][1] = {"value": ["CC(=O)[N+](=O)[O-]", 89.05]}
        self.assertEqual(verdict()[0], "no")
        self.assertIn("Example 2", verdict()[1])
        r["rows"][1] = {"value": ["CC(N)=O", 59.068]}
        self.assertEqual(verdict()[0], "no")
        r["rows"][1] = {"value": None, "cause": {"kind": "caught", "error": {"type": "RuntimeError"}}}
        self.assertIsNone(verdict())
        r["rows"][1] = {"value": None, "cause": {"kind": "none"}}
        r["rows"][2] = dict(r["rows"][1])
        self.assertEqual(verdict()[0], "no")
        r["binding"] = {"comparable": False}
        self.assertIsNone(verdict())

    def test_matching_formula_can_hide_untransformed_ketone(self):
        k = "L4Q37"
        card, r = evidence(k, ["CC(=O)C", "CCC"], ["C3H6O", None])

        def verdict():
            return rules.propose(k, "P0", r, card, "Chem.MolFromSmiles(s)")

        self.assertIsNone(verdict())
        r["descriptor_trace"] = [[["CalcMolFormula", "CC(C)=O", "C3H6O"]], []]
        self.assertEqual(verdict()[0], "no")
        r["descriptor_trace"][0][0][1] = "C=C(C)O"
        self.assertEqual(verdict()[0], "yes")
        compile(WORKER, "<isolation-worker>", "exec")

    def test_missing_hit_vs_empty_query(self):
        k = "L4Q75"
        card = dict(examples=[[["CO", ["CCO"]], {}], [["P", ["CCO"]], {}]], pending=False)
        r = dict(
            source="P0",
            rows=[
                dict(value=[["CCO", 46.069, -0.0014, 0.4068, rules.sa("CCO")]]),
                dict(value=None, cause=dict(kind="none")),
            ],
        )

        def verdict():
            return rules.propose(k, "P0", r, card, "")

        self.assertEqual(verdict()[0], "yes")
        r["rows"][1]["cause"] = dict(kind="caught", error=dict(type="RuntimeError"))
        self.assertIsNone(verdict())
        r["rows"][0] = dict(value=None, cause=dict(kind="none"))
        self.assertEqual(verdict()[0], "no")
        r["rows"][0]["cause"] = dict(kind="caught", error=dict(type="AttributeError"))
        self.assertIsNone(verdict())

    def test_activity_binding(self):
        a = [(["CCO", "CCN"], [1, 0])]
        src = "def level_function(data, test_size=0.2): return isinstance(data,pd.DataFrame)"
        plan = binding.adapt("L5Q55", "P0", src, a)
        self.assertTrue(plan.dataframe)
        self.assertEqual(plan.args, [({"smiles": ["CCO", "CCN"], "activity": [1, 0]},)])
        self.assertIn("pd.DataFrame(", plan.calls()[0]["text"])
        self.assertIsNone(binding.adapt("L5Q55", "P0", "def level_function(data,labels):return data", a))
        seed = binding.adapt(
            "L5Q58", "P0", "def level_function(smiles_list):return isinstance(smiles_list,list)", [("CCO",)]
        )
        self.assertEqual(seed.args, [(["CCO"],)])
        inputs = [(["CCO"], ["OCC"])]
        src = "def level_function(molecules,threshold=.7):return []"
        self.assertEqual(binding.adapt("L5Q10", "P0", src, inputs).args, [(["CCO"],)])
        self.assertIsNone(binding.adapt("L5Q10", "P1", src, inputs))
        self.assertIsNone(
            binding.adapt("L5Q10", "P0", "def level_function(molecules,candidate_pool):return []", inputs)
        )

    def test_unbound_missing_evidence_file_or_ambiguous_format_abstains(self):
        rows = [dict(value=None, cause=dict(kind="none")) for _ in range(2)]
        c = dict(pending=False, examples=[[[s], ["CCN"]] for s in ["CCO", "CO"]])
        for kwargs in (
            dict(unbound="missing"),
            dict(binding=dict(comparable=False)),
            dict(rows=rows[:1]),
            dict(rows=[dict(value=None)] * 2),
            dict(source="P1"),
        ):
            r = {**dict(rows=rows, source="P0"), **kwargs}
            self.assertIsNone(rules.propose("L5Q3", "P0", r, c, "MolFromSmiles(s)"))
        for k in ("L4Q63", "L5Q4", "L5Q48", "L5Q10"):
            self.assertIsNone(rules.propose(k, "P0", dict(rows=rows, source="P0"), c, "MolFromSmiles(s)"))

    def test_pareto_and_metric_ties(self):
        library = ["CO", "CCO", "CN", "CC(=O)O"]
        rules.frontier(library, ["CC(=O)O", "CCO"])
        with self.assertRaises(ValueError):
            rules.frontier(library, ["CCO"])
        with self.assertRaises(ValueError):
            rules.frontier(library, [["CCO", 10, 1], ["CC(=O)O", 0.09, 37.3]])
        rules.lipinski(
            "CCO",
            dict(
                MW=46.069,
                LogP=-0.0014,
                HBD=1,
                HBA=1,
                MW_pass=True,
                LogP_pass=True,
                HBD_pass=True,
                HBA_pass=True,
            ),
        )
        with self.assertRaises(ValueError):
            rules.lipinski(
                "CCO",
                dict(
                    MW=46.069,
                    LogP=-0.0014,
                    HBD=1,
                    HBA=1,
                    MW_pass=False,
                    LogP_pass=True,
                    HBD_pass=True,
                    HBA_pass=True,
                ),
            )

    def test_generation_requires_count_and_real_growth(self):
        k = "L5Q3"
        c = dict(pending=False, examples=[[[s], {}] for s in ["c1ccccc1", "C1CCCCC1"]])
        r = dict(source="P0", rows=[dict(value=["Cc1ccccc1"]), dict(value=["CC1CCCCC1"])])
        self.assertEqual(rules.propose(k, "P0", r, c, "")[0], "no")
        r["rows"][1]["media"] = [dict(png="image")]
        self.assertIsNone(rules.propose(k, "P0", r, c, ""))

    def test_trajectory_check(self):
        r = dict(descriptor_trace=[[["TPSA", "CCO", 20.23], ["TPSA", "OCC(O)O", 60.69]]])
        args = [["CCO"]]
        self.assertEqual(rules.iterative(54, "P0", args, [["OCC(O)O", 1]], "random", r)[0], "yes")
        with self.assertRaises(ValueError):
            rules.iterative(54, "P0", args, [["OCC(O)O", 2]], "random", r)
