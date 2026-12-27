"""Regression cases for the blind L5 checks. No live deck or submitted code needed."""

import unittest

from audit.v2 import review_analogues as analogue
from audit.v2 import review_diversity as diversity
from audit.v2 import review_l5 as five
from audit.v2 import review_stress as stress
from audit.v2.review_assist import candidate_table, prop


class Analogues(unittest.TestCase):
    src = "substituents = [('phenyl', 'c1ccccc1')]"
    parent = "Oc1ccccc1"
    product = "Oc1ccccc1-c1ccccc1"

    def check_edit(self, s, **extra):
        row = {"smiles": s, "logp_after": prop(s, "logp"), **extra}
        h = {
            "parent_smiles": self.parent,
            "parent_logp": prop(self.parent, "logp"),
            "scaffold": "c1ccccc1",
            "derivatives": [row],
        }
        return analogue.retained(22, self.src, [(self.parent,)], [{"value": h}])

    def test_ring_extension(self):
        self.assertEqual(self.check_edit(self.product, site_atom_idx=2, substituent="phenyl")[0], "yes")
        self.assertEqual(self.check_edit(self.product)[0], "yes")
        self.assertEqual(self.check_edit("c1ccccc1-c1ccccc1", added_group="c1ccccc1")[0], "yes")
        self.assertIsNone(self.check_edit("c1ccccc1-c1ccccc1"))
        self.assertIsNone(self.check_edit(self.product, site_atom_idx=3, substituent="phenyl"))
        self.assertIsNone(self.check_edit(self.product, site_atom_idx=2, substituent="phenyl", logp_after=12))
        self.assertIsNone(self.check_edit(self.product + ".C"))

    def test_scaffold_extension_does_not_transfer_to_followup(self):
        h = {
            "parent_smiles": self.parent,
            "parent_logp": prop(self.parent, "logp"),
            "derivative_smiles": self.product,
            "derivative_logp": prop(self.product, "logp"),
        }
        with self.assertRaises(ValueError):
            five.optim(22, "P1", (self.parent,), h)

    def test_score_vs_returned_structure(self):
        inputs = [("C[C@H](F)c1ccccc1",), ("C[C@@H](O)c1ccncc1",)]
        rows = [
            {"value": {"parent_smiles": p, "parent_sa_score": round(prop(p, "sa"), 3)}} for (p,) in inputs
        ]
        self.assertIsNone(analogue.reported_sa(inputs, rows))
        for row in rows:
            row["value"]["derivatives"] = [{"smiles": "C[C@H](C)c1ccccc1", "sa_score_after": 1.52692}]
        self.assertEqual(analogue.reported_sa(inputs, rows)[0], "no")
        for row in rows:
            row["value"]["parent_sa_score"] = 2.5
            row["value"].pop("derivatives")
        self.assertEqual(analogue.reported_sa(inputs, rows)[0], "no")
        self.assertIsNone(analogue.reported_sa(inputs[:1], rows[:1]))

    def test_radical_is_marked_separately(self):
        value = {
            "derivatives": [{"smiles": "c1ccccc1"}, {"smiles": "C[CH]c1ccccc1"}],
            "best_derivative_smiles": "c1ccccc1",
        }
        table = candidate_table(28, "P0", ("C[C@H](F)c1ccccc1",), value, (2048, False), "")
        self.assertIn("First choice", table["rows"][0][-1])
        self.assertIn("Radical", table["rows"][1][-1])
        self.assertEqual(table["marked"], [1])


class Screening(unittest.TestCase):
    def test_tie_break_is_distinct_from_print_only(self):
        lib = ["C" * i for i in range(1, 11)]
        ranked = sorted(lib, key=lambda s: -prop(s, "qed"))[:5]
        events = [[op, s, prop(s, key)] for s in lib for op, key in [("qed", "qed"), ("TPSA", "tpsa")]]
        controls = {
            "qed": [s for s in lib if s not in ranked],
            "tpsa": ranked,
            "tie0": lib[::2],
            "tie1": lib[1::2],
        }
        self.assertEqual(five.ranking("P0", lib, ranked, events, controls), [True, True, True])
        controls["tie1"] = controls["tie0"]
        self.assertEqual(five.ranking("P0", lib, ranked, events, controls), [True, False])

    def test_record_multiplicity(self):
        args = (["CCO", "OCC"] * 3,)
        self.assertTrue(stress.five(35, "P0", args, [["CCO", 1.98026]] * 5, ""))
        with self.assertRaises(five.Counterexample):
            ref = [{"smiles": s, "SA": 1.98026} for s in args[0][:5]]
            stress.five(35, "P0", args, [["CCO", 1.98026]], "", reference=ref)

    def test_greedy_selection_checks_metadata_and_exclusions(self):
        src = """def level_function(molecules,radius=2,n_bits=2048):
            gen=rdFingerprintGenerator.GetMorganGenerator(radius=int(radius),fpSize=int(n_bits))
            return DataStructs.BulkTanimotoSimilarity(a,b)"""
        lib = ["CCCCCCC", "CCCCCCCC", "CCO", "CCCO", "C" * 40]
        keep = [lib[0], lib[2]]
        value = {
            "selected_smiles": keep,
            "selected_indices": [0, 2],
            "n_input": 5,
            "n_selected": 2,
            "n_lipinski_pass": 4,
            "similarity_threshold": 0.4,
            "properties": [
                dict({k: prop(s, k) for k in ("mw", "logp", "hbd", "hba")}, violations=0) for s in keep
            ],
        }
        rows = [{"value": value}]
        self.assertEqual(diversity.verify(src, [(lib,)], rows)[0], "yes")
        self.assertIsNone(diversity.verify(src.replace("radius=2", "radius=3"), [(lib,)], rows))
        value["selected_indices"] = [0, 3]
        self.assertIsNone(diversity.verify(src, [(lib,)], rows))

    def test_other_lipinski_members(self):
        src = """def level_function(lib):
            fp=Chem.RDKFingerprint(mol)
            return DataStructs.TanimotoSimilarity(fp,fp)"""
        inputs = [(["CCO", "OCC", "C" * 40],), (["CCO", "c1ccccc1"],)]
        rows = [{"value": []}, {"value": ["CCO", "c1ccccc1"]}]
        self.assertEqual(diversity.verify(src, inputs, rows)[0], "yes")
        rows[0]["value"] = ["CCO"]
        self.assertIsNone(diversity.verify(src, inputs, rows))
