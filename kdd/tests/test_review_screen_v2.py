import unittest

from audit.v2 import review_equivalence as eq, review_sources as sources, review_screen as screen
from audit.v2 import review_shapes as shapes, review_outputs
from audit.v2.review_service import automatic_choice


class ScreenTests(unittest.TestCase):
    def test_extraction_check_abstains_on_wrapper_or_lost_entry(self):
        self.assertFalse(sources.unusable("", [("archive", "")]))
        self.assertTrue(sources.unusable("", [("receipt", "")]))
        self.assertFalse(sources.unusable("", [("receipt", "def level_function(x): return x")]))
        self.assertTrue(sources.possible_entry("code\ndef level_function(x):\n return x\n```"))
        self.assertFalse(
            sources.unusable(
                "broken", [("receipt", "broken"), ("receipt", "def level_function(x): return x")]
            )
        )
        self.assertFalse(sources.unusable("bad", [("receipt", "other")]))

    def test_structures_keep_stereo_and_counts(self):
        self.assertTrue(eq.paired("L3Q12", [], "OCC", ["CCO"]))
        self.assertFalse(eq.paired("L3Q12", [], "C[C@H](O)F", ["C[C@@H](O)F"]))
        self.assertFalse(eq.paired("L5Q18", [], ["CCO"], ["CCO", "OCC"]))
        self.assertFalse(eq.paired("L5Q18", [], ["CCO"], ["[13CH3]CO"]))
        self.assertFalse(eq.paired("L3Q22", [], [["CC", "O"]], [["CC"], ["O"]]))
        with self.assertRaises(ValueError):
            eq.canonical("CCO more text")

    def test_fields_and_order(self):
        self.assertTrue(
            eq.paired(
                "L3Q72",
                [],
                dict(validity=1, uniqueness=0.5, novelty=0.1234),
                dict(validity=1, uniqueness=0.5, novelty=0.12345),
            )
        )
        self.assertFalse(
            eq.paired(
                "L3Q72",
                [],
                dict(validity=True, uniqueness=0.5, novelty=0.1234),
                dict(validity=1, uniqueness=0.5, novelty=0.12345),
            )
        )
        ref = [dict(smiles="CCO", similarity=0.9), dict(smiles="CC", similarity=0.8)]
        self.assertTrue(eq.paired("L2Q66", [], [["OCC", 0.9], ["CC", 0.8]], ref))
        self.assertFalse(eq.paired("L2Q66", [], [["CC", 0.8], ["OCC", 0.9]], ref))
        self.assertFalse(eq.paired("L2Q67", [], [["OCC", [[2]]]], [dict(smiles="CCO", matches=[[2]])]))

    def test_partial_and_previous_not_admitted(self):
        card = dict(examples=[(["C=C"], ["CC"]), (["C=CC"], ["CCC"])], pending=False)
        for source, rows in (
            ("P0", ["CC", None]),
            ("P0", ["CC"]),
            ("P1", ["CC", "CCC"]),
            ("P0", ["CC", "CC"]),
        ):
            r = dict(source=source, rows=[dict(value=v) for v in rows])
            self.assertEqual(eq.equivalent("L3Q12", "P0", r, card), "")
        self.assertEqual(
            eq.equivalent(
                "L3Q12",
                "P0",
                dict(source="P0", rows=[dict(value="CC"), dict(value="CCC")], binding=dict(comparable=False)),
                card,
            ),
            "",
        )

    def test_caught_errors_need_consistent_input(self):
        card = dict(examples=[([], 1), ([], 3)], pending=False)

        def row(t):
            return dict(value=None, cause=dict(kind="caught", error=dict(type=t, message="bad", line=6)))

        def classify(r):
            return screen.null_rule("L1Q2", "P0", dict(source="P0", rows=r), card, "")

        self.assertEqual(classify([row("NameError")] * 2), "runtime")
        self.assertEqual(classify([row("NameError"), row("TypeError")]), "")
        self.assertEqual(classify([row("TypeError")] * 2), "")
        self.assertEqual(classify([dict(value=None), dict(value=None)]), "")
        self.assertEqual(classify([row("NameError"), dict(value=1)]), "")
        card["examples"][0] = ([], None)
        self.assertEqual(classify([row("NameError")] * 2), "")

    def test_standalone(self):
        self.assertEqual(eq.answer("L1Q30-1", "Yes", True), "yes")
        self.assertEqual(eq.answer("L1Q30-1", "No", True), "no")
        self.assertEqual(eq.answer("L1Q30-1", "No, then yes", False), "")
        self.assertEqual(eq.answer("L1Q30-1", "0", False), "")
        self.assertEqual(eq.answer("L1Q5-1", "1\nwrong", 1), "")
        self.assertEqual(eq.answer("L2Q9-1", "OCC", "CCO"), "yes")

    def test_manual_precedence(self):
        for answer in ("yes", "no"):
            proposal = dict(origin="different", choice=answer)
            self.assertEqual(automatic_choice({}, 0, "different", proposal), answer)
            self.assertEqual(automatic_choice({}, 0, "null", proposal), "")
            for record in [
                dict(choice="no"),
                dict(choice="yes"),
                dict(choice="hold"),
                dict(flag=1),
                dict(note="review"),
            ]:
                self.assertEqual(automatic_choice(record, 0, "different", proposal), "")

    def test_shape_conversion(self):
        src = "def level_function(sdf_path):return 1"
        self.assertEqual(shapes.plan("L4Q64", "P0", src, [("text",)]), "sdf")
        self.assertIsNone(shapes.plan("L4Q64", "P1", src, [("text",)]))
        self.assertEqual(shapes.convert((["CO"], {"a": "C", "b": "N"}), "patterns", 0), (["CO"], ["C", "N"]))
        self.assertEqual(
            shapes.convert(("scaffold", {2: ["B"], 1: ["A"]}), "groups", 0), ("scaffold", [["A"], ["B"]])
        )
        self.assertEqual(shapes.convert((["CC", "O"], "r"), "reactants", 0), ("CC.O", "r"))
        for shape in ["sdf", "conformer", "mols:0"]:
            args, w = shapes.prepare(shape, [("CC",)], review_outputs.WORKER)
            self.assertIn("sandbox_init", w)
            compile(w, "worker", "exec")
