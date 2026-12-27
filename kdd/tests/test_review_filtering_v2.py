"""Blind screening checks for selection tables and open first-turn thresholds."""

import unittest
from collections import Counter

from audit.v2.review_filtering import selected
from audit.v2.review_stress import assess


def check(q, src, lib, values, extra, control):
    data = {"added": [[extra]], "rows": [{"value": values}, {"value": control}]}
    return assess(f"L5Q{q}", "P0", src, data, [[lib]])


class ScreeningTests(unittest.TestCase):
    def test_selection_flags(self):
        long_chain = "C" * 40
        lib = ["CCO", long_chain, "OCC"]
        value = [["CCO", True], [long_chain, False], ["OCC", True]]
        self.assertEqual(selected(lib, value), Counter({"CCO": 2}))
        self.assertEqual(check(11, "", lib, value, ["CC"], [["CC", True]])[0], "yes")
        self.assertEqual(check(14, "", lib, [True, False, True], ["CC"], [True])[0], "yes")
        with self.assertRaises(ValueError):
            selected(lib, [True, False])
        with self.assertRaises(ValueError):
            selected(lib, value[:-1])

    def test_wrong_flag_cannot_fall_back_to_matching_rows(self):
        self.assertIsNone(check(11, "", ["CCO"], [["CCO", False]], ["CC"], [["CC", True]]))
        self.assertIsNone(check(11, "", ["CCO"], [["CCO", True]], ["CC"], [["CC", False]]))
        self.assertIsNone(check(11, "", ["C" * 13], [["C" * 13, True]], ["CC"], [["CC", True]]))
        self.assertEqual(check(11, "", ["CCO"], [], ["CC"], [])[0], "no")

    def test_opposite_pains_flags(self):
        row = {"smiles": "CCO", "is_pains": False, "keep": True}
        self.assertEqual(selected(["CCO"], [row]), Counter({"CCO": 1}))
        with self.assertRaises(ValueError):
            selected(["CCO"], [dict(row, is_pains=True)])

    def test_parse_only_rejection_requires_observations(self):
        src = """def level_function(lib):
    out=[]
    for item in lib:
        m=Chem.MolFromSmiles(item)
        if m is not None:out.append(m)
    return out"""
        self.assertEqual(check(19, src, ["CCO"], ["CCO"], ["CCCC"], ["CCCC"])[0], "no")
        self.assertIsNone(check(19, src, ["CCO"], ["CCO"], ["CCCC"], []))
        self.assertIsNone(check(19, "", ["CCO"], ["CCO"], ["CCCC"], ["CCCC"]))

    def test_p0_uses_declared_filter(self):
        src = """def keep(m):
    return (D.MolWt(m)<=450 and D.MolLogP(m)<=5 and D.NumHDonors(m)<=3
            and D.NumHAcceptors(m)<=7 and D.TPSA(m)<=90)"""
        lib = ["CCO", "C" * 40]
        self.assertEqual(check(19, src, lib, ["CCO"], ["CO"], ["CO"])[0], "yes")
        self.assertIsNone(check(19, src, lib, ["CCO"], ["CO"], []))
        self.assertIsNone(
            check(19, src, lib, [{"smiles": "CCO", "mw": 99, "pass_cns": True}], ["CO"], ["CO"])
        )

    def test_explicit_all_flags(self):
        src = """def keep(m):
    a=D.MolWt(m)<=450
    b=D.MolLogP(m)<=5
    c=D.NumHDonors(m)<=3
    d=D.NumHAcceptors(m)<=7
    e=D.TPSA(m)<=90
    return all([a,b,c,d,e])"""
        self.assertEqual(check(19, src, ["CCO", "C" * 40], [True, False], ["CO"], [True])[0], "yes")
