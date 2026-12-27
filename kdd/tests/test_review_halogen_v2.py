"""Synthetic screening controls, independent of any reviewer or live deck."""

import unittest

from audit.v2 import review_halogen as h


class HalogenTests(unittest.TestCase):
    inputs = (("c1ccccc1",), ("CCO",), ("Ic1cc(I)cc(Br)c1",))
    source = (
        "D.BertzCT(m); RD.CalcFractionCSP3(m); RD.CalcNumBridgeheadAtoms(m); Chem.FindMolChiralCenters(m)"
    )
    sa_src = "sascorer.calculateScore(m)"

    def panels(self, stage="P0"):
        result = []
        for (s,) in self.inputs:
            products = []
            for x, sites in h.substitutions(s).items():
                mw = h.mass(x, False)
                hal, site = min(sites)
                item = {"smiles": x, "halogen": hal, "molecular_weight": round(mw, 3)}
                if stage == "P0":
                    if mw >= 450:
                        continue
                    item.update(site_atom_index=site, synthetic_complexity=round(h.weighted(x), 3))
                else:
                    item.update(
                        substitution_sites=sorted(j for _, j in sites),
                        passes_screen=mw < 450,
                        sa_score=h.prop(x, "sa") if mw < 450 else None,
                    )
                products.append(item)
            key = "derivatives" if stage == "P0" else "distinct_products"
            result.append({"value": {key: products}})
        return result

    def test_weighted(self):
        self.assertEqual(round(h.weighted("c1ccccc1"), 3), 1.213)
        self.assertEqual(round(h.weighted("Fc1ccccc1"), 3), 1.465)
        self.assertEqual(round(h.weighted("Ic1ccccc1"), 3), 1.465)
        self.assertNotEqual(h.prop("Fc1ccccc1", "sa"), h.prop("Ic1ccccc1", "sa"))
        p = self.panels()
        self.assertEqual([len(r["value"]["derivatives"]) for r in p], [4, 8, 4])
        self.assertEqual(h.verify("P0", self.source, self.inputs, p)[0], "yes")
        self.assertIsNone(h.verify("P0", "# " + self.source, self.inputs, p))
        self.assertIsNone(h.verify("P1", self.source, self.inputs, p))
        self.assertIn("Contrib SA comparison", h.display("P0", self.source, p, self.inputs)[0]["columns"])

    def test_bad_product_evidence(self):
        for k, v in [
            ("site_atom_index", 2),
            ("halogen", "Xe"),
            ("synthetic_complexity", 8.0),
            ("molecular_weight", 420),
            ("complexity_method", "SA Score"),
            ("complexity_components", {}),
        ]:
            with self.subTest(field=k):
                p = self.panels()
                p[1]["value"]["derivatives"][0][k] = v
                self.assertIsNone(h.verify("P0", self.source, self.inputs, p))
        p = self.panels()
        p[-1]["value"]["derivatives"].pop()
        self.assertIsNone(h.verify("P0", self.source, self.inputs, p))

    def test_followup_needs_complete_set(self):
        p = self.panels("P1")
        self.assertEqual(h.verify("P1", self.sa_src, self.inputs, p)[0], "yes")
        for r in p:
            all_rows = r["value"]["distinct_products"]
            r["value"] = {
                "distinct_products": len(all_rows),
                "survivors": [x for x in all_rows if x["passes_screen"]],
            }
        self.assertEqual(h.verify("P1", self.sa_src, self.inputs, p)[0], "no")

    def test_bad_sa_not_accepted(self):
        p = self.panels("P1")
        p[0]["value"]["distinct_products"][0]["sa_score"] = 1.465
        self.assertIsNone(h.verify("P1", self.sa_src, self.inputs, p))

    def test_empty_means_no_eligible_products_only_with_trace(self):
        parent = "C" * 34
        rows = self.panels() + [{"value": None}]
        args = self.inputs + ((parent,),)
        self.assertIsNone(h.verify("P0", self.source, args, rows))
        product = next(iter(h.substitutions(parent)))
        rows[-1]["descriptor"] = [["MolWt", product, h.prop(product, "mw")]]
        self.assertEqual(h.verify("P0", self.source, args, rows)[0], "yes")
        rows[-1]["cause"] = {"kind": "expression", "earlier": [{"type": "AttributeError"}]}
        self.assertFalse(h.empty_return(rows[-1]))
