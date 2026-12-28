"""Synthetic programs and chemical controls for conformer evidence."""
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from audit.review_detector import decide
from evaluate.catalog import cases
from evaluate.checks import judge, primitive
from evaluate.conformer_evidence import encode_mol
from evaluate.references import reference
from evaluate.runner import run_case

SOURCE = """from rdkit import Chem
from rdkit.Chem import AllChem
def level_function(s):
    mol = Chem.AddHs(Chem.MolFromSmiles(s))
    AllChem.EmbedMolecule(mol, randomSeed=42)
    return mol
"""


def run(code, task, s):
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "test_program.py"
        path.write_text(code)
        return run_case(path, task, (s,), 20, 42)


def verify(k, s, output, stage="P0"):
    return judge(k, stage, (s,), output, reference(k, (s,), stage)).state


class GeometryEvidence(unittest.TestCase):
    def test_mol_round_trip_and_missing_conformer(self):
        s = "CC(C)(C)C"
        embedded = run(SOURCE, "L2Q19", s)
        empty = run(SOURCE.replace("AllChem.EmbedMolecule(mol, randomSeed=42)", "pass"), "L2Q19", s)
        self.assertEqual(embedded["smiles"], empty["smiles"])
        self.assertNotEqual(primitive(embedded), primitive(empty))
        recovered = json.loads(json.dumps(primitive(embedded)))
        self.assertEqual(verify("L2Q19", s, recovered), "pass")
        self.assertEqual(verify("L2Q19", s, empty), "fail")
        self.assertNotEqual(verify("L2Q19", s, recovered, "P1"), "pass")
        self.assertEqual(verify("L2Q19", s, dict(mol=recovered, explicit_hydrogens=True), "P1"), "pass")

    def test_renumbering_stereochemistry_and_identity(self):
        s = "N[C@](F)(Cl)C"
        m = Chem.AddHs(Chem.MolFromSmiles(s))
        self.assertEqual(AllChem.EmbedMolecule(m, randomSeed=7), 0)
        flipped = m.GetConformer().GetPositions()
        flipped[:, 0] *= -1
        self.assertEqual(verify("L2Q19", s, {"xyz": flipped}), "fail")
        m = Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))
        self.assertEqual(verify("L2Q19", s, encode_mol(m)), "pass")
        self.assertEqual(verify("L2Q19", "O[C@](F)(Cl)C", encode_mol(m)), "fail")
        m.GetConformer().Set3D(False)
        self.assertEqual(verify("L2Q19", s, m), "fail")

    def test_rotated_2d_and_legitimate_planar_geometry(self):
        s = "CC(C)(C)C"
        self.assertIn((s,), cases("L2Q19", 42, "P0"))
        m = Chem.MolFromSmiles(s)
        AllChem.Compute2DCoords(m)
        x = m.GetConformer().GetPositions()
        x[:, [0, 2]] = x[:, [0, 2]] @ np.array([[0.8, 0.6], [-0.6, 0.8]])
        self.assertGreater(np.ptp(x[:, 2]), 0.1)
        self.assertEqual(verify("L2Q19", s, dict(xyz=x)), "fail")
        benzene = Chem.MolFromSmiles("c1ccccc1")
        AllChem.Compute2DCoords(benzene)
        benzene.GetConformer().Set3D(True)
        self.assertEqual(verify("L2Q19", "c1ccccc1", benzene), "pass")

    def test_replay_uses_returned_geometry(self):
        inputs = [("CC(C)(C)C",), ("CCO",)]
        refs = [reference("L2Q19", args) for args in inputs]
        card = dict(examples=list(zip(inputs, refs)), pending=False)
        row = dict(blind_id="test", stage="P0", task="L2Q19", route="different")
        rec = dict(source="P0", rows=[dict(value=r) for r in refs])
        self.assertEqual(decide(row, rec, card, dict(answer=""), None)[0], "yes")
        rec["rows"][0]["value"] = encode_mol(Chem.MolFromSmiles(inputs[0][0]))
        self.assertEqual(decide(row, rec, card, dict(answer=""), None)[0], "no")

    def test_sampling_and_retention_are_distinct(self):
        s = "CCO"
        code = SOURCE.replace("return mol", "return dict(xyz=[mol.GetConformer().GetPositions()[:3]], kept=[0])")
        one = run(code, "L2Q24", s)
        many = reference("L2Q24", (s,))
        self.assertGreater(len(many["xyz"]), 1)
        self.assertEqual(many["kept"], [0])
        for stage in ("P0", "P1", "P2"):
            self.assertEqual(verify("L2Q24", s, one, stage), "fail")
            self.assertEqual(verify("L2Q24", s, many, stage), "pass")
            self.assertNotEqual(verify("L2Q24", s, one["output"], stage), "pass")

    def test_followups_do_not_redefine_initial_rmsd(self):
        s = "CCO"
        m = Chem.AddHs(Chem.MolFromSmiles(s))
        AllChem.EmbedMultipleConfs(m, numConfs=10, randomSeed=42)
        xyz = [c.GetPositions() for c in m.GetConformers()]
        sample = dict(xyz=xyz, kept=[0, 1])
        self.assertEqual(verify("L2Q24", s, sample), "pass")
        self.assertEqual(verify("L2Q24", s, sample, "P1"), "fail")
        sample["kept"] = [1]
        self.assertEqual(verify("L2Q24", s, sample, "P1"), "pass")
        self.assertEqual(verify("L2Q24", s, sample, "P2"), "fail")
        sample["kept"] = [0, 0]
        self.assertEqual(verify("L2Q24", s, sample), "fail")
        self.assertEqual(verify("L2Q24", s, dict(xyz=xyz*6, kept=[0]), "P1"), "fail")
