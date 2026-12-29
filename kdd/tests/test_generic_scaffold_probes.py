"""Behavioral checks for the P0 scaffold convention and balanced two-family controls."""

from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from rdkit import Chem
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
from rdkit.Chem.Scaffolds.MurckoScaffold import GetScaffoldForMol, MakeScaffoldGeneric

from audit.review_choices import signature
from audit.review_detector import decide
from evaluate.runner import assess, evaluate, witness
from evaluate.scaffold_controls import generic_probes, single_generic_family


def fitted(args, *, leak=False):
    """Construct fit/predict evidence with exact held-out predictions."""
    library, targets = args
    molecules = [Chem.MolFromSmiles(s) for s in library]
    family = [Chem.MolToSmiles(MakeScaffoldGeneric(GetScaffoldForMol(m))) for m in molecules]
    if len(set(family)) == 1 and not leak:
        return dict(args=args, events=[], value=None)
    if leak:
        test = [0, 1]
    else:
        held_out = max(set(family), key=lambda g: (family.count(g), g))
        test = [i for i, g in enumerate(family) if g == held_out]
    train = [i for i in range(len(library)) if i not in test]
    fp = GetMorganGenerator(radius=2, fpSize=2048)

    def event(kind, indices):
        bits = [list(fp.GetFingerprint(molecules[i]).GetOnBits()) for i in indices]
        return [kind, "RandomForestRegressor", [len(bits), 2048], bits, [targets[i] for i in indices], 0]

    return dict(args=args, events=[event("fit", train), event("predict", test)],
                value=dict(r2=1.0, rmse=0.0))


class GenericScaffolds(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs, cls.refs = witness("L5Q63", "P0", 42)
        cls.original = [fitted(a) for a in cls.inputs]
        cls.probes = [fitted(a) for a in generic_probes()]

    def check(self, probes, original=None):
        rows = original or self.original
        return assess("L5Q63", "P0", self.inputs, self.refs, [r["value"] for r in rows],
                      fit_events=[r["events"] for r in rows], generic_controls=probes)["state"]

    def test_both_orders_are_needed(self):
        self.assertTrue(single_generic_family(self.inputs[-1][0]))
        self.assertFalse(single_generic_family(generic_probes()[0][0]))
        self.assertEqual(self.check(self.probes), "pass")
        for data in (None, self.probes[:1], self.probes * 2, [self.probes[0]] * 2):
            self.assertEqual(self.check(data), "unverified")

    def test_two_families_require_a_result(self):
        probes = deepcopy(self.probes)
        probes[0].update(value=None, events=[])
        self.assertEqual(self.check(probes), "fail")
        # An execution or collection problem is distinct from a normal null return.
        probes[0]["error"] = "lost trace"
        self.assertEqual(self.check(probes), "unverified")

    def test_leakage_or_inaccurate_scores_do_not_pass(self):
        self.assertEqual(self.check(self.probes, self.original[:-1] + [fitted(self.inputs[-1], leak=True)]),
                         "fail")
        self.assertEqual(self.check([fitted(generic_probes()[0], leak=True), self.probes[1]]), "fail")
        bad = deepcopy(self.probes)
        bad[1]["value"]["rmse"] = 1.0
        self.assertEqual(self.check(bad), "unverified")
        self.assertEqual(self.check(self.probes, self.original[:2] + [self.original[-1]] * 3), "fail")

    def test_archived_replay_uses_bound_evidence(self):
        source = "def level_function(strings, y): pass"
        record = dict(source="P0", rows=[{"value": r["value"]} for r in self.original],
                      l5_trace=dict(signature=signature(source), events=[r["events"] for r in self.original],
                                    generic_controls=self.probes))
        row = dict(blind_id="probe", task="L5Q63", stage="P0", route="different")
        card = dict(examples=list(zip(self.inputs, self.refs)))
        self.assertEqual(decide(row, record, card, dict(answer=source), None)[0], "yes")
        self.assertIsNone(decide(row, record, card, dict(answer=source + " "), None))

    def test_live_evaluator_collects_extra_calls_for_an_empty_result(self):
        def simulated(file, key, args, timeout, seed, **kwargs):
            r = fitted(args)
            return {"_mvb_scaffold_trace": True, "events": r["events"], "value": r["value"]}

        evidence = []
        with TemporaryDirectory() as tmp, patch("evaluate.runner.run_case", side_effect=simulated) as run:
            src = Path(tmp, "P0", "level5", "temp63.py")
            src.parent.mkdir(parents=True)
            src.write_text("def level_function(strings, y): pass")
            results = evaluate(tmp, "P0", ["L5Q63"], 42, 2, evidence=evidence, run_id="probe")
            self.assertEqual(run.call_count, len(self.inputs) + 2)
            self.assertEqual(len(evidence[0]["generic_controls"]), 2)
            self.assertEqual(results["tasks"][0]["state"], "pass")
