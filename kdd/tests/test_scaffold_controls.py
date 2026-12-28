"""Mutation tests for the QSAR split contract and replay of recorded fitting evidence."""
import inspect
import unittest
from copy import deepcopy

from audit import review_detector
from audit.review_choices import signature
from evaluate.catalog import cases
from evaluate.scaffold_controls import (
    check_split, extra_cases, has_controls, instrument, unpack_result, verify_trace,
)


GOOD = b"""from __future__ import annotations
import numpy as np
from sklearn.model_selection import GroupShuffleSplit, train_test_split
from sklearn.ensemble import RandomForestRegressor, RandomForestClassifier
from sklearn.metrics import r2_score, mean_squared_error
from rdkit import Chem
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

def level_function(smiles, activities, seed=np.int64(42)):
    fg = GetMorganGenerator(radius=2, fpSize=2048)
    X = np.stack([fg.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)) for s in smiles])
    y = np.asarray(activities)
    groups = [MurckoScaffoldSmiles(smiles=s) for s in smiles]
    train, test = next(GroupShuffleSplit(n_splits=1, test_size=.2, random_state=int(seed)).split(X,y,groups))
    model = RandomForestRegressor(n_estimators=3, n_jobs=1, random_state=int(seed))
    model.fit(X[train], y[train])
    pred = model.predict(X[test])
    return dict(train_indices=train.tolist(),test_indices=test.tolist(),
                predictions=pred.tolist(),r2=r2_score(y[test],pred),
                rmse=mean_squared_error(y[test],pred)**.5)
"""
RANDOM = GOOD.replace(
    b'next(GroupShuffleSplit(n_splits=1, test_size=.2, random_state=int(seed)).split(X,y,groups))',
    b'train_test_split(np.arange(len(y)), test_size=.2, random_state=42)',
)
CLASSIFIER = GOOD.replace(b"RandomForestRegressor(n_", b"RandomForestClassifier(n_").split(
    b"    return dict("
)[0] + b"""
    return dict(train=train.tolist(),test=test.tolist(),truth=y[test].tolist(),
                predicted=pred.tolist(),accuracy=float(np.mean(y[test]==pred)))
"""
PAIR = GOOD.split(b"    return dict(")[0] + b"""
    return r2_score(y[test],pred), mean_squared_error(y[test],pred)**.5
"""


def run(source, inputs):
    # Execute only the fixed synthetic programs in this file.
    ns = {}
    exec(instrument(source), ns)
    fn = ns["level_function"]
    assert "seed" in inspect.signature(fn).parameters
    return [unpack_result(fn(*args, seed=42)) for args in inputs]


def replay(source, inputs, outputs):
    src = source.decode()
    row = dict(blind_id="scaffold_probe", task="L5Q63", stage="P0", route="different")
    card = dict(pending=False, examples=[(args, None) for args in inputs])
    rec = dict(source="P0", rows=[dict(value=v) for v, _ in outputs],
               l5_trace=dict(signature=signature(src), events=[e for _, e in outputs]))
    return review_detector.decide(row, rec, card, dict(answer=src), None)


class ScaffoldControls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.controls = extra_cases("L5Q63", "P0")
        cls.inputs = cases("L5Q63", 42, "P0")[:2] + cls.controls
        cls.good = run(GOOD, cls.inputs)
        cls.random = run(RANDOM, cls.inputs)

    def test_missing_prediction_with_one_generic_family_abstains(self):
        from evaluate.checks import judge
        one = (["c1ccccc1", "c1ccncc1"], [1.0, 2.0])
        two = (["c1ccccc1", "c1ccco1"], [1.0, 2.0])
        self.assertEqual(judge("L5Q63", "P0", one, None, {}).state, "unverified")
        self.assertEqual(judge("L5Q63", "P0", two, None, {}).state, "fail")

    def test_controls_keep_labels_and_force_new_group_positions(self):
        x, y = self.controls[0]
        u, v = self.controls[1]
        self.assertEqual(dict(zip(x, y)), dict(zip(u, v)))
        self.assertNotEqual(x, u)
        self.assertTrue(has_controls("L5Q63", "P1", self.controls))
        self.assertFalse(has_controls("L5Q63", "P1", self.controls[:2]))
        self.assertFalse(has_controls("L5Q63", "P1", [self.controls[0]] * 2))
        self.assertTrue(extra_cases("L5Q55", "P2"))
        self.assertFalse(extra_cases("L5Q55", "P1"))
        self.assertFalse(extra_cases("L5Q54", "P0"))
        tr, te = list(range(6, 30)), list(range(6))
        self.assertIsNone(check_split("L5Q63", "P0", self.controls[0], tr, te))
        self.assertIn("Murcko", check_split("L5Q63", "P0", self.controls[1], tr, te))
        small = self.controls[2]
        self.assertEqual(len(small[0]), 10)
        self.assertIsNone(check_split("L5Q63", "P0", small, list(range(0, 10, 2)), list(range(1, 10, 2))))
        self.assertIn("Murcko", check_split("L5Q63", "P0", small, list(range(2, 10)), [0, 1]))

    def test_seed42_random_split_can_look_valid_on_both_small_inputs(self):
        for a, (v, e) in zip(self.inputs[:2], self.random[:2]):
            self.assertEqual(verify_trace("L5Q63", "P0", a, v, e)[0], "pass")
        self.assertIsNone(replay(RANDOM, self.inputs[:2], self.random[:2]))
        verdict = replay(RANDOM, self.inputs, self.random)
        self.assertEqual(verdict[0], "no")
        self.assertIn("Murcko", verdict[1])

    def test_two_valid_partitions_and_metric_checks(self):
        self.assertEqual(replay(GOOD, self.inputs, self.good)[0], "yes")
        for a, (v, e) in zip(self.inputs, self.good):
            self.assertEqual(verify_trace("L5Q63", "P1", a, v, e)[0], "pass")
        a, (v, e) = self.inputs[-1], self.good[-1]
        self.assertNotEqual(verify_trace("L5Q63", "P0", a, dict(v, r2=v["r2"]+1), e)[0], "pass")
        self.assertNotEqual(verify_trace("L5Q63", "P1", a, v, [])[0], "pass")
        swapped = deepcopy(e)
        swapped[1][5] += 1
        self.assertNotEqual(verify_trace("L5Q63", "P1", a, v, swapped)[0], "pass")
        bad = dict(v, predictions=[-1.0] * len(v["predictions"]))
        self.assertEqual(verify_trace("L5Q63", "P1", a, bad, e)[0], "fail")
        missing = deepcopy(self.good)
        missing[-1] = (v, [])
        self.assertIsNone(replay(GOOD, self.inputs, missing))

    def test_large_scaffold_does_not_allow_rowwise_fallback(self):
        fallback = GOOD.replace(
            b"    model = RandomForestRegressor",
            b"    if len(test) > len(y) * .3:\n        train, test = np.arange(2,len(y)), np.arange(2)\n"
            b"    model = RandomForestRegressor",
        )
        rows = run(fallback, self.inputs)
        for a, (v, e) in zip(self.inputs[:-1], rows[:-1]):
            self.assertEqual(verify_trace("L5Q63", "P0", a, v, e)[0], "pass")
        self.assertEqual(replay(fallback, self.inputs, rows)[0], "no")

    def test_train_predictions_and_indexed_test_records(self):
        with_train = GOOD.replace(b"    pred =", b"    model.predict(X[train])\n    pred =")
        a = self.controls[-1]
        v, e = run(with_train, [a])[0]
        train = v.pop("train_indices")
        test = v.pop("test_indices")
        values = v.pop("predictions")
        v.update(train_original_indices=train, test_original_indices=test)
        for reported in (values, dict(zip(map(str, test), values)),
                         [{"original_index": i, "prediction": z} for i, z in zip(test, values)][::-1]):
            v["per_test_predictions"] = reported
            self.assertEqual(verify_trace("L5Q63", "P1", a, v, e)[0], "pass")
            self.assertEqual(verify_trace("L5Q63", "P1", a, v, [e[0], e[2], e[1]])[0], "pass")
        for wrong in (e[2], e[1][:5] + [999]):
            self.assertNotEqual(verify_trace("L5Q63", "P1", a, v, [e[0], wrong, e[2]])[0], "pass")
        v["per_test_predictions"][0]["prediction"] += 1
        self.assertEqual(verify_trace("L5Q63", "P1", a, v, e)[0], "fail")

    def test_classification_holdout_checks(self):
        ctrl = extra_cases("L5Q55", "P2")
        for args, (v, e) in zip(ctrl, run(CLASSIFIER, ctrl)):
            self.assertEqual(verify_trace("L5Q55", "P2", args, v, e)[0], "pass")
            changed = dict(v, truth=[1 - x for x in v["truth"]])
            self.assertEqual(verify_trace("L5Q55", "P2", args, changed, e)[0], "fail")
        self.assertIn("20%", check_split("L5Q55", "P2", ctrl[0], list(range(12, 30)), list(range(12))))
        larger = CLASSIFIER.replace(b"test_size=.2", b"test_size=.4")
        a = ctrl[0]
        v, e = run(larger, [a])[0]
        self.assertEqual(verify_trace("L5Q55", "P2", a, v, e)[0], "unverified")
        grouped = CLASSIFIER.replace(b"next(GroupShuffleSplit(n_splits=1",
                                     b"min(GroupShuffleSplit(n_splits=20").replace(
            b".split(X,y,groups))", b".split(X,y,groups), key=lambda p: abs(len(p[1])-len(y)*.2))"
        )
        all_inputs = cases("L5Q55", 42, "P2")
        for a, (v, e) in zip(all_inputs, run(grouped, all_inputs)):
            self.assertEqual(verify_trace("L5Q55", "P2", a, v, e)[0], "pass")
        shuffled = CLASSIFIER.replace(
            b'next(GroupShuffleSplit(n_splits=1, test_size=.2, random_state=int(seed)).split(X,y,groups))',
            b'train_test_split(np.arange(len(y)), test_size=.2, random_state=42)',
        )
        for a, (v, e) in zip(ctrl, run(shuffled, ctrl)):
            self.assertEqual(verify_trace("L5Q55", "P2", a, v, e)[0], "fail")

    def test_training_predictions_do_not_describe_cv_folds(self):
        a = extra_cases("L5Q55", "P2")[0]
        v, e = run(CLASSIFIER, [a])[0]
        fit, pred = e
        fit[3].extend(pred[3])
        fit[2][0] = len(a[0])
        fit[4].extend(pred[4])
        pred[2:5] = deepcopy(fit[2:5])
        out = {"accuracy": 0.7, "cv_accuracy": 0.7}
        self.assertEqual(verify_trace("L5Q55", "P0", a, out, e)[0], "unverified")
        self.assertEqual(verify_trace("L5Q55", "P2", a, out, e)[0], "fail")

    def test_regression_metric_pair_cli_and_replay(self):
        from evaluate.runner import assess, witness

        inputs, refs = witness("L5Q63", "P0", 42)
        rows = run(PAIR, inputs)
        result = assess("L5Q63", "P0", inputs, refs, [list(v) for v, _ in rows],
                        fit_events=[e for _, e in rows])
        self.assertEqual(result["state"], "pass", result)
        self.assertEqual(replay(PAIR, inputs, rows)[0], "yes")
        self.assertNotEqual(verify_trace("L5Q63", "P1", inputs[0], *rows[0])[0], "pass")

    def test_fallback_does_not_grant_credit_for_imports_or_scores(self):
        bad = b"def level_function(:"
        self.assertEqual(instrument(bad), bad)
        out = {"r2": 0.99, "rmse": 0.001}
        self.assertEqual(unpack_result(out), (out, []))
        self.assertEqual(verify_trace("L5Q63", "P0", self.inputs[0], out, [])[0], "unverified")
