import unittest

from audit.v2.review_accuracy import recreate, verify_row
from audit.v2.review_library import verify


class Library(unittest.TestCase):
    def test_required_hits_and_nonhits(self):
        smiles = ["CCO", "CCCO", "c1ccccc1"]
        score = 5 / 9
        output = {
            "candidate_smiles": smiles[:2],
            "candidate_pairs": [
                {"mol_i": "CCCO", "mol_j": "CCO", "tanimoto_similarity": score}
            ],
            "similarity_matrix": [[1, score, 0], [score, 1, 0], [0, 0, 1]],
        }
        verify("pairs", smiles, output, 0.5)
        for key, value in (
            ("candidate_smiles", smiles),
            ("candidate_pairs", []),
            ("candidate_pairs", output["candidate_pairs"] * 2),
            ("similarity_matrix", [[1, 0, 0], [score, 1, 0], [0, 0, 1]]),
        ):
            with self.assertRaises(ValueError):
                verify("pairs", smiles, {**output, key: value}, 0.5)
        output["candidate_pairs"][0]["tanimoto_similarity"] = 0.6
        with self.assertRaises(ValueError):
            verify("pairs", smiles, output, 0.5)

    def test_cluster_or_selection(self):
        inp = ["CCO", "CCCO", "CCCCO", "c1ccccc1"]
        verify("components", inp, [inp[:3], inp[3:]], 0.5)
        verify("prune", inp, [inp[0], inp[2], inp[3]], 0.5)
        verify("selection", inp, inp[:3], 0.5)
        for kind, out in [
            ("components", [inp]),
            ("prune", inp),
            ("selection", inp),
            ("selection", []),
            ("sparse", None),
        ]:
            with self.assertRaises(ValueError):
                verify(kind, inp, out, 0.5)


class Activity(unittest.TestCase):
    smiles = ("CCO", "CCC", "CCN", "CO", "CCCl", "COC", "CCF", "CF", "CCCO", "CCCN")
    labels = (0, 1, 1, 0, 1, 0, 1, 0, 1, 0)
    src = """AllChem.GetMorganFingerprintAsBitVect(mol,2,nBits=1024)
model=RandomForestClassifier(n_estimators=100,random_state=42)
train_test_split(X,y,test_size=.2,random_state=42,stratify=y)
accuracy_score(y_test,predictions)
cross_val_score(model,X,y,cv=5,scoring="accuracy")
"""

    def test_train_only_and_wrong_predictions(self):
        ((n, y, p),) = recreate(self.smiles, self.labels, 1024, "holdout", False)
        score = sum(a == b for a, b in zip(y, p)) / len(y)
        model = "RandomForestClassifier"
        out = {
            "accuracy": score,
            "model": {"__object_summary__": model},
            "predictions": p,
            "true_labels": y,
        }
        trace = [
            ["fit", model, [n, 1024], None],
            ["predict", model, [len(y), 1024], p],
            ["accuracy_score", "NoneType", [len(y)], score],
        ]

        def check(o, t):
            return verify_row(self.smiles, self.labels, o, t, self.src)

        self.assertEqual(check(out, trace)["rows"][0][1:3], [8, 2])
        with self.assertRaises((KeyError, ValueError)):
            check(out, [["fit", model, [10, 1024], None]])
        with self.assertRaises(ValueError):
            check(dict(out, true_labels=[1 - y[0], y[1]]), trace)
        with self.assertRaises(ValueError):
            check(dict(out, accuracy=score + 0.01), trace)

    def test_wrong_cv_fold_with_same_mean(self):
        folds = recreate(self.smiles, self.labels, 1024, "cv", False)
        scores = [sum(a == b for a, b in zip(y, p)) / len(y) for _, y, p in folds]
        out = {
            "accuracy": sum(scores) / len(scores),
            "model": {"__object_summary__": "RandomForestClassifier"},
        }
        trace = [["cross_val_score", "NoneType", [10, 1024], scores]]
        verify_row(self.smiles, self.labels, out, trace, self.src)
        scores[0] += 0.01
        scores[1] -= 0.01
        with self.assertRaises(ValueError):
            verify_row(self.smiles, self.labels, out, trace, self.src)
