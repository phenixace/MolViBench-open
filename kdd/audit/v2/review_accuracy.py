"""Independent L5Q55 checks. Never load or call a submitted estimator."""

import ast
from functools import lru_cache
from statistics import mean

from .review_constraints import canonical, close, molecule, require


def verify_plan(src, width, cross):
    tree = ast.parse(src)
    calls = [c for c in ast.walk(tree) if isinstance(c, ast.Call)]
    names = {getattr(c.func, "id", getattr(c.func, "attr", "")) for c in calls}
    require(names & {"GetMorganGenerator", "GetMorganFingerprintAsBitVect"})
    require(
        "RandomForestClassifier" in names and width in {1024, 1030, 1031, 2048, 4271}
    )
    for call in calls:
        if getattr(call.func, "id", None) == "RandomForestClassifier":
            params = {
                k.arg: ast.literal_eval(k.value)
                for k in call.keywords
                if k.arg != "n_jobs"
            }
            expected = {"n_estimators": 100, "random_state": 42}
            if width == 4271:
                expected.update(max_depth=10, class_weight="balanced")
            require(not call.args and params == expected)
    if cross:
        require("cross_val_score" in names and "accuracy" in src and width != 4271)
    else:
        require({"train_test_split", "accuracy_score"} <= names)
    return "StratifiedKFold" in names


@lru_cache(maxsize=32)
def recreate(lib, labels, width, evaluation, shuffle):
    import numpy as np
    from rdkit.Chem import Descriptors as D
    from rdkit.Chem import MACCSkeys
    from rdkit.Chem import rdFingerprintGenerator as FG
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.model_selection import StratifiedKFold, train_test_split
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler

    require(
        len(lib) == len(labels) == len(set(map(canonical, lib)))
        and set(labels) == {0, 1}
    )
    generator = FG.GetMorganGenerator(radius=2, fpSize=1024 if width < 2048 else 2048)
    rdkit = FG.GetRDKitFPGenerator(fpSize=2048)
    features = []
    for s in lib:
        mol = molecule(s)
        row = list(generator.GetFingerprintAsNumPy(mol))
        if width in (1030, 1031):
            row += [
                D.MolWt(mol),
                D.MolLogP(mol),
                D.NumHDonors(mol),
                D.NumHAcceptors(mol),
                D.TPSA(mol),
                D.NumRotatableBonds(mol),
            ]
            if width == 1031:
                row.append(D.NumAromaticRings(mol))
        if width == 4271:
            row += list(MACCSkeys.GenMACCSKeys(mol)) + list(
                rdkit.GetFingerprintAsNumPy(mol)
            )
            row += [
                D.MolWt(mol),
                D.NumHAcceptors(mol),
                D.NumHDonors(mol),
                D.TPSA(mol),
                D.MolLogP(mol),
                D.NumRotatableBonds(mol),
                D.NumAromaticRings(mol),
                D.FractionCSP3(mol),
            ]
        features.append(row)
    x = np.asarray(features, dtype=float)
    y = np.asarray(labels)
    require(x.shape == (len(lib), width))
    if evaluation == "cv":
        splits = StratifiedKFold(
            5, shuffle=shuffle, random_state=42 if shuffle else None
        ).split(x, y)
    else:
        splits = [
            train_test_split(
                np.arange(len(lib)), test_size=0.2, random_state=42, stratify=y
            )
        ]
    folds = []
    for tr, te in splits:
        model = RandomForestClassifier(n_estimators=100, random_state=42)
        if width == 4271:
            model.set_params(max_depth=10, class_weight="balanced")
            model = make_pipeline(StandardScaler(), model)
        model.fit(x[tr], y[tr])
        hit = model.predict(x[te])
        folds.append((len(tr), y[te].tolist(), hit.tolist()))
    return folds


def verify_row(lib, labels, v, events, src):
    require(isinstance(v, dict) and not v.get("error") and events)
    n = len(lib)
    width = events[0][2][1]
    kind = "Pipeline" if width == 4271 else "RandomForestClassifier"
    require(v["model"] == {"__object_summary__": kind})
    scores, rows = {}, []
    for j, (op, model, shape, result) in enumerate(events):
        if op == "cross_val_score":
            require(shape == [n, width] and len(result) == 5 and "cv" not in scores)
            shuffle = verify_plan(src, width, True)
            folds = recreate(tuple(lib), tuple(labels), width, "cv", shuffle)
            scores["cv"] = mean(result)
            for idx, ((train, truth, preds), score) in enumerate(
                zip(folds, result, strict=True), 1
            ):
                correct = sum(a == b for a, b in zip(truth, preds, strict=True))
                require(close(score, correct / len(truth), 1e-8))
                rows.append(
                    [f'Fold {idx}', train, len(truth), correct, f"{score:.2%}"]
                )
        elif op == "fit" and shape[0] < n:
            verify_plan(src, width, False)
            ((train, truth, preds),) = recreate(
                tuple(lib), tuple(labels), width, "holdout", False
            )
            require(
                shape == [train, width] and model == kind and "holdout" not in scores
            )
            require(events[j + 1] == ["predict", kind, [len(truth), width], preds])
            fn, _, size, score = events[j + 2]
            correct = sum(a == b for a, b in zip(truth, preds, strict=True))
            require(
                fn == "accuracy_score"
                and size == [len(truth)]
                and close(score, correct / len(truth), 1e-8)
            )
            scores["holdout"] = score
            rows.append(['Holdout set', train, len(truth), correct, f"{score:.2%}"])
            if "true_labels" in v:
                require(v["true_labels"] == truth and v["predictions"] == preds)
            for key, expected in (
                ("num_train", train),
                ("n_train", train),
                ("num_test", len(truth)),
                ("n_test", len(truth)),
            ):
                require(v.get(key, expected) == expected)
    key = "holdout" if "holdout" in scores else "cv"
    require(close(v["accuracy"], scores[key], 1e-8))
    if "cv_accuracy" in v:
        require(close(v["cv_accuracy"], scores["cv"], 1e-8))
    if "train_accuracy" in v:
        require(
            any(
                fn == "accuracy_score"
                and size[0] > n / 2
                and close(v["train_accuracy"], score, 1e-8)
                for fn, _, size, score in events
            )
        )
    note = "，".join(
        ('Five-fold mean' if k == "cv" else 'Holdout set') + f" {score:.2%}"
        for k, score in scores.items()
    )
    return {
        "title": 'Independent check · Random forest',
        "columns": ['Evaluation', 'Training size', 'Test size', 'Correct', 'Accuracy'],
        "rows": rows,
        "note": note,
    }


def assess(rec, card, src):
    try:
        require(
            rec["source"] == "P0"
            and rec["binding"]["summary"]
            and not rec.get("reason")
            and not rec.get("unbound")
        )
        require(len(rec["rows"]) >= 2 and not card["pending"])
        tables = []
        for ((lib, labels), _), row, events in zip(
            card["examples"], rec["rows"], rec["model_calls"], strict=True
        ):
            require(not row.get("error") and not row.get("cause", {}).get("error"))
            tables.append(verify_row(lib, labels, row["value"], events, src))
        reason = (
            'Rebuilt features from the molecules and labels, retrained and compared holdout predictions or fold scores.'
            + "。".join(f"Example {i} · {x['note']}" for i, x in enumerate(tables, 1))
            + '. Training accuracy is excluded.'
        )
        return {"hint": reason, "tables": tables}
    except (
        KeyError,
        ValueError,
        IndexError,
        TypeError,
        AttributeError,
        RuntimeError,
        SyntaxError,
        ArithmeticError,
    ):
        return
