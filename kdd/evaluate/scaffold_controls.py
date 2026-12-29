"""Behavioral probes for scaffold splits and held-out model predictions."""

import ast
import math
import re
from collections import Counter
from functools import lru_cache
from numbers import Integral

from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator as FG
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

RATIO_WARNING = "A test size closer to 20% is possible without splitting a scaffold."


def needs_control(key, stage):
    return (key == "L5Q63" and stage in ("P0", "P1")) or (key, stage) == ("L5Q55", "P2")


def extra_cases(key, stage):
    """Five scaffold families in two row orders, with labels moving with their molecules."""
    if not needs_control(key, stage):
        return []
    rings = ("c1ccccc1", "c1ccncc1", "C1CCCCC1", "C1CCNCC1", "c1ccco1")
    groups = ("C", "CC", "CCC", "O", "F", "Cl")
    pairs = []
    for i, ring in enumerate(rings):
        for j, group in enumerate(groups):
            # Synthetic values test alignment and metrics, not predictive quality.
            y = (i + j) % 2 if key == "L5Q55" else round(4.1 + 0.37 * i + 0.23 * j, 2)
            pairs.append((group + ring, y))
    # The interleaved order couples every pair of families across the two
    # partitions. No fixed subset of row positions can split both correctly.
    order = [i * len(groups) + j for j in range(len(groups)) for i in range(len(rings))]
    inputs = [
        ([pairs[n][0] for n in seq], [pairs[n][1] for n in seq])
        for seq in (range(len(pairs)), order)
    ]
    if key == "L5Q63":
        # No family fits in a 20% test fraction. A valid split must still keep
        # the two families intact, even if this means holding out half the data.
        subset = [pairs[i * len(groups) + j] for j in range(5) for i in (0, 1)]
        inputs.append(([s for s, _ in subset], [y for _, y in subset]))
    return inputs


def has_controls(key, stage, inputs):
    """Require both orderings with the corresponding targets for a positive replay."""
    return all(
        any(len(a) == 2 and list(a[0]) == x and list(a[1]) == y for a in inputs)
        for x, y in extra_cases(key, stage)
    )


def _generic_families(library):
    from rdkit.Chem.Scaffolds.MurckoScaffold import GetScaffoldForMol, MakeScaffoldGeneric

    def family(s):
        core = GetScaffoldForMol(Chem.MolFromSmiles(s))
        return Chem.MolToSmiles(MakeScaffoldGeneric(core))

    return [family(s) for s in library]


def single_generic_family(library):
    """Can a generic Murcko definition collapse the entire library to one group?"""
    return len(set(_generic_families(library))) == 1


def generic_probe_index(key, stage, inputs, outputs, events):
    """Only an empty result on the otherwise unsplittable control needs these probes."""
    if (key, stage) != ("L5Q63", "P0") or events is None:
        return None
    control = extra_cases(key, stage)[-1]
    for i, args in enumerate(inputs):
        if (outputs[i] is None and events[i] == [] and tuple(args) == control
                and all(v is not None for j, v in enumerate(outputs) if j != i)):
            return i
    return None


def generic_probes():
    """Two equally sized families even after genericization, in both row orders."""
    library, labels = extra_cases("L5Q63", "P0")[0]
    # Benzene and furan give six- and five-membered generic scaffolds.
    order = [6 * ring + group for group in range(5) for ring in (0, 4)]
    return [([library[i] for i in seq], [labels[i] for i in seq]) for seq in (order, order[::-1])]


def check_generic_controls(inputs, outputs, events, index, probes):
    """Resolve an omitted single-family split only with consistent generic evidence."""
    expected = generic_probes()
    if not isinstance(probes, list) or len(probes) != len(expected):
        return "unverified", "Missing two-family scaffold controls."
    # Validate the controls against the exact libraries, rows and activity labels.
    for args, row in zip(expected, probes):
        if (not isinstance(row, dict) or not isinstance(row.get("args"), (tuple, list))
                or tuple(row["args"]) != args or "value" not in row or "error" in row
                or not isinstance(row.get("events"), list)):
            return "unverified", "Incomplete two-family scaffold evidence."
    for args, row in zip(expected, probes):
        if row["value"] is None:
            return "fail", "No metrics on two separable scaffold families of five molecules each."
        result = verify_trace("L5Q63", "P0", args, row["value"], row["events"], generic=True)
        if result[0] != "pass":
            return result
    # An alternative successful split alone does not explain a missing result.
    # Every other fitted model must have kept generic scaffolds together too.
    for i, args in enumerate(inputs):
        if i != index:
            result = verify_trace("L5Q63", "P0", args, outputs[i], events[i], generic=True)
            if result[0] != "pass":
                return result
    return "pass", "One generic family cannot be split. Both two-family controls verified."


def check_split(key, stage, args, train, test):
    """Return a concrete violation of the requested split, or None."""
    library = args[0]
    indices = list(train) + list(test)
    if (
        not len(train) or not len(test)
        or not all(isinstance(i, Integral) and not isinstance(i, bool) for i in indices)
        or sorted(indices) != list(range(len(library)))
    ):
        return "Training and test indices must partition the input records."
    if key != "L3Q71" and not needs_control(key, stage):
        return None
    groups = [MurckoScaffoldSmiles(smiles=s) for s in library]
    fit = {groups[i]: i for i in train}
    for j in test:
        if groups[j] in fit:
            return (
                f"Training record {fit[groups[j]]} and test record {j} share Murcko scaffold "
                f"{groups[j] or '(acyclic)'}."
            )
    if (key, stage) in {("L5Q55", "P2"), ("L3Q71", "P2")}:
        sizes = {0}
        for n in Counter(groups).values():
            sizes |= {i + n for i in sizes}
        target = len(library)
        best = min(abs(5 * i - target) for i in sizes if 0 < i < target)
        if abs(5 * len(test) - target) != best:
            return RATIO_WARNING
    return None


# The instrumentation runs only in the ordinary candidate subprocess. Capture
# observed rows and labels rather than inferring a method from imports or text.
_CAPTURE = """
import functools as _mvb_fn
import numpy as _mvb_np
_mvb_events = []
_mvb_models = []

def _mvb_capture(fn, op, *args, **kwargs):
    result = fn(*args, **kwargs)
    try:
        model = getattr(fn, '__self__', None)
        if not type(model).__module__.startswith('sklearn.'):
            return result
        x = _mvb_np.asarray(args[0] if args else kwargs['X'])
        if x.ndim != 2 or x.size > 300000:
            return result
        y = (args[1] if len(args) > 1 else kwargs['y']) if op == 'fit' else result
        bits = None
        if _mvb_np.all((x == 0) | (x == 1)):
            bits = [_mvb_np.flatnonzero(row).tolist() for row in x]
        if not any(m is model for m in _mvb_models):
            _mvb_models.append(model)
        mid = next(i for i,m in enumerate(_mvb_models) if m is model)
        if len(_mvb_events) < 100:
            _mvb_events.append([op, type(model).__name__, list(x.shape), bits,
                                _mvb_np.asarray(y).tolist(), mid])
    except Exception:
        pass
    return result
"""
_WRAP = """
_mvb_original = level_function
@_mvb_fn.wraps(_mvb_original)
def level_function(*args, **kwargs):
    _mvb_events.clear()
    _mvb_models.clear()
    result = _mvb_original(*args, **kwargs)
    return {'_mvb_scaffold_trace': True, 'value': result, 'events': _mvb_events.copy()}
"""


class _Observe(ast.NodeTransformer):
    def visit_Call(self, node):
        self.generic_visit(node)
        if isinstance(node.func, ast.Attribute) and node.func.attr in {"fit", "predict"}:
            return ast.copy_location(
                ast.Call(ast.Name("_mvb_capture", ast.Load()),
                         [node.func, ast.Constant(node.func.attr), *node.args], node.keywords), node
            )
        return node


def instrument(source):
    """Wrap a trusted local submission once. Preserve its signature for seed injection."""
    try:
        tree = ast.parse(source)
        if not any(isinstance(n, ast.FunctionDef) and n.name == "level_function" for n in tree.body):
            return source
        if any(isinstance(n, ast.Name) and n.id.startswith("_mvb_") for n in ast.walk(tree)):
            return source
        tree = _Observe().visit(tree)
        index = 0
        for i, node in enumerate(tree.body):
            if (isinstance(node, ast.ImportFrom) and node.module == "__future__") or (
                i == 0 and isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant)
            ):
                index = i + 1
        tree.body[index:index] = ast.parse(_CAPTURE).body
        tree.body.extend(ast.parse(_WRAP).body)
        raw = ast.unparse(ast.fix_missing_locations(tree)).encode()
        compile(raw, "<trace>", "exec")
        return raw
    except (SyntaxError, TypeError, ValueError, OverflowError, UnicodeError, RecursionError):
        return source


def unpack_result(envelope):
    if (isinstance(envelope, dict) and envelope.get("_mvb_scaffold_trace") is True
            and "value" in envelope and isinstance(envelope.get("events"), list)):
        return envelope["value"], envelope["events"]
    return envelope, []


@lru_cache(maxsize=48)
def _rows(library, width, chiral):
    fg = FG.GetMorganGenerator(radius=2, fpSize=width, includeChirality=chiral)
    return {tuple(fg.GetFingerprint(Chem.MolFromSmiles(s)).GetOnBits()): i for i, s in enumerate(library)}


def _fields(d):
    return {re.sub("[^a-z0-9]", "", k.lower().replace("²", "2")): v for k, v in d.items()}


def _get(d, *keys):
    for key in keys:
        if key in d:
            x = d[key]
            if isinstance(x, dict) and x.get("__type__") == "numpy.ndarray":
                return x["values"]
            return x
    raise KeyError(keys[0])


def _close(x, y, tol=0.00051):
    return (not isinstance(x, (bool, str)) and math.isfinite(float(x))
            and math.isclose(float(x), float(y), rel_tol=1e-7, abs_tol=tol))


def _test_predictions(values, reported):
    """Align predictions by explicit original indices or their listed order."""
    if isinstance(values, dict):
        pairs = list(values.items())
    elif isinstance(values, (list, tuple)) and values and all(isinstance(r, dict) for r in values):
        pairs = [
            (_get(r, "index", "originalindex", "testindex", "idx"),
             _get(r, "prediction", "predicted", "ypred", "predictedvalue", "predictedactivity"))
            for r in map(_fields, values)
        ]
    else:
        return values
    mapped = {str(i): y for i, y in pairs}
    if len(mapped) != len(pairs) or set(mapped) != {str(i) for i in reported}:
        raise ValueError("Each held-out record needs exactly one prediction.")
    return [mapped[str(i)] for i in reported]


def verify_trace(key, stage, args, output, events, *, generic=False):
    """Check recorded fit/predict inputs and held-out metrics. Unsupported formats defer to review."""
    try:
        return _verify_trace(key, stage, args, output, events, generic=generic)
    except (ValueError, TypeError, AttributeError, IndexError, KeyError, RuntimeError,
            ArithmeticError, StopIteration):
        return "unverified", "Could not align the fit, prediction and output records."


def _verify_trace(key, stage, args, output, events, *, generic=False):
    library, labels = args
    if key not in {"L5Q55", "L5Q63"}:
        return "unverified", "No supported fit and prediction check for this task."
    model_events = [e for e in events if e[0] in ("fit", "predict")]
    if len(model_events) == 3 and key == "L5Q63":
        fit, fitted_predictions, pred = model_events
        if pred[1:4] == fit[1:4]:
            fitted_predictions, pred = pred, fitted_predictions
        if (fitted_predictions[0] != "predict" or fitted_predictions[1:4] != fit[1:4]
                or fitted_predictions[5:] != fit[5:] or len(fitted_predictions[4]) != fit[2][0]):
            return "unverified", "Cannot align the intermediate predictions with the training rows."
    else:
        fit, pred = model_events
    if (fit[0] != "fit" or pred[0] != "predict" or fit[1] != pred[1]
            or fit[5:] != pred[5:] or (needs_control(key, stage) and len(fit) < 6)):
        return "unverified", "A matched estimator fit and prediction are required."
    if key == "L5Q63" and fit[1] != "RandomForestRegressor":
        return "unverified", "No random forest regression trace."
    if key == "L5Q55" and "Classifier" not in fit[1]:
        return "unverified", "No classification trace."
    width = fit[2][1]
    if (width not in {512, 1024, 2048, 4096} or pred[2][1] != width
            or any(len(e[3]) != e[2][0] or len(e[4]) != e[2][0] for e in (fit, pred))):
        return "unverified", "Unsupported feature matrix."
    for chiral in (False, True):
        ids = _rows(tuple(library), width, chiral)
        if len(ids) == len(library) and all(tuple(b) in ids for b in fit[3] + pred[3]):
            break
    else:
        return "unverified", "Cannot map distinct Morgan fingerprints to the supplied rows."
    train, test = ([ids[tuple(b)] for b in e[3]] for e in (fit, pred))
    if (key == "L5Q55" and stage == "P0" and isinstance(output, dict)
            and "cv_accuracy" in output and set(train) == set(test) == set(range(len(library)))):
        return "unverified", "Full-data refit predictions cannot verify cross-validation accuracy."
    violation = check_split(key, stage, args, train, test)
    if (key, stage) == ("L5Q55", "P2") and violation == RATIO_WARNING:
        # The request says to aim for 20%. Group-level sampling can be reasonable
        # even when a size-optimal partition exists, so the ratio needs review.
        return "unverified", violation
    if violation:
        return "fail", violation
    if generic:
        families = _generic_families(library)
        if {families[i] for i in train} & {families[i] for i in test}:
            return "unverified", "Cannot infer a consistent generic scaffold split."
    if not all(_close(y, labels[i], 1e-6) for i, y in zip(train, fit[4], strict=True)):
        return "unverified", "Training labels could not be aligned."
    if isinstance(output, (list, tuple)) and len(output) == 2 and key == "L5Q63" and stage == "P0":
        output = dict(r2=output[0], rmse=output[1])
    d = _fields(output)
    truth, hit = [labels[i] for i in test], pred[4]
    if len(test) < 2 or not all(math.isfinite(float(y)) for y in hit):
        return "unverified", "Too few test records or non-finite predictions."
    reported = test
    test_keys = ("testindices", "testoriginalindices", "test", "testidx")
    train_keys = ("trainindices", "trainoriginalindices", "train", "trainidx")
    if stage != "P0" or any(k in d for k in test_keys + train_keys):
        reported = list(_get(d, *test_keys))
        training = list(_get(d, *train_keys))
        if sorted(training) != sorted(train) or sorted(reported) != sorted(test):
            return "fail", "Reported training or test indices differ from the observed model inputs."
    actual = dict(zip(test, hit))
    if key == "L5Q63":
        ss = sum((t - p) ** 2 for t, p in zip(truth, hit))
        mean = sum(truth) / len(truth)
        r2 = 1 - ss / sum((z - mean) ** 2 for z in truth)
        rmse = math.sqrt(ss / len(test))
        if not (_close(_get(d, "r2test", "testr2", "r2", "rsquared", "r2score"), r2)
                and _close(_get(d, "rmsetest", "testrmse", "rmse"), rmse)):
            return "unverified", "Reported test metrics do not match the predictions at full precision."
        prediction_keys = ("pertestpredictions", "testpredictions", "ypred", "predictions", "predicted")
        if stage != "P0" or any(k in d for k in prediction_keys):
            values = _test_predictions(_get(d, *prediction_keys), reported)
            if not all(_close(z, actual[i]) for i, z in zip(reported, values, strict=True)):
                return "fail", "Reported predictions disagree with the model predictions."
        score = f"R² {r2:.4f} and RMSE {rmse:.4f}"
    else:
        if "testrecords" in d or "testdetails" in d:
            records = [_fields(z) for z in _get(d, "testrecords", "testdetails")]
            if sorted(_get(r, "index", "originalindex") for r in records) != sorted(test):
                return "fail", "Test records do not match the held-out set."
            for record in records:
                i = _get(record, "index", "originalindex")
                if labels[i] != record["truelabel"] or actual[i] != record["predictedlabel"]:
                    return "fail", "True or predicted labels disagree with the recorded run."
        else:
            values = _get(d, "predicted", "ypred", "predictions")
            given = _get(d, "truth", "ytest", "ytrue")
            if not all(z == actual[i] and t == labels[i]
                       for i, z, t in zip(reported, values, given, strict=True)):
                return "fail", "True or predicted labels disagree with the recorded run."
        acc = sum(a == b for a, b in zip(truth, hit)) / len(hit)
        if not _close(_get(d, "accuracy", "testaccuracy"), acc):
            return "unverified", "Accuracy does not match the recorded predictions at full precision."
        score = f"accuracy {acc:.2%}"
    evidence = "disjoint scaffolds and " if needs_control(key, stage) else ""
    return "pass", f"Verified {len(train)} training and {len(test)} test records, {evidence}{score}."
