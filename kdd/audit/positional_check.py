"""Measure normal completion of all first-turn examples in isolated macOS processes."""

import ast
import csv
import inspect
import json
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile

from rdkit import rdBase

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from audit import seal, review_binding, review_exports, review_shapes
from evaluate.catalog import ACTIVE, cases
from evaluate.interfaces import convert_inputs

TASKS_TEST = {key: cases(key, 42, "P0") for key in ACTIVE}
READ_FILES = {"L2Q31", "L2Q32", "L2Q33"}

# Both review and execution run a fresh process with access only to runtime
# libraries and a private, disposable workspace. Install isolation before code runs.
ISOLATION = r'''
import sys,os,ast,resource,json,ctypes,contextlib,random,collections
base,lib,site,folder=sys.argv[1:]
sys.path[:0]=[base,site]
from rdkit import Chem,rdBase
import numpy as np
if rdBase.rdkitVersion!='2025.03.3':raise RuntimeError("Invalid RDKit")
sandbox=ctypes.CDLL("/usr/lib/libsandbox.dylib")
for key,value in [(resource.RLIMIT_CPU,9),(resource.RLIMIT_CORE,0),(resource.RLIMIT_FSIZE,3000000),(resource.RLIMIT_NOFILE,80)]:
    resource.setrlimit(key,(value,value))
err=ctypes.c_char_p()
profile="""(version 1)
(deny default)
(allow sysctl-read)
(allow file-read* file-write* (subpath "%s"))
(allow file-read* file-map-executable (subpath "/System") (subpath "/usr/lib") (subpath "%s") (subpath "%s") (literal "/dev/null") (literal "/dev/urandom") (literal "/dev/random") (literal "/private/etc/localtime"))
(allow file-write-data (literal "/dev/null"))"""%(folder,base,lib)
if sandbox.sandbox_init(profile.encode(),0,ctypes.byref(err))!=0:raise RuntimeError('Missing sandbox')
try:os.listdir('/Users')
except PermissionError:pass
else:raise RuntimeError("Isolation check failed")
'''


def _typed(args, options, i):
    """Construct the declared nonliteral inputs in the isolated interpreter."""
    from rdkit import Chem
    if options.get("conversion"):
        args = convert_inputs(args, options["conversion"])
    if options.get("dataframe"):
        import pandas as pd
        args = (pd.DataFrame(args[0]), *args[1:])
    if options.get("mol_lists"):
        args = tuple([Chem.MolFromSmiles(s) for s in seq] for seq in args)
    if options.get("indices"):
        args = tuple(Chem.MolFromSmiles(x) if j in options["indices"] else x for j, x in enumerate(args))
    if options.get("bits"):
        from rdkit import DataStructs
        args = tuple([DataStructs.CreateFromBitString("".join(map(str, row))) for row in seq] for seq in args)
    if options.get("conformer"):
        from rdkit.Chem import AllChem
        mol = Chem.AddHs(Chem.MolFromSmiles(args[0]))
        AllChem.EmbedMolecule(mol, randomSeed=42 + i)
        args = (mol,)
    if options.get("export"):
        kind, style = options["export"].split("_")
        x, path = args
        if kind == "mol":
            x = Chem.MolFromSmiles(x)
        args = {"path": (x, path), "default": (x,), "pair": ((x, path),),
                "dict": ({"molecule": x, "output_path": path},)}[style]
    return args


CHILD = ISOLATION + inspect.getsource(convert_inputs) + inspect.getsource(_typed) + r"""
data = json.load(sys.stdin)
options = data["options"]
examples = ast.literal_eval(data["args"])
space = {"__name__": "candidate"}
random.seed(42)
np.random.seed(42)

class Sink:
    def write(self, s): return len(s)
    def flush(self): pass

status = "returned"
done = 0
with contextlib.redirect_stdout(Sink()), contextlib.redirect_stderr(Sink()):
    try:
        exec(compile(data["code"], "<candidate>", "exec"), space)
        func = space.get("level_function")
        if not callable(func):
            status = "entry"
        else:
            for i, row in enumerate(examples):
                os.chdir(os.path.join(folder, str(i)))
                try:
                    args = _typed(row, options, i)
                except Exception:
                    status = "fixture"
                    break
                func(*args, **options.get("kwargs", {}))
                done += 1
    except PermissionError:
        status = "permission"
    except ImportError:
        status = "import"
    except TypeError:
        status = "type_error"
    except BaseException:
        status = "exception"
print(json.dumps([status, done]))
"""


def prepare(task, code, inputs):
    """Choose one interface for every example without running the program."""
    if task is None:
        return inputs, {}
    if task in review_exports.FORMATS:
        modes = review_exports.interfaces(code, "P0")
        return inputs, {"export": modes[0] if modes else "smiles_path"}
    if task in READ_FILES or task == "L4Q63":
        return inputs, {}
    binding = review_binding.adapt(task, "P0", code, inputs)
    # A single-input function can choose an unspecified reagent or a default
    # threshold. This affects the chemical verdict, not whether the call returns.
    # Never add placeholder reagents from diagnostic probes.
    if binding and not binding.comparable:
        single = task in review_binding.SINGLE and len(binding.args[0]) == 1
        if not single and task not in {"L5Q48", "L5Q59", "L5Q60", "L5Q61"}:
            binding = None
    if binding:
        return binding.args, dict(conversion=binding.conversion, indices=binding.mol_indices,
                                  mol_lists=binding.mol_lists, dataframe=binding.dataframe,
                                  library=binding.library, kwargs=binding.kwargs)
    if task in {"L5Q33", "L5Q37", "L4Q66", "L5Q64"}:
        from audit import review_ad_inputs, review_choices, review_ranges
        fn = next(f for f in ast.parse(code).body if isinstance(f, ast.FunctionDef) and f.name == "level_function")
        params = fn.args.posonlyargs + fn.args.args
        required = len(params) - len(fn.args.defaults)
        if task == "L5Q37" and required == 2:
            mode = review_choices.plan(task, code)
            if mode in ("mol_k", "k"):
                return [(row[0], 3) for row in inputs], {"conversion": "mol_list" if mode == "mol_k" else ""}
        if task == "L5Q33" and required > 1:
            bounds = review_ranges.plan(code)
            if bounds:
                return [(*row, *bounds[0]) for row in inputs], {}
            if review_choices.plan(task, code) == "minima":
                return [(*row, *review_choices.MINIMA[0]) for row in inputs], {}
        if task == "L4Q66" and required == 2 and params[1].arg == "rounds":
            return [(row[0], 3) for row in inputs], {}
        if task == "L5Q64":
            mode, _ = review_ad_inputs.plan(code)
            if mode == "bits":
                return inputs, {"bits": True}
            if mode == "width":
                return inputs, {"kwargs": {"n_bits": len(inputs[0][0][0])}}
    shape = review_shapes.plan(task, "P0", code, inputs)
    if shape == "sdf":
        return inputs, {"sdf": True}
    if shape == "mollist":
        return inputs, {"conversion": "mol_list"}
    if shape == "conformer":
        return inputs, {"conformer": True}
    if shape and shape.startswith("mols:"):
        return inputs, {"indices": sorted(review_shapes.indices(shape))}
    return inputs, {}


def _files(root, task, inputs, rows, options):
    result = []
    for i, row in enumerate(rows):
        sub = root / str(i)
        sub.mkdir()
        if task in READ_FILES:
            src = Path(row[0]).resolve(strict=True)
            if src.parent != ROOT / "evaluate/inputs":
                raise ValueError("Unexpected example path")
            shutil.copyfile(src, sub / src.name)
            row = (str(sub / src.name),)
        elif task in review_exports.FORMATS:
            row = (row[0], str(sub / ("result." + review_exports.FORMATS[task])))
        elif task == "L4Q63":
            path = sub / "input.csv"
            with path.open("w", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(["SMILES"])
                writer.writerows([[s] for s in row[0]])
            row = (str(path), str(sub / "output.csv"))
        elif options.get("sdf"):
            path = sub / "input.sdf"
            path.write_text(row[0], encoding="utf-8")
            row = (str(path), *row[1:])
        elif options.get("library"):
            (sub / f"library{i}.smi").write_text("\n".join(inputs[i][0]) + "\n", encoding="utf-8")
        result.append(row)
    return result


def worker(code, args, *, task=None):
    """Return the first failure or normal completion. Do not inspect any outputs."""
    import rdkit, sysconfig
    rows, options = prepare(task, code, args)
    if not args or len(rows) != len(args):
        raise ValueError("Missing execution examples")
    base = Path(rdkit.__file__).resolve().parents[1]
    lib = Path(sys.prefix).resolve() / "lib"
    site = Path(sysconfig.get_path("purelib")).resolve()
    with tempfile.TemporaryDirectory(dir="/private/tmp") as folder:
        root = Path(folder)
        if not all(p.is_absolute() and all(x.isalnum() or x in "/. _-" for x in str(p))
                   for p in (root, base, lib, site)):
            raise RuntimeError("Invalid isolation path")
        examples = _files(root, task, args, rows, options)
        cache = root / "cache"
        cache.mkdir()
        env = dict(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
                   MKL_NUM_THREADS="1", PYTHONHASHSEED="42", MPLBACKEND="Agg", HOME=folder,
                   TMPDIR=folder, MPLCONFIGDIR=str(cache), NUMBA_CACHE_DIR=str(cache),
                   XDG_CACHE_HOME=str(cache))
        try:
            proc = subprocess.run(
                [sys.executable, "-I", "-B", "-S", "-c", CHILD, str(base), str(lib), str(site), folder],
                input=json.dumps(dict(code=code, args=repr(examples), options=options)).encode(),
                cwd=folder, env=env, timeout=13, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
            )
        except subprocess.TimeoutExpired:
            return "timeout", 0
    if proc.returncode == -signal.SIGXCPU:
        return "timeout", 0
    if proc.returncode:
        return "process_error", 0
    try:
        status, done = json.loads(proc.stdout)
        if (status not in ("returned", "entry", "permission", "import", "type_error", "exception", "fixture")
                or type(done) is not int or not 0 <= done <= len(args)
                or (status == "returned") != (done == len(args))):
            raise ValueError()
        return status, done
    except (TypeError, ValueError):
        return "transport", 0


def measure(task, code, *, terminal=False):
    """Evaluate one extracted first-turn program, independent of any output verdict."""
    examples = TASKS_TEST[task]
    if terminal:
        return "invalid_length", 0
    try:
        tree = ast.parse(code)
        compile(tree, "<candidate>", "exec")
    except (SyntaxError, ValueError, RecursionError):
        return "syntax", 0
    if not any(isinstance(f, ast.FunctionDef) and f.name == "level_function" for f in tree.body):
        return "entry", 0
    return worker(code, examples, task=task)


def check_completion():
    inputs = [(None,), (False,), (0,), ([],), ("",)]
    assert worker("def level_function(x): return x", inputs) == ("returned", len(inputs))
    source = "def level_function(x):\n    if x is None: return None\n    raise ValueError()"
    assert worker(source, inputs) == ("exception", 1)


def control():
    assert sys.platform == "darwin" and rdBase.rdkitVersion == "2025.03.3"
    assert set(TASKS_TEST) == set(ACTIVE)
    seal.verify()
    check_completion()
    for examples in TASKS_TEST.values():
        assert examples and ast.literal_eval(repr(examples)) == examples
    for source, expected in [
        ("def level_function(x): return None", "returned"),
        ("def level_function(x,y):return x", "type_error"),
        ('def level_function(x):return open("probe","w")', "returned"),
        ('import socket\ndef level_function(x):return socket.socket().connect(("127.0.0.1",9))',
         "permission"),
        ('import os\ndef level_function(x):return os.listdir("/Users")', "permission"),
        ("import matplotlib.pyplot as plt\ndef level_function(x):return None", "returned"),
    ]:
        if worker(source, [("CCO",)])[0] != expected:
            raise RuntimeError("Isolation control failed")
