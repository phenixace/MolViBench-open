"""Isolated execution diagnostic, restricted to macOS. No model API or score changes."""

import ast, csv, hashlib, json, subprocess, sys, tempfile, warnings
from collections import Counter
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from audit import seal
from evaluate.catalog import ACTIVE, TASKS, cases
from evaluate.checks import primitive
from rdkit import rdBase

OUTPUT = ROOT / "build/positional"
EXCLUDE = {"L2Q28", "L2Q29", "L2Q30", "L2Q31", "L2Q32", "L2Q33", "L4Q63"}
TASKS_TEST = {k: cases(k, 42, "P0") for k in ACTIVE if TASKS[k]["openness"] == "O1" and k not in EXCLUDE}
# Each candidate runs in a new read-only process with a clean environment. No shell, files or sockets for communication.
CHILD = r'''
import sys,os,ast,resource,json,ctypes,contextlib,random,collections
base,lib,site=sys.argv[1:]
sys.path[:0]=[base,site]
from rdkit import Chem,rdBase
import numpy as np
if rdBase.rdkitVersion!='2025.03.3':raise RuntimeError("Invalid RDKit")
sandbox=ctypes.CDLL("/usr/lib/libsandbox.dylib")
for key,value in [(resource.RLIMIT_CPU,9),(resource.RLIMIT_CORE,0),(resource.RLIMIT_FSIZE,0),(resource.RLIMIT_NOFILE,80)]:
    resource.setrlimit(key,(value,value))
err=ctypes.c_char_p()
profile="""(version 1)
(deny default)
(allow sysctl-read)
(allow file-read* file-map-executable (subpath "/System") (subpath "/usr/lib") (subpath "%s") (subpath "%s") (literal "/dev/null") (literal "/dev/urandom") (literal "/dev/random") (literal "/private/etc/localtime"))
(allow file-write-data (literal "/dev/null"))"""%(base,lib)
if sandbox.sandbox_init(profile.encode(),0,ctypes.byref(err))!=0:raise RuntimeError('Missing sandbox')
try:os.listdir('/Users')
except PermissionError:pass
else:raise RuntimeError("Isolation check failed")
data=json.load(sys.stdin)
arguments=ast.literal_eval(data["args"])
source=data["code"]
space={'__name__':'candidate'}
random.seed(42)
np.random.seed(42)
class Sink:
    def write(self,s):return len(s)
    def flush(self):pass
status='returned'
produced=0
def failure(e):
    if isinstance(e,PermissionError):return "permission"
    if isinstance(e,ImportError):return "import"
    if isinstance(e,TypeError):return "type_error"
    return "exception"
with contextlib.redirect_stdout(Sink()), contextlib.redirect_stderr(Sink()):
    try:
        exec(compile(source,"<candidate>","exec"),space)
        func=space.get('level_function')
        if not callable(func):status='entry'
        else:
            for args in arguments:
                # Execution success depends only on normal completion, including None.
                func(*args)
                produced+=1
    except BaseException as e:status=failure(e)
print(json.dumps([status,produced]))
'''


def worker(code, args, *, task=None):
    """Resolve the argument representation before executing any example."""
    child = CHILD
    if task is not None:
        from .review_binding import execution_plan
        from evaluate.interfaces import preparation
        from textwrap import indent
        plan = execution_plan(task, "P0", code, args)
        if plan:
            args = plan.args
            if plan.conversion:
                marker = "                func(*args)"
                if child.count(marker) != 1:
                    raise RuntimeError("Missing typed input hook")
                child = child.replace(marker, indent(preparation(plan.conversion), " " * 16) + marker)

    import rdkit, sysconfig

    base = Path(rdkit.__file__).resolve().parents[1]
    lib = Path(sys.prefix).resolve() / "lib"
    site = Path(sysconfig.get_path("purelib")).resolve()
    if not all(
        p.is_absolute() and all(x.isalnum() or x in "/. _-" for x in str(p)) for p in (base, site, lib)
    ):
        raise RuntimeError("invalid library path")
    env = dict(
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        MPLBACKEND="Agg",
        HOME="/nonexistent",
        PYTHONHASHSEED="42",
    )
    try:
        with tempfile.TemporaryDirectory() as folder:
            proc = subprocess.run(
                [sys.executable, "-I", "-B", "-S", "-c", child, str(base), str(lib), str(site)],
                input=json.dumps(dict(code=code, args=repr(args))).encode(),
                cwd=folder,
                env=env,
                timeout=13,
                stdout=subprocess.PIPE,
                stderr=subprocess.DEVNULL,
            )
    except subprocess.TimeoutExpired:
        return "timeout", 0
    if proc.returncode:
        return "process_error", 0
    try:
        status, done = json.loads(proc.stdout)
        if (
            status not in ("returned", "entry", "permission", "import", "type_error", "exception")
            or not isinstance(done, int)
            or done < 0
            or done > len(args)
        ):
            raise ValueError()
        if status == "returned" and done != len(args):
            raise ValueError()
        return status, done
    except (TypeError, ValueError):
        return "transport", 0


def check_completion():
    inputs = [(None,), (False,), (0,), ([],), ("",)]
    assert worker("def level_function(x): return x", inputs) == ("returned", len(inputs))
    source = "def level_function(x):\n    if x is None: return None\n    raise ValueError()"
    assert worker(source, inputs) == ("exception", 1)


def control():
    assert sys.platform == "darwin" and rdBase.rdkitVersion == "2025.03.3"
    assert len(TASKS_TEST) == 154
    seal.verify()
    check_completion()
    from audit.review_examples import build
    refs = build()
    for k, v in TASKS_TEST.items():
        assert (
            primitive(v) == [a for a, b in refs[k + "/P0"]["examples"]] and ast.literal_eval(repr(v)) == v
        )
    for source, expected in [
        (
            "from rdkit import Chem\ndef level_function(x):return Chem.MolFromSmiles(x).GetNumAtoms()",
            "returned",
        ),
        ("def level_function(x): return None", "returned"),
        ("def level_function(x,y):return x", "type_error"),
        ('def level_function(x):return open("probe","w")', "permission"),
        (
            'import socket\ndef level_function(x):return socket.socket().connect(("127.0.0.1",9))',
            "permission",
        ),
        ('import os\ndef level_function(x):return os.listdir("/Users")', "permission"),
        (
            "import pandas as pd\nfrom rdkit.Chem import Descriptors\nimport selfies\ndef level_function(x): return Descriptors.MolWt(Chem.MolFromSmiles(x))".replace(
                "import selfies", "import selfies\nfrom rdkit import Chem"
            ),
            "returned",
        ),
    ]:
        got = worker(source, [("CCO",)])[0]
        print("control", expected, got, flush=True)
        if got != expected:
            raise RuntimeError("control failure")
