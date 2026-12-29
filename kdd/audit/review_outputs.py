"""Record individual program outputs and execution errors."""

import ast, json, subprocess
import sys, tempfile, warnings
from pathlib import Path

from audit import positional_check as pc, review_exports, seal
from audit import review_binding, review_shapes, review_fingerprints, review_media
from audit.review_service import encode
from evaluate.catalog import cases
from evaluate.checks import equal, primitive
from answer_extraction import extract_code
from rdkit import rdBase


# Only the output directory belonging to this single process is writable.
WORKER = (
    pc.CHILD.split("data=json.load(sys.stdin)")[0]
    .replace("base,lib,site=sys.argv[1:]", "base,lib,site,folder=sys.argv[1:]")
    .replace("resource.RLIMIT_FSIZE,0", "resource.RLIMIT_FSIZE,3000000")
    .replace("(allow sysctl-read)", '(allow sysctl-read)\n(allow file-read* file-write* (subpath "%s"))')
    .replace("%(base,lib)", "%(folder,base,lib)")
    + review_fingerprints.WORKER
    + r"""
data=json.load(sys.stdin)
argslist=ast.literal_eval(data["args"])
source=data["code"]
space={'__name__':'candidate'}
from pathlib import Path
import io,csv,math,inspect
class Sink:
    def write(self,s):return len(s)
    def flush(self):pass
def tidy(x,depth=0):
    if depth>12:raise ValueError('结构超过显示深度')
    if x is None or isinstance(x,(int,str,bool)):return x
    if isinstance(x,float):
        if not math.isfinite(x):raise ValueError('非有限值')
        return x
    if isinstance(x,dict):return {str(k):tidy(v,depth+1) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [tidy(v,depth+1) for v in x]
    if isinstance(x,set):return sorted([tidy(v,depth+1) for v in x],key=repr)
    if isinstance(x,np.ndarray):return tidy(x.tolist(),depth+1)
    if isinstance(x,np.generic):return tidy(x.item(),depth+1)
    if isinstance(x,Chem.Mol):return Chem.MolToSmiles(x)
    fp=sparse_fp(x)
    if fp is not None:return fp
    if type(x).__name__=='DataFrame':return tidy(x.to_dict(orient='records'),depth+1)
    if hasattr(x,'ToBitString'):return x.ToBitString()
    raise ValueError('输出类型 '+type(x).__name__+' 无法直接展示')
def failure(e):
    return dict(error=type(e).__name__+' · '+str(e).replace(folder,'<临时目录>')[:360])
def run(func,args,k,i):
    random.seed(42+i)
    np.random.seed(42+i)
    if k not in ('L2Q28','L2Q29','L2Q30','L4Q63'):return func(*args)
    ext={'L2Q28':'sdf','L2Q29':'pdb','L2Q30':'mol','L4Q63':'csv'}[k]
    dest=Path(folder)/('result'+str(i)+'.'+ext)
    if ext=='csv':
        inp=Path(folder)/('input'+str(i)+'.csv')
        with inp.open('w') as w:
            cw=csv.writer(w)
            cw.writerow(['SMILES']);cw.writerows([[s] for s in args[0]])
        func(str(inp),str(dest))
        with dest.open() as f:
            reader=csv.DictReader(f)
            return dict(header=reader.fieldnames,rows=list(reader))
    func(args[0],str(dest))
    mol=(Chem.SDMolSupplier(str(dest))[0] if ext=='sdf' else
        Chem.MolFromPDBFile(str(dest)) if ext=='pdb' else Chem.MolFromMolFile(str(dest)))
    return Chem.MolToSmiles(mol)
out=[]
with contextlib.redirect_stdout(Sink()),contextlib.redirect_stderr(Sink()):
    try:
        random.seed(42)
        np.random.seed(42)
        exec(compile(source,"<candidate>","exec"),space)
        func=space['level_function']
        for i,args in enumerate(argslist):
            try:
                value=tidy(run(func,args,data['task'],i))
                raw=json.dumps(value,ensure_ascii=False,allow_nan=False)
                if len(raw)>55000:out.append({'preview':raw[:5000]+'…','error':'输出过长，显示片段'})
                else:out.append(dict(value=value))
            except BaseException as e:out.append(failure(e))
    except BaseException as e:out=[failure(e)]*len(argslist)
print(json.dumps(out,ensure_ascii=False,allow_nan=False))
"""
)


# Compact display only. Do not pickle, invoke, or render a candidate's fitted
# estimator / image in the parent process. Such a summary cannot establish a pass.
SUMMARY = r"""
    if type(x).__module__.startswith('sklearn.'):
        return {'__object_summary__':type(x).__name__}
    if type(x).__module__.startswith('PIL.'):
        return {'__object_summary__':type(x).__name__,'size':list(x.size),'mode':x.mode}
"""


CLUSTER_SUMMARY = r"""
    if type(x).__module__.startswith('sklearn.cluster.') and type(x).__name__=='KMeans':
        return dict(__object_summary__='KMeans',n_clusters=tidy(x.n_clusters,depth+1),
                    labels_=tidy(getattr(x,'labels_',None),depth+1))
    if isinstance(x,dict):
        result={}
        for name,v in x.items():
            if name in ('fingerprints','fp_matrix','cluster_centers','centers') and isinstance(v,(list,tuple,np.ndarray)):
                a=np.asarray(v)
                if a.ndim==2 and a.size>1024:
                    result[name]=dict(__object_summary__='matrix',shape=list(a.shape))
                    continue
            result[str(name)]=tidy(v,depth+1)
        return result
"""


def execute(k, src, args, worker=None, *, rdkit_base=None, stage="P0", shape=None):
    if worker is None and k in {"L2Q19", "L2Q24"}:
        from .review_conformers import geometry_worker
        worker = geometry_worker()
    preview = worker is None and review_media.requested(k, src)
    if shape:
        actual, w = review_shapes.prepare(shape, args, worker or WORKER)
        if preview:
            w = review_media.prepare(w)
        return _execute(k, src, actual, w, rdkit_base=rdkit_base)
    if k in review_exports.FORMATS:
        return review_exports.replay(
            lambda w: _execute(k, src, args, w, rdkit_base=rdkit_base), worker or WORKER, k, src, stage
        )
    if preview:
        worker = review_media.prepare(WORKER)
    binding = review_binding.adapt(k, stage, src, args)
    if binding and binding.conversion:
        from evaluate.interfaces import preparation
        from textwrap import indent
        marker = "def run(func,args,k,i):\n"
        worker = worker or WORKER
        if worker.count(marker) != 1:
            raise ValueError("Missing typed input hook")
        worker = worker.replace(marker, marker + indent(preparation(binding.conversion), "    "))
    if (k, stage) in {("L5Q48", "P1"), ("L5Q59", "P2"), ("L5Q61", "P2")}:
        worker = (worker or WORKER).replace("if len(raw)>55000:", "if len(raw)>500000:")
    if binding and binding.mol_shape:
        _, worker = review_shapes.prepare(binding.mol_shape, binding.args, worker or WORKER)
    if k == "L2Q49":
        pos = "    if isinstance(x,dict):return"
        worker = (worker or WORKER).replace(pos, CLUSTER_SUMMARY + pos)
        if binding and binding.kwargs:
            worker = worker.replace("return func(*args)", f"return func(*args,**{binding.kwargs!r})")
    if binding and binding.dataframe:
        worker=(worker or WORKER).replace("def run(func,args,k,i):",
            "def run(func,args,k,i):\n    import pandas as pd\n    args=(pd.DataFrame(args[0]),*args[1:])")
    if (binding and k in ("L5Q55", "L2Q57")) or k in {"L5Q54","L5Q55","L5Q63"}:
        pos = "    raise ValueError('输出类型 '"
        worker = (worker or WORKER).replace(pos, SUMMARY + pos)
    libraries = [row[0] for row in args] if binding and binding.library else None
    return _execute(
        k, src, binding.args if binding else args, worker, rdkit_base=rdkit_base, libraries=libraries
    )


def _execute(k, src, args, worker, *, rdkit_base=None, libraries=None):
    import rdkit, sysconfig, shutil

    base = Path(rdkit.__file__).resolve().parents[1]
    if rdkit_base is not None:
        base = Path(rdkit_base).resolve(strict=True)
        if not (base / "rdkit" / "rdBase.so").is_file():
            raise ValueError("Missing RDKit runtime")
    lib = Path(sys.prefix).resolve() / "lib"
    site = Path(sysconfig.get_path("purelib")).resolve()

    def error(text):
        return [dict(error=text) for _ in args]

    with tempfile.TemporaryDirectory(dir="/private/tmp") as root:
        if not all(
            p.is_absolute() and all(x.isalnum() or x in "/. _-" for x in str(p))
            for p in (base, site, lib, Path(root))
        ):
            raise RuntimeError("invalid path")
        if libraries:
            for i, smiles in enumerate(libraries):
                (Path(root) / f"library{i}.smi").write_text("\n".join(smiles) + "\n", encoding="utf-8")
        if k in ("L2Q31", "L2Q32", "L2Q33"):
            material = []
            for (a,) in args:
                p = Path(a).resolve()
                if p.parent != seal.ROOT / "evaluate/inputs":
                    raise ValueError("unexpected input")
                shutil.copyfile(p, Path(root) / p.name)
                material.append((str(Path(root) / p.name),))
            args = material
        env = dict(
            OMP_NUM_THREADS="1",
            OPENBLAS_NUM_THREADS="1",
            VECLIB_MAXIMUM_THREADS="1",
            MKL_NUM_THREADS="1",
            HOME=root,
            MPLBACKEND="Agg",
            MPLCONFIGDIR=root,
            TMPDIR=root,
            NUMBA_CACHE_DIR=root,
        )
        try:
            proc = subprocess.run(
                [
                    sys.executable,
                    "-I",
                    "-B",
                    "-S",
                    "-c",
                    worker or WORKER,
                    str(base),
                    str(lib),
                    str(site),
                    root,
                ],
                env=env,
                cwd=root,
                input=encode(dict(task=k, args=repr(args), code=src)),
                timeout=14,
                stdout=subprocess.PIPE,
                stderr=subprocess.DEVNULL,
            )
        except subprocess.TimeoutExpired:
            return error('Isolated process exceeded 14 seconds without a complete result')
        if proc.returncode:
            return error('Process terminated unexpectedly · ' + str(proc.returncode))
        try:
            out = json.loads(proc.stdout)
            if len(out) != len(args) or any(
                not isinstance(z, dict) or not ("error" in z or "value" in z) for z in out
            ):
                raise ValueError()
            for row in out:
                if isinstance(row.get("error"), str):
                    row["error"] = english_error(row["error"])
            return out
        except (TypeError, ValueError, RecursionError):
            return error('Unparseable result')


def check():
    seal.verify()
    assert sys.platform == "darwin" and rdBase.rdkitVersion == "2025.03.3"
    for code, mode in [
        ("from rdkit import Chem\ndef level_function(x):return Chem.MolFromSmiles(x).GetNumAtoms()", 3),
        ("def level_function(x):return open('/Users/denied','w')", "PermissionError"),
        (
            "import socket\ndef level_function(x):return socket.socket().connect(('127.0.0.1',9))",
            "PermissionError",
        ),
        ("import os\ndef level_function(x):return os.listdir('/Users')", "PermissionError"),
        (
            "import subprocess\ndef level_function(x):return subprocess.run(['/usr/bin/true'])",
            "PermissionError",
        ),
        ("def level_function(x):return False", False),
    ]:
        got = execute("test", code, [("CCO",)])[0]
        if got.get("value") != mode and not got.get("error", "").startswith(str(mode)):
            raise RuntimeError(("control failed", mode, got))
    print("Isolation controls passed", flush=True)


def auto(k, stage, card, rows):
    """Require a complete current-turn match. Zero and False are valid results."""
    if stage not in {"P0", "P1", "P2"} or card["pending"]:
        return False
    examples = card["examples"]
    if not examples or len(examples) != len(rows):
        return False
    for (_, expected), row in zip(examples, rows):
        value = row.get("value")
        if "error" in row or value is None or expected is None or not equal(value, expected):
            return False
    # An expected empty set of hits is legitimate, but never pass an entirely empty run.
    return any(not isinstance(r["value"], (list, dict, str)) or bool(r["value"]) for r in rows)


def test(job, *, shape=None):
    desc, card, body = job
    k, s = desc["task"], desc["turn"]
    if s == "chemistry":
        return desc["id"], dict(rows=[dict(value=body["answer"])], source="direct", auto=False)
    args = cases(k, 42, s)
    if not card["pending"] and primitive(args) != [a for a, b in card["examples"]]:
        raise ValueError("different fixtures " + k)
    src = body["answer"] if s == "P0" else extract_code(body["answer"])
    source = s

    def reason(code):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                tree = ast.parse(code)
                compile(tree, "<candidate>", "exec")
            if any(isinstance(n, ast.FunctionDef) and n.name == "level_function" for n in tree.body):
                return ""
            return 'No standalone top-level level_function'
        except (ValueError, SyntaxError, RecursionError, OverflowError) as e:
            return 'Compilation failed · ' + str(e)[:140]

    why = reason(src) if src.strip() else 'No executable content'
    if why and s != "P0":
        for m in reversed(range(len(body["history"]))):
            previous = extract_code(body["history"][m])
            if not reason(previous):
                src = previous
                source = "P" + str(m)
                break
    if why and source == s:
        return desc["id"], dict(rows=[], reason=why, source=s, auto=False)
    binding = review_binding.adapt(k, s, src, args)
    rows = execute(k, src, args, stage=s, shape=shape)
    for arg, row in zip(args, rows):
        if method := review_fingerprints.check(k, s, arg, row.get("value")):
            row["fingerprint_check"] = method
    try:
        eligible = source == s and auto(k, s, card, rows)
        for n, r in enumerate(rows):
            if "value" in r and not card["pending"]:
                r["matches"] = equal(r["value"], card["examples"][n][1])
    except (ValueError, TypeError, OverflowError, RecursionError):
        eligible = False
    rec = dict(rows=rows, source=source, auto=eligible)
    if shape:
        if binding:
            raise ValueError("Two distinct interfaces")
        rec["shape"] = shape
        rec["binding"] = dict(note=review_shapes.TEXT[shape.split(":")[0]], comparable=True)
        rec["calls"] = review_shapes.describe(args, shape, rows)
    if binding:
        rec["binding"] = binding.info()
        rec["calls"] = binding.calls()
        if any(b'"__object_summary__"' in encode(r.get("value")) for r in rows):
            rec["binding"].update(summary=True, comparable=False)
        if not rec["binding"]["comparable"]:
            rec["auto"] = False
            for row in rows:
                row.pop("matches", None)
    elif all(
        "level_function()" in row.get("error", "") and "positional argument" in row["error"] for row in rows
    ):
        rec["unbound"] = review_binding.missing_input(k, src) or 'The examples do not fit this signature directly.'
    if not binding and k in {"L5Q54","L5Q55","L5Q63"} and any(b'"__object_summary__"' in encode(r.get("value")) for r in rows):
        rec["binding"]=dict(note='Fitted objects show their type only. Predictions and metrics are separate.',summary=True,comparable=False)
        rec["auto"]=False
        for r in rows:r.pop("matches",None)
    if k in review_exports.FORMATS:
        rec["export_revision"] = review_exports.REVISION
    if source != s:
        rec["reason"] = why
    if card["pending"]:
        rec["inputs"] = primitive(binding.args if binding and k in {"L5Q10","L5Q58"} and s == "P0" else args)
    from audit import review_hydrogens
    review_hydrogens.annotate(k, rec, card)
    return desc["id"], rec


# Worker source is part of the archived evidence signature. Localize errors after decoding.
def english_error(message):
    for source, english in {
        '<临时目录>': '<temporary directory>',
        '结构超过显示深度': 'Display nesting limit exceeded',
        '非有限值': 'Nonfinite value',
        '输出类型 ': 'Output type ',
        ' 无法直接展示': ' cannot be displayed directly',
        '输出过长，显示片段': 'Preview of long output',
    }.items():
        message = message.replace(source, english)
    return message
