"""Adapt molecular export calls in the isolated review worker, before comparing answers."""

import ast

FORMATS = {"L2Q28": "sdf", "L2Q29": "pdb", "L2Q30": "mol"}
REVISION = "molecule-export-1"


def interfaces(code, stage):
    """Choose one contract for the whole batch. P1 explicitly supplies SMILES and a path."""
    if stage != "P0":
        return ["smiles_path"]
    tree = ast.parse(code)
    f = next((n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "level_function"), None)
    if not f:
        return ["smiles_path"]
    args = f.args.posonlyargs + f.args.args
    required = len(args) - len(f.args.defaults)
    name = args[0].arg if args else ""
    body = ast.unparse(f)
    keys = {n.value for n in ast.walk(f) if isinstance(n, ast.Constant) and isinstance(n.value, str)}
    if len(args) == 1 and not f.args.vararg and {"molecule", "output_path"} <= keys:
        styles = ["dict"]
    elif (
        len(args) == 1
        and not f.args.vararg
        and any(
            isinstance(n, ast.Assign)
            and isinstance(n.value, ast.Name)
            and n.value.id == name
            and isinstance(n.targets[0], (ast.Tuple, ast.List))
            and len(n.targets[0].elts) == 2
            for n in ast.walk(f)
        )
    ):
        styles = ["pair"]
    else:
        styles = ["path"] if len(args) >= 2 or f.args.vararg else []
        if required <= 1:
            styles.append("default")
    mol_first = "MolFromSmiles" not in body and ("mol" in name.lower() or "Chem.Mol" in body)
    kinds = ["mol", "smiles"] if mol_first else ["smiles", "mol"]
    return [kind + "_" + style for style in styles for kind in kinds]


def typed_call(smiles, suffix, index, mode):
    kind, style = mode.split("_")
    val = f"Chem.MolFromSmiles({smiles!r})" if kind == "mol" else repr(smiles)
    typ = "Mol" if kind == "mol" else "str"
    path = f"str(tmpdir / 'result{index}.{suffix}')"
    if style == "default":
        types, arg = [typ], val
    elif style == "dict":
        types, arg = ["dict"], "{'molecule': " + val + ", 'output_path': " + path + "}"
    elif style == "pair":
        types, arg = ["tuple"], f"({val}, {path})"
    else:
        types, arg = [typ, "str"], f"{val}, {path}"
    return {"types": f'{len(types)} arguments · ' + ", ".join(types), "text": f"level_function({arg})"}


# Run after sandbox_init. Each example gets a new working directory, so a fixed
# filename from a previous sample can never count as a successful export.
EXPORT = r"""
def run(func,args,k,i):
    random.seed(42+i)
    np.random.seed(42+i)
    ext=export_ext
    kind,style=export_mode.split('_')
    root=Path(folder)/('case'+str(i))
    root.mkdir()
    dest=root/('result'+str(i)+'.'+ext)
    mol=Chem.MolFromSmiles(args[0]) if kind=='mol' else args[0]
    inputs={'path':(mol,str(dest)), 'default':(mol,), 'pair':((mol,str(dest)),),
            'dict':({'molecule':mol,'output_path':str(dest)},)}[style]
    observed.clear()
    observed['mode']=export_mode
    def watch(frame,event,arg):
        if frame.f_code.co_filename!='<candidate>':return None
        if event=='exception':
            observed['caught']=failure(arg[1])['error'].replace(str(root),'tmpdir')
        return watch
    os.chdir(root)
    prev=sys.gettrace()
    try:
        if not prev:sys.settrace(watch)
        observed['returned_none']=func(*inputs) is None
    finally:
        sys.settrace(prev)
        os.chdir(folder)
    target=dest
    if not dest.exists() and not dest.is_symlink():
        if strict_path:raise ValueError('Missing file at requested path '+dest.name)
        found=[]
        for parent,dirs,files in os.walk(root,followlinks=False):
            for name in files:
                if name.lower().endswith('.'+ext):
                    found.append(Path(parent)/name)
                    if len(found)>1:
                        observed['ambiguous']=True
                        raise ValueError('Multiple files have the requested extension')
        if not found:
            observed['missing']=True
            raise ValueError('No output file with extension .'+ext+' file')
        target=found[0]
    observed.pop('caught',None)
    observed['file']=str(target.relative_to(root))[:180]
    observed['default']=style=='default' or target!=dest
    if (target.is_symlink() or not target.is_file() or not target.resolve().is_relative_to(root)
            or not 0<target.stat().st_size<=2_000_000):
        raise ValueError('Expected a nonempty regular file within the isolated folder and size limit')
    if ext=='sdf':
        records=Chem.SDMolSupplier(str(target))
        if len(records)!=1:raise ValueError('Expected one SDF record')
        parsed=records[0]
    elif ext=='pdb':parsed=Chem.MolFromPDBFile(str(target))
    else:parsed=Chem.MolFromMolFile(str(target))
    if parsed is None:raise ValueError('Cannot parse .'+ext+' file')
    return Chem.MolToSmiles(parsed)
observed={}
"""


def worker_for(worker, suffix, mode, stage):
    start = worker.index("def run(func,args,k,i):")
    end = worker.index("\nout=[]", start)
    # Preserve the trace / null diagnostic hooks inserted after the original run().
    tail = worker.index("    return Chem.MolToSmiles(mol)\n", start) + len(
        "    return Chem.MolToSmiles(mol)\n"
    )
    assert tail <= end + 1
    config = f"export_ext={suffix!r}\nexport_mode={mode!r}\nstrict_path={stage != 'P0'!r}\n"
    worker = worker[:start] + config + EXPORT + worker[tail:]
    return worker.replace(
        "            except BaseException as e:out.append(failure(e))",
        '            except BaseException as e:out.append(failure(e))\n            out[-1]["export"]=dict(observed)',
    )


def replay(run, worker, task, source, stage):
    """Retry only unsupported interfaces. Never inspect reference values or switch per example."""
    first = None
    for mode in interfaces(source, stage):
        rows = run(worker_for(worker, FORMATS[task], mode, stage))
        if first is None:
            first = rows
        if not all(
            r.get("export", {}).get("missing")
            or (
                "export" in r
                and r.get("error", "").startswith(("TypeError ·", "ArgumentError ·", "AttributeError ·"))
            )
            for r in rows
        ):
            return rows
    return first
