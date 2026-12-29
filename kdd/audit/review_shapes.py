"""Additional input forms for an otherwise entirely null run. Never choose by score."""

import ast
import re
from evaluate.catalog import prompt

TEXT = {
    "sdf": 'Wrote the supplied SDF text to a temporary file and passed its path',
    "patterns": 'Passed named alerts as a SMARTS list in order',
    "groups": 'Passed R-groups by site index',
    "expand": 'Passed three separate R-group sets by site index',
    "reactants": 'Combined reactants in dot-separated SMILES',
    "mols": 'Parsed the input SMILES into the required RDKit Mol',
    "mollist": 'Converted SMILES to RDKit Mol objects in input order',
    "conformer": 'Created one unoptimized 3D conformer with AddHs and EmbedMultipleConfs. Seed is 42 plus the zero-based example index.',
}


def plan(k, stage, src, args):
    from evaluate.interfaces import resolve
    if resolve(k, stage, src, args):
        return
    if not args:
        return
    f = next(
        (n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == "level_function"),
        None,
    )
    if not f:
        return
    names = [p.arg for p in f.args.posonlyargs + f.args.args]
    if len(names) < len(args[0]):
        return
    if k == "L4Q64" and stage == "P0" and names and not re.search(r"text|block|content", names[0], re.I):
        return "sdf"
    if k == "L5Q18" and stage == "P0":
        return "patterns"
    if k in ("L2Q65", "L4Q72") and len(args[0]) == 2:
        if k == "L4Q72" and len(names) >= 4 and re.search("r1|group_?1", names[1], re.I):
            return "expand"
        if re.search(r"isinstance\(" + names[1] + r",\s*dict\)", src) and "list" not in names[1]:
            return
        return "groups"
    if k == "L3Q22" and stage == "P0" and ("split(" in src or "MolFromSmiles(" in src):
        return "reactants"
    if stage != "P0" or "smiles" in prompt(k, stage=stage)[0].lower():
        return
    if k in ("L2Q47", "L2Q48") and not re.search(r"MolFromSmiles\(\s*mol\s*\)", src):
        if re.search(r"isinstance\(mol,\s*Chem.Mol\)|MolToSmiles\(mol\)\s+for mol in", src):
            return "mollist"
    # Only convert actual molecule arguments explicitly used as such.
    from rdkit import Chem

    indices = []
    for j, name in enumerate(names[: len(args[0])]):
        if not all(isinstance(a[j], str) and len(a[j]) < 600 for a in args):
            continue
        ref = r"\b" + re.escape(name) + r"\b"
        if re.search(r"(?:MolFromSmiles|MolFromSmarts|MolFromMolBlock)\(\s*" + ref, src):
            continue
        if not (
            re.search(r"isinstance\(\s*" + ref + r",\s*(?:[a-zA-Z_.]+\.)?Mol\s*\)", src)
            or re.search(ref + r"\.Get(?:NumAtoms|Atoms|Bonds|NumBonds|Conformers?)\(", src)
            or (k == "L1Q14" and re.search(r"MolToSVG\(\s*" + ref, src))
        ):
            continue
        if all(Chem.MolFromSmiles(a[j]) is not None for a in args):
            indices.append(j)
    if (
        indices == [0]
        and k in ("L2Q20", "L2Q21", "L2Q22")
        and "EmbedMolecule" not in src
        and "EmbedMultipleConfs" not in src
    ):
        return "conformer"
    if indices:
        return "mols:" + ",".join(map(str, indices))


def convert(row, mode, i):
    if mode == "patterns":
        return (row[0], list(row[1].values()))
    if mode in ("groups", "expand"):
        groups = [row[1][key] for key in sorted(row[1], key=int)]
        return (row[0], groups) if mode == "groups" else (row[0], *groups)
    if mode == "reactants":
        return (".".join(row[0]), row[1])
    return row


def indices(mode):
    return {int(x) for x in mode.split(":")[1].split(",")} if mode.startswith("mols:") else set()


def describe(args, mode, rows):
    calls = []
    for i, row in enumerate(args):
        values = convert(row, mode, i)
        if mode == "mollist":
            calls.append(dict(types='1 argument · list[Mol]',
                              text=f"level_function([Chem.MolFromSmiles(s) for s in {row[0]!r}])"))
            continue
        names = ["Mol" if j in indices(mode) else type(x).__name__ for j, x in enumerate(values)]
        text = [f"Chem.MolFromSmiles({x!r})" if j in indices(mode) else repr(x) for j, x in enumerate(values)]
        if mode == "sdf":
            text = [f"str(tmpdir / 'case{i}' / 'input.sdf')"]
        if mode == "conformer":
            calls.append(
                dict(
                    types='1 argument · Mol',
                    text=f'level_function(mol_3d)  # {row[0]!r} · seed={42 + i} · unoptimized',
                )
            )
            continue
        calls.append(
            dict(
                types=f'{len(text)} arguments · ' + ", ".join(names),
                text="level_function(" + ", ".join(text) + ")",
            )
        )
    return calls


FILE_RUN = r"""
    root=Path(folder)/('case'+str(i))
    root.mkdir()
    inp=root/'input.sdf'
    inp.write_text(args[0],encoding='utf-8')
    os.chdir(root)
    try:
        value=func(str(inp))
    finally:
        os.chdir(folder)
    paths=[p for p in root.iterdir() if p!=inp and not p.is_symlink() and p.is_file() and 0<p.stat().st_size<=2000000]
    if len(paths)==1:
        p=paths[0]
        if p.suffix.lower()=='.sdf':
            mols=list(Chem.SDMolSupplier(str(p)))
            if mols and all(m is not None for m in mols):
                return dict(file=p.name,smiles=[Chem.MolToSmiles(m) for m in mols])
        if p.suffix.lower()=='.csv':
            with p.open(encoding='utf-8-sig') as f:return dict(file=p.name,rows=list(csv.DictReader(f)))
    if isinstance(value,(str,Path)):return str(value).replace(str(root),'tmpdir')
    return value
"""


def prepare(mode, args, worker):
    if mode == "two_mol_lists":
        marker = "    if k not in ('L2Q28'"
        line = "    args=tuple([Chem.MolFromSmiles(s) for s in seq] for seq in args)\n"
        return args, worker.replace(marker, line + marker)
    if mode == "mollist":
        marker = "    if k not in ('L2Q28'"
        line = "    args=([Chem.MolFromSmiles(s) for s in args[0]],*args[1:])\n"
        return args, worker.replace(marker, line + marker)
    if mode == "conformer":
        marker = "    if k not in ('L2Q28'"
        embed = """    from rdkit.Chem import AllChem
    m=Chem.AddHs(Chem.MolFromSmiles(args[0]))
    if len(AllChem.EmbedMultipleConfs(m,numConfs=1,randomSeed=42+i,numThreads=1))!=1:
        raise ValueError('Cannot embed the input conformer')
    args=(m,)
"""
        return args, worker.replace(marker, embed + marker)
    if mode == "sdf":
        return args, worker.replace("    if k not in ('L2Q28'", FILE_RUN + "\n    if k not in ('L2Q28'")
    if mode.startswith("mols:"):
        marker = "    if k not in ('L2Q28'"
        line = f"    args=tuple(Chem.MolFromSmiles(x) if j in {sorted(indices(mode))!r} else x for j,x in enumerate(args))\n"
        return args, worker.replace(marker, line + marker)
    return [convert(a, mode, i) for i, a in enumerate(args)], worker
