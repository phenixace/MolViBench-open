"""Describe a call and the types of its arguments."""

from pathlib import Path

from audit.v2.review_outputs import cases
from audit.v2.review_exports import FORMATS, typed_call


def describe(args, kwargs=None, *, mol_indices=()):
    kwargs = kwargs or {}
    types = ", ".join("Mol" if j in mol_indices else type(a).__name__
                     for j,a in enumerate((*args, *kwargs.values())))
    parts = [repr(a) for a in args] + [f"{k}={v!r}" for k, v in kwargs.items()]
    for j in mol_indices:
        parts[j] = f"Chem.MolFromSmiles({args[j]!r})"
    text = "level_function(" + ", ".join(parts) + ")"
    return dict(types=str(len(parts)) + ' arguments' + (" · " + types if types else ""), text=text)


def typed(k, s, rows=None):
    calls = []
    for i, args in enumerate(cases(k, 42, s)):
        if k in FORMATS:
            info = rows[i].get("export", {}) if rows else {}
            calls.append(typed_call(args[0], FORMATS[k], i, info.get("mode", "smiles_path")))
            continue
        if k == "L4Q63":
            calls.append(
                dict(
                    types='2 arguments · str, str',
                    text=(f"level_function(str(tmpdir / 'input{i}.csv'), str(tmpdir / 'result{i}.csv'))"),
                )
            )
            continue
        if k in ("L2Q31", "L2Q32", "L2Q33"):
            args = ['<example directory>/' + Path(args[0]).name]
        calls.append(describe(args))
    return calls
