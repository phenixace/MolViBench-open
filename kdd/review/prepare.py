"""Build a local review deck from runner evidence without invoking candidate code."""
import argparse
from base64 import b64encode
from io import BytesIO
import json
from functools import lru_cache
from pathlib import Path
import sys
from secrets import token_hex

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from evaluate.v2.catalog import TASKS, prompt
from evaluate.v2.checks import primitive
from evaluate.v2.runner import witness


@lru_cache(maxsize=16)
def examples(key, stage, seed):
    inputs, refs = witness(key, stage, seed)
    return [(primitive(args), ref) for args, ref in zip(inputs, refs, strict=True)]


@lru_cache(maxsize=256)
def structure(value):
    """Try a small, single-line string as SMILES for display only."""
    from rdkit import Chem, rdBase
    from rdkit.Chem import Draw

    if not 2 <= len(value) <= 350 or any(c.isspace() for c in value):
        return None
    with rdBase.BlockLogs():
        try:
            mol = Chem.MolFromSmiles(value)
            if mol is None or not 1 <= mol.GetNumAtoms() <= 100:
                return None
            image = Draw.MolToImage(mol, size=(340, 166))
            data = BytesIO()
            image.save(data, format="PNG")
            return b64encode(data.getvalue()).decode("ascii")
        except (ValueError, RuntimeError, ImportError, OSError):
            return None


def prepare(row, structures=False):
    key, stage, seed = row["key"], row["stage"], row["seed"]
    question = TASKS[key]
    if stage not in ("P0", "P1", "P2") or type(seed) is not int:
        raise ValueError("Invalid stage or seed")
    turns = prompt(key, "en", stage)
    if row.get("en") != turns or not row.get("executable") or not row["cases"]:
        raise ValueError("Expected complete runner evidence and matching prompts")
    if not isinstance(row["code"], str):
        raise ValueError("Expected program text")
    pending = stage < question["goal_stage"]
    refs = [] if pending else examples(key, stage, seed)
    records = []
    for i, source in enumerate(row["cases"]):
        case = {field: source[field] for field in ("args", "output")}
        for field in ("repeat", "previous"):
            if field in source:
                case[field] = source[field]
        # Seed offsets depend on position. Do not align by input alone.
        if i < len(refs) and json.dumps(refs[i][0], sort_keys=True) == json.dumps(case["args"], sort_keys=True):
            case["reference"] = refs[i][1]
        if structures:
            images = []
            for pos, value in enumerate(case["args"][:4], 1):
                if isinstance(value, str) and (png := structure(value)):
                    images.append(dict(argument=pos, png=png))
            if images:
                case["images"] = images
        records.append(case)
    return dict(id=token_hex(12), key=key, stage=stage, openness=question["openness"],
                en=turns, code=row["code"], cases=records, await_preference=pending)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--structures", action="store_true", help="Include PNG previews of SMILES arguments")
    args = parser.parse_args()
    rows = []
    with args.evidence.open(encoding="utf-8") as source:
        for i, line in enumerate(source, 1):
            try:
                rows.append(prepare(json.loads(line), args.structures))
            except Exception as exc:
                raise ValueError(f"Cannot prepare evidence on line {i}: {exc}") from exc
    if not rows:
        raise ValueError("No complete executions")
    body = "".join(json.dumps(r, allow_nan=False, ensure_ascii=False) + "\n" for r in rows)
    with args.out.open("x", encoding="utf-8") as target:
        target.write(body)
    print(f"Prepared {len(rows)} submissions")


if __name__ == "__main__":
    main()
