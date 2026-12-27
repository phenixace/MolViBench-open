import argparse
import json
from pathlib import Path

from .catalog import ACTIVE, TURNS
from .runner import evaluate


def main():
    parser = argparse.ArgumentParser(description="Offline v2 evaluation of trusted local programs only")
    parser.add_argument("folder", type=Path, help="Directory containing P0/level1/temp1.py etc.")
    parser.add_argument("--stage", choices=["P0", "P1", "P2"], default="P0")
    parser.add_argument("--task", action="append", help="Original task ID, repeatable")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--timeout", type=int, default=30)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--evidence", type=Path, help="New private JSONL of executable programs for review"
    )
    parser.add_argument("--run-id", help="Unique generation run name, including configuration and seed")
    args = parser.parse_args()
    if args.evidence and (
        not args.run_id or args.evidence.exists() or args.evidence.resolve() == args.out.resolve()
    ):
        parser.error("Supply --run-id and a new evidence path different from --out")
    tasks = args.task or [k for k in ACTIVE if args.stage == "P0" or (k, args.stage) in TURNS]
    records = [] if args.evidence else None
    result = evaluate(
        args.folder, args.stage, tasks, args.seed, args.timeout, evidence=records, run_id=args.run_id
    )
    if records is not None:
        with args.evidence.open("x", encoding="utf-8") as f:
            for record in records:
                f.write(json.dumps(record, ensure_ascii=False, allow_nan=False) + "\n")
        print("Reviewable programs", len(records), "of", len(tasks))
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print("All", result["summary"])
    print("Specified", result["specified"])


if __name__ == "__main__":
    main()
