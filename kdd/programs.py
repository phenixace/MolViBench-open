"""Read candidate programs as data. No candidate code is imported or run."""
import argparse
import csv
import gzip
import hashlib
import json
import sys
from pathlib import Path

RESULTS = Path(__file__).resolve().parent / "results"


def key(row):
    return row["scope"], row["configuration"], row["task_id"]


def programs(path=RESULTS / "programs.jsonl.gz"):
    """Yield source records keyed by the same three fields as coding outcomes."""
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            record = json.loads(line)
            code = record["code"]
            digest = None if code is None else hashlib.sha256(code.encode("utf-8")).hexdigest()
            if record["sha256"] != digest:
                raise ValueError(f"Source checksum mismatch for {key(record)}")
            yield record


def verify():
    """Match the archive to the outcome table, including missing programs."""
    with (RESULTS / "outcomes.csv").open(encoding="utf-8-sig", newline="") as stream:
        expected = [key(row) for row in csv.DictReader(stream) if row["scope"] != "chemistry"]
    codes = {}
    for record in programs():
        k = key(record)
        if k in codes:
            raise ValueError(f"Duplicate source record for {k}")
        codes[k] = record["sha256"]
    if len(codes) != len(expected) or codes.keys() != set(expected):
        raise ValueError("Program and outcome keys differ")
    return len(codes), sum(value is not None for value in codes.values())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scope", default="P0", help="Scope in outcomes.csv (default P0)")
    parser.add_argument("--model", help="Configuration identifier in outcomes.csv")
    parser.add_argument("--task", help="Task identifier, e.g. L2Q24")
    parser.add_argument("--verify", action="store_true", help="Verify keys and checksums")
    args = parser.parse_args()
    if args.verify:
        total, available = verify()
        print(f"Verified {total} records, {available} with source text.")
        return
    if not args.model or not args.task:
        parser.error("Supply --model and --task or use --verify")
    wanted = (args.scope, args.model, args.task)
    for record in programs():
        if key(record) == wanted:
            if record["code"] is None:
                parser.exit(1, f"No program for {wanted} ({record['status']}).\n")
            if record["status"] == "inherited":
                print(f"Using the program from {record['source_stage']}.", file=sys.stderr)
            sys.stdout.buffer.write(record["code"].encode("utf-8"))
            return
    parser.error(f"No coding record for {wanted}")


if __name__ == "__main__":
    main()
