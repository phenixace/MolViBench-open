"""Export the model-visible messages as JSON Lines. No API calls."""
import argparse
import csv
import json
from pathlib import Path

if __package__:
    from .generation_prompts import get_system_prompt, initial_request
else:
    from generation_prompts import get_system_prompt, initial_request

QUESTIONS = Path(__file__).resolve().parent / "data" / "questions_v2"


def read(filename):
    with (QUESTIONS / filename).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, strict=True))


def messages(stage="P0", lang="en", history=None, task=None, *, paired=False):
    """Provide the system message, previous visible turns and the current request."""
    if lang not in {"en", "cn"} or stage not in {"P0", "P1", "P2"}:
        raise ValueError("Unknown language or turn")
    system = get_system_prompt(lang)
    turns = {"P0": {r["task_id"]: r["p0_"+lang] for r in read("active.csv")},
             "P1": {}, "P2": {}}
    for row in read("followups.csv"):
        if row["status"] == "active":
            turns[row["stage"]][row["task_id"]] = row[lang]
    if task and task not in turns[stage]:
        raise ValueError(f"Unknown or inactive request {task} at {stage}")
    keys = [task] if task else turns[stage]
    if paired:
        if task or stage != "P0":
            raise ValueError("Use --paired for initial requests without --task")
        qa = QUESTIONS.parents[1] / "audit/v2/transfer_pilot/chemistry.jsonl"
        with qa.open(encoding="utf-8") as stream:
            keys = dict.fromkeys(json.loads(line)["task_id"] for line in stream)
    for key in keys:
        conversation = [dict(role="system", content=system)]
        for which in turns:
            text = turns[which][key]
            conversation.append(dict(role="user", content=initial_request(text, lang) if which == "P0" else text))
            if which == stage:
                break
            reply = (history or {}).get((key, which))
            if not isinstance(reply, str):
                raise ValueError(f"Missing visible assistant reply for {key} at {which}")
            conversation.append(dict(role="assistant", content=reply))
        yield dict(task_id=key, stage=stage, messages=conversation)


def read_history(path):
    history = {}
    if path:
        for line in path.read_text(encoding="utf-8").splitlines():
            row = json.loads(line)
            key = row["task_id"], row["stage"]
            if key in history or not isinstance(row["answer"], str):
                raise ValueError(f"Duplicate or malformed answer for {key}")
            history[key] = row["answer"]
    return history


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=["P0", "P1", "P2"], default="P0")
    subset = parser.add_mutually_exclusive_group()
    subset.add_argument("--task")
    subset.add_argument("--paired", action="store_true", help="Select the coding tasks paired with chemistry QA")
    parser.add_argument("--lang", choices=["en", "cn"], default="en")
    parser.add_argument("--history", type=Path, help="JSONL from one configuration and one run")
    args = parser.parse_args()
    if args.paired and args.stage != "P0":
        parser.error("--paired requires P0")
    records = list(messages(args.stage, args.lang, read_history(args.history), args.task, paired=args.paired))
    for record in records:
        print(json.dumps(record, ensure_ascii=False))
