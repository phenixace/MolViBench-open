"""Run MolViBench with supplied evidence or local programs. Does not issue API requests."""

import contextlib
import csv
import hashlib
import io
import json
import os
from collections import Counter
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory

from evaluate.executor import execute_function_subprocess

from . import scaffold_controls
from .artifacts import run_export
from .catalog import EDITION, TASKS, cases, prompt
from .checks import Verdict, combine, equal, fail, judge, primitive, unknown
from .chemistry import canon
from .fixtures import STEREO_TASKS, has_stereo_pairs
from .references import reference


@contextlib.contextmanager
def scratch():
    old = Path.cwd()
    with TemporaryDirectory() as tmp:
        try:
            os.chdir(tmp)
            yield
        finally:
            os.chdir(old)


def witness(key, stage, seed):
    inputs = cases(key, seed, stage)
    with scratch():
        outputs = [
            primitive(reference(key, deepcopy(args), stage, seed + i)) for i, args in enumerate(inputs)
        ]
    if not outputs or all(v is None for v in outputs):
        raise ValueError(f"No witness for {key}")
    json.dumps(outputs, allow_nan=False)
    return inputs, outputs


def assess(key, stage, inputs, refs, observed, previous=None, repeats=None, *,
           fit_events=None, generic_controls=None):
    """A task is a conjunction of checks. Unverified observations remain in N."""
    prompt(key, stage=stage)
    if len(inputs) != len(refs) or len(inputs) != len(observed) or not inputs:
        raise ValueError("Incomplete evidence")
    if any(x is not None and len(x) != len(inputs) for x in (previous, repeats, fit_events)):
        raise ValueError("Incomplete prior or replication evidence")
    results = []
    for i, (args, ref, value) in enumerate(zip(inputs, refs, observed)):
        if isinstance(value, Verdict):
            result = value
        else:
            result = judge(key, stage, args, value, ref)
            if fit_events is not None and result.state != "fail":
                result = Verdict(*scaffold_controls.verify_trace(key, stage, args, value, fit_events[i]))
        if result.state == "pass" and key == "L5Q37" and stage != "P0":
            if stage == "P1":
                if previous is None or not isinstance(previous[i], dict) or "groups" not in previous[i]:
                    result = unknown("cannot confirm preservation of the previous partition")
                elif judge(key, "P0", args, previous[i], ref).state != "pass":
                    result = unknown("previous answer does not establish a valid partition")
                elif signature(previous[i]) != signature(value):
                    result = fail("changed the original grouping or representatives")
            if stage == "P2":
                if repeats is None:
                    result = unknown("replication evidence missing")
                elif isinstance(repeats[i], Verdict):
                    result = repeats[i]
                else:
                    repeat = judge(key, stage, args, repeats[i], ref)
                    if repeat.state != "pass":
                        result = repeat
                    elif set(signature(value)) != set(signature(repeats[i])):
                        result = fail("unstable partition")
        results.append(result)
    index = scaffold_controls.generic_probe_index(key, stage, inputs, observed, fit_events)
    if index is not None and results[index].state == "unverified":
        results[index] = Verdict(*scaffold_controls.check_generic_controls(
            inputs, observed, fit_events, index, generic_controls
        ))
    summary = combine(results)
    if summary.state == "pass":
        if key in STEREO_TASKS and not has_stereo_pairs(stage, inputs):
            summary = unknown("missing stereoisomer controls")
        elif not scaffold_controls.has_controls(key, stage, inputs):
            summary = unknown("missing repeated-scaffold controls")
        elif key == "L2Q35" and len({canon(s) for s in observed}) < 2:
            summary = unknown("no variation across seeds")
        elif all(v is None or v == [] or v == {} or v == "" for v in observed):
            summary = unknown("no nonempty witness in selected cases")
        elif len(observed) < 2 or all(equal(primitive(v), primitive(observed[0])) for v in observed[1:]):
            summary = unknown("constant response needs discriminating evidence")
    return {
        "task_id": key,
        "stage": stage,
        "openness": TASKS[key]["openness"],
        **vars(summary),
        "checks": [vars(v) for v in results],
    }


def signature(value):
    return {frozenset(g["members"]): g["representative"] for g in value["groups"]}


def run_case(program, key, args, timeout, seed, *, dataframe=False, conversion=""):
    """Only for locally trusted code. A subprocess is not a security boundary."""

    def call(values):
        result = execute_function_subprocess(
            str(program), "level_function", values, {}, timeout, seed=seed,
            task_id=key, dataframe=dataframe, conversion=conversion
        )
        if not result["success"]:
            if result.get("timeout"):
                return Verdict("infra", "timeout requires review")
            err = result.get("error", "")
            if "ModuleNotFoundError" in err:
                return Verdict("infra", "dependency unavailable")
            if "positional argument" in err or "unexpected keyword" in err:
                return unknown("interface mismatch")
            return fail("program execution failed")
        return result["output"]

    events = []

    def invoke(values):
        value = call(values)
        if isinstance(value, Verdict):
            events.append(value)
        return value

    try:
        result = run_export(key, args, invoke)
    except (ValueError, OSError, csv.Error):
        return events[0] if events else fail("invalid export")
    return events[0] if events else result


def report(rows):
    counts = Counter(r["state"] for r in rows)
    p, f, u, i = (counts[name] for name in ("pass", "fail", "unverified", "infra"))
    n = p + f + u
    if n + i != len(rows):
        raise ValueError("Unknown state")
    return dict(
        total=len(rows),
        eligible=n,
        passed=p,
        failed=f,
        unverified=u,
        infrastructure=i,
        lower=p / n if n else None,
        upper=(p + u) / n if n else None,
    )


def review_record(row, code, inputs, observed, previous, repeats, seed, run_id):
    """Record complete executions only. Never serialize the reference or a Verdict as output."""
    key, stage = row["task_id"], row["stage"]
    values = {"output": observed, "previous": previous, "repeat": repeats}
    if any(isinstance(v, Verdict) for seq in values.values() if seq is not None for v in seq):
        return None
    record = dict(
        key=key,
        stage=stage,
        openness=row["openness"],
        seed=seed,
        program_id=f"{run_id}/{stage}/{key}",
        sha256=hashlib.sha256(code).hexdigest(),
        executable=True,
        state=row["state"],
        reason=row["reason"],
        await_preference=stage < TASKS[key]["goal_stage"],
        cn=prompt(key, "cn", stage),
        en=prompt(key, "en", stage),
        cases=[
            dict(args=primitive(a), **{k: primitive(s[i]) for k, s in values.items() if s is not None})
            for i, a in enumerate(inputs)
        ],
    )
    try:
        record["code"] = code.decode("utf-8")
        json.dumps(record, allow_nan=False)
    except (TypeError, ValueError):
        return None
    return record


def evaluate(folder, stage, keys, seed, timeout, *, evidence=None, run_id=None):
    from rdkit import rdBase

    if not keys or len(set(keys)) != len(keys):
        raise ValueError("Expected distinct tasks")
    if evidence is not None and (not run_id or evidence):
        raise ValueError("Evidence collection requires a run ID and an empty list")
    folder = Path(folder).resolve(strict=True)
    rows = []

    def program(root, key):
        task = TASKS[key]
        return root / ("level" + task["level"]) / ("temp" + task["question"] + ".py")

    for key in keys:
        prompt(key, stage=stage)
        item = dict(task_id=key, stage=stage, openness=TASKS[key]["openness"])
        source = program(folder / stage, key)
        if not source.is_file():
            rows.append(dict(**item, state="infra", reason="missing submission"))
            continue
        code = source.read_bytes()
        if not code.strip():
            rows.append(dict(**item, state="fail", reason="empty submission"))
            continue
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                inputs, refs = witness(key, stage, seed)
        except Exception as exc:
            rows.append(dict(**item, state="infra", reason=f"reference exception {type(exc).__name__}"))
            continue

        def collect(raw, inputs=inputs, key=key, *, dataframe=False, conversion=""):
            values = []
            for i, args in enumerate(inputs):
                with scratch():
                    local = Path.cwd() / "submission.py"
                    local.write_bytes(raw)
                    values.append(run_case(local, key, args, timeout, seed + i, dataframe=dataframe, conversion=conversion))
            return values

        generic_controls = fit_events = plan = None
        if scaffold_controls.needs_control(key, stage):
            from audit.review_binding import adapt
            # Resolve the original signature before adding the observation wrapper.
            # Matching and scoring always use the original ordered records.
            try:
                plan = adapt(key, stage, code.decode("utf-8"), inputs)
            except (UnicodeError, SyntaxError, ValueError, RecursionError):
                plan = None
            traced = scaffold_controls.instrument(code)
            executions = collect(traced, plan.args if plan else inputs,
                                 dataframe=bool(plan and plan.dataframe))
            observed, fit_events = [], []
            for run in executions:
                output, events = scaffold_controls.unpack_result(run) if traced != code else (run, [])
                observed.append(output)
                fit_events.append(events)
            if scaffold_controls.generic_probe_index(key, stage, inputs, observed, fit_events) is not None:
                probes = scaffold_controls.generic_probes()
                probe_plan = adapt(key, stage, code.decode("utf-8"), probes)
                runs = collect(traced, probe_plan.args if probe_plan else probes,
                               dataframe=bool(probe_plan and probe_plan.dataframe))
                generic_controls = []
                for args, run in zip(probes, runs, strict=True):
                    value, events = scaffold_controls.unpack_result(run)
                    if isinstance(value, Verdict):
                        generic_controls.append(dict(args=args, error=value.reason))
                    else:
                        generic_controls.append(dict(args=args, value=value, events=events))
        else:
            if TASKS[key]["openness"] == "O1":
                from audit.review_binding import execution_plan
                plan = execution_plan(key, stage, code.decode("utf-8", errors="replace"), inputs)
            else:
                from .interfaces import resolve
                plan = resolve(key, stage, code, inputs)
            observed = collect(code, plan.args, conversion=plan.conversion) if plan else collect(code)
        previous = repeats = None
        if key == "L5Q37" and stage == "P1" and program(folder / "P0", key).is_file():
            previous = collect(program(folder / "P0", key).read_bytes())
        if key == "L5Q37" and stage == "P2":
            repeats = collect(code)
        row = assess(key, stage, inputs, refs, observed, previous, repeats, fit_events=fit_events,
                     generic_controls=generic_controls)
        rows.append(row)
        if evidence is not None:
            record = review_record(row, code, inputs, observed, previous, repeats, seed, run_id)
            row["reviewable"] = record is not None
            if record is not None:
                if plan:
                    record["input_binding"] = plan.note
                if fit_events is not None:
                    for case, events in zip(record["cases"], fit_events, strict=True):
                        case["model_trace"] = events
                if generic_controls is not None:
                    record["generic_controls"] = primitive(generic_controls)
                evidence.append(record)
    ready = [r for r in rows if stage >= TASKS[r["task_id"]]["goal_stage"]]
    rules = hashlib.sha256()
    for path in [*sorted(Path(__file__).parent.glob("*.py")), EDITION.parent / "audit/review_binding.py"]:
        rules.update(path.name.encode() + b"\0" + path.read_bytes())
    return {
        "edition": "MolViBench",
        "release_sha256": hashlib.sha256((EDITION / "release.json").read_bytes()).hexdigest(),
        "code_sha256": rules.hexdigest(),
        "run_id": run_id,
        "stage": stage,
        "rdkit": rdBase.rdkitVersion,
        "seed": seed,
        "summary": report(rows),
        "specified": report(ready),
        "await_preference": [r["task_id"] for r in rows if stage < TASKS[r["task_id"]]["goal_stage"]],
        "tasks": rows,
    }
