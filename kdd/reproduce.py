"""Recompute paper statistics from released task-level decisions and program outputs."""
import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LEVELS = ["L1", "L2", "L3", "L4", "L5"]
OPEN = ["O1", "O2", "O3"]


def read(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, strict=True))


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rate(rows, field="primary"):
    return round(100 * sum(int(r[field]) for r in rows) / len(rows), 1)


def execution_summary(rows):
    """Compare execution and adjudication on the same set of first responses."""
    check(rows, "No execution records")
    n = len(rows)
    completed = [r["fixed_call"] == "returned" for r in rows]
    human = [r["primary"] == "1" for r in rows]
    adj = [(r["judge"] if r["rule_state"] == "insufficient" else r["rules"]) == "1"
           for r in rows]
    counts = Counter(r["fixed_call"] for r in rows)
    check(set(counts) <= {"returned", "entry", "syntax", "invalid_length", "type_error",
                          "import", "permission", "exception", "timeout"}, "Invalid execution status")
    return dict(n=n, completed=sum(completed), esr=round(100 * sum(completed) / n, 2),
                primary_passes=sum(human), astra_adj_passes=sum(adj),
                completed_but_failed=sum(e and not h for e, h in zip(completed, human)),
                incomplete_but_passed=sum(h and not e for e, h in zip(completed, human)),
                esr_vs_astra_adj=sum(e != a for e, a in zip(completed, adj)),
                astra_adj_vs_primary=sum(a != h for a, h in zip(adj, human)),
                outcomes=dict(sorted(counts.items())))


def first_turn_summary(rows):
    agreements = sum(r["primary"] == r["judge"] for r in rows)
    fixed = [r for r in rows if r["fixed_call"]]
    return dict(n=len(rows), passed=sum(int(r["primary"]) for r in rows),
                primary=rate(rows), judge=rate(rows, "judge"), rules=rate(rows, "rules"),
                judge_agreements=agreements, judge_agreement=round(100 * agreements / len(rows), 1),
                fixed_call_tasks=len({r["task_id"] for r in fixed}), fixed_call_n=len(fixed),
                fixed_call_disagreements=sum((r["fixed_call"] == "returned") != (r["primary"] == "1")
                                             for r in fixed),
                execution=execution_summary(fixed),
                execution_by_level={level: execution_summary([r for r in fixed if r["task_id"].startswith(level+"Q")])
                                    for level in LEVELS})


def conditional_comparison(left, right):
    """Compare the two programs for each conditional task in the ranking analysis."""
    tasks = [k for k in left if k.startswith("L4Q")]
    left_only = [k for k in tasks if left[k]["primary"] == "1" and right[k]["primary"] == "0"]
    unmarked = [k for k in left_only if right[k]["unmarked_input"] == "1"]
    return dict(tasks=len(tasks), opus5_only=len(left_only),
                astra_only=sum(right[k]["primary"] == "1" and left[k]["primary"] == "0" for k in tasks),
                astra_unmarked_on_opus5_only=len(unmarked),
                judge_accepts_unmarked=sum(int(right[k]["judge"]) for k in unmarked))


def transition(before, after):
    check(set(before) >= set(after), "A previous turn is missing")
    group = sorted(after)
    x, y = [[int(d[k]["primary"]) for k in group] for d in (before, after)]
    return dict(n=len(y), before=sum(x), after=sum(y),
                gains=sum(i < j for i, j in zip(x, y)), losses=sum(i > j for i, j in zip(x, y)))


def workflow_scores(main, tasks):
    """Use initial decisions only. Each task contributes once to a primary family."""
    families = read("data/workflow_families.csv")
    names = {r["workflow"]: r["name"] for r in families}
    labels = {}
    for row in read("data/task_workflows.csv"):
        k = row["task_id"]
        check(k in tasks and k not in labels and row["p0_en"] == tasks[k]["p0_en"],
              "Invalid workflow mapping for " + k)
        tags = [row["primary_workflow"]] + list(filter(None, row["additional_workflows"].split("|")))
        check(len(tags) == len(set(tags)) and set(tags) <= names.keys(), "Invalid workflow labels")
        labels[k] = tags
    check(set(labels) == set(tasks), "Incomplete workflow coverage")
    workflows = []
    for mode in ("primary", "inclusive"):
        for tag, name in names.items():
            keys = {k for k, tags in labels.items() if (tag == tags[0] if mode == "primary" else tag in tags)}
            group = [r for r in main if r["task_id"] in keys]
            check(group, "Unused workflow " + name)
            workflows.append(dict(grouping=mode, workflow=tag, tasks=len(keys), n=len(group),
                                  passed=sum(int(r["primary"]) for r in group),
                                  primary=rate(group), rules=rate(group, "rules"), judge=rate(group, "judge")))
    return workflows


def reproduce(*, output=None):
    tasks = {r["task_id"]: r for r in read("data/questions.csv") if r["status"] == "active"}
    follow = read("data/followups.csv")
    keys = {s: {r["task_id"] for r in follow if r["stage"] == s and r["status"] == "active"}
            for s in ("P1", "P2")}
    check((len(tasks), len(keys["P1"]), len(keys["P2"])) == (338, 268, 53)
          and keys["P2"] <= keys["P1"] <= set(tasks), "Unexpected task inventory")
    cfg = read("data/models.csv")
    settings = {r["configuration"]: r["display"] for r in cfg if r["main"] == "1"}
    configured = {r["configuration"] for r in cfg}
    check(len(cfg) == len(configured), "Duplicate configuration")
    thinking = {r["configuration"]: r["thinking_for"] for r in cfg if r["thinking_for"]}
    check(not settings.keys() & thinking.keys() and set(thinking.values()) <= settings.keys()
          and len(set(thinking.values())) == len(thinking), "Invalid thinking-mode pairing")
    p0_runs = settings.keys() | thinking.keys()
    qa_path = ROOT / "audit/transfer_pilot/chemistry.jsonl"
    cases = {q["case_id"]: q["task_id"] for q in map(json.loads, qa_path.read_text().splitlines())}
    rows = read("results/outcomes.csv")
    scopes = Counter(r["scope"] for r in rows)
    check(scopes == dict(P0=len(p0_runs)*len(tasks), P1=3*len(keys["P1"]), P2=3*len(keys["P2"]),
                         dialogue_P0=len(keys["P1"]), temperature=2*len(tasks), chemistry=3*len(cases)),
          "Unexpected experiment size")
    by = defaultdict(dict)
    for r in rows:
        scope, config = r["scope"], r["configuration"]
        if r["output_review"]:
            check(scope == "P0" and r["primary"] == "0"
                  and r["output_review"] in {"code_cut", "no_answer_after_think", "syntax_error"},
                  "Invalid output review")
        check(config in configured and (scope != "P0" or config in p0_runs), "Unlisted configuration")
        check(r["stage"] == (scope if scope in {"P1", "P2", "chemistry"} else "P0"), "Turn mismatch")
        if scope == "chemistry":
            check(cases.get(r["case_id"]) == r["task_id"] and config in settings, "Unmatched QA case")
        else:
            check(not r["case_id"], "Unexpected QA identifier")
            terminal = r["finish"] == "length" and r["selected_limit"] == "32768"
            check((r["decision"] == "length") == terminal, "Final output limit mismatch")
            if terminal:
                check(r["primary"] == r["rules"] == r["judge"] == "0", "Invalid terminal score")
        key = r["case_id"] or r["task_id"]
        part = by[r["scope"], r["configuration"]]
        check(key not in part and r["task_id"] in tasks, "Duplicate or unknown task")
        check(r["openness"] == tasks[r["task_id"]]["openness"], "Task label changed")
        check(r["primary"] in ("0", "1"), "Unresolved primary score")
        if r["scope"] != "chemistry":
            check(r["decision"] in {"automatic", "human", "length"}, "Unresolved coding decision")
            if r["decision"] == "automatic":
                check(r["rule_state"] != "insufficient" and r["primary"] == r["rules"],
                      f"Automatic decision lacks a matching rule verdict for {config} {scope} {key}")
            check((r["rules"], r["judge"]) in {("0","0"),("1","0"),("0","1"),("1","1")}
                  and r["rule_state"] in {"pass", "fail", "insufficient"}
                  and (r["rules"] == "1") == (r["rule_state"] == "pass"), "Invalid comparison")
        part[key] = r
    check(set(by["dialogue_P0", "claude-opus-4.6"]) == keys["P1"], "Dialogue baseline mismatch")
    for name in ("opus46-repeat-t0", "opus46-t1"):
        check(set(by["temperature", name]) == set(tasks), "Incomplete temperature control")
    all_p0 = [r for r in rows if r["scope"] == "P0"]
    main = [r for r in all_p0 if r["configuration"] in settings]
    for m in p0_runs:
        check(set(by["P0", m]) == set(tasks), "Missing task for " + m)
    pairs = []
    for mode, baseline in thinking.items():
        standard, extra = by["P0", baseline], by["P0", mode]
        delta = transition(standard, extra)
        pairs.append(dict(model=settings[baseline], n=delta["n"],
                          standard_passed=delta["before"], thinking_passed=delta["after"],
                          standard_rate=rate(standard.values()), thinking_rate=rate(extra.values()),
                          gains=delta["gains"], losses=delta["losses"]))
    results = []
    for m, label in settings.items():
        block = by["P0", m]
        v = list(block.values())
        stats = {f: rate([r for r in v if f in (r["task_id"][:2], r["openness"])]) for f in LEVELS+OPEN}
        results.append(dict(model=label, passed=sum(int(r["primary"]) for r in v), n=len(v),
                            primary=rate(v), **stats, rules=rate(v, "rules"), judge=rate(v, "judge"),
                            astra_adj=round(100*sum(int(r["judge"] if r["rule_state"]=="insufficient" else r["rules"]) for r in v)/len(v),1),
                            length=sum(r["finish"] == "length" for r in v),
                            incomplete=sum(r["finish"] == "length" or r["output_review"] in
                                           {"code_cut", "no_answer_after_think"} for r in v),
                            filtered=sum(r["finish"] == "content_filter" for r in v)))
    results.sort(key=lambda r: -r["passed"])
    top = next(m for m in settings if settings[m] == results[0]["model"])
    missed = Counter(r["openness"] for r in by["P0",top].values() if r["primary"] == "0")
    dialogue = {}
    for m in ("claude-opus-4.6", "qwen4-max", "gpt-6-astra"):
        first = by["dialogue_P0" if m == "claude-opus-4.6" else "P0", m]
        second, third = by["P1",m], by["P2",m]
        check(set(second) == keys["P1"] and set(third) == keys["P2"], "Dialogue task mismatch")
        dialogue[m] = {"P0-P1":transition(first, second), "P1-P2":transition(second, third)}
    qa = {}
    for scope, m in list(by):
        if scope != "chemistry":
            continue
        q = defaultdict(list)
        for r in by[scope,m].values():
            q[r["task_id"]].append(int(r["primary"]))
        good = [k for k in q if all(q[k])]
        check(set(by[scope,m]) == set(cases), "Incomplete paired test")
        qa[m] = dict(correct_answers=sum(map(sum,q.values())), all_correct_tasks=len(good),
                     code_passes_on_those_tasks=sum(int(by["P0",m][k]["primary"]) for k in good))
    op, newer = by["P0","claude-opus-5"], by["P0","claude-opus-5.5"]
    refused = {k for k,r in newer.items() if r["refusal"]}
    shared = set(op)-refused
    check(refused == {k for k,r in newer.items() if r["finish"] == "content_filter"}, "Filter mismatch")
    compare = dict(by_level={s:sum(k.startswith(s+"Q") for k in refused) for s in LEVELS},
                   answers=Counter(sorted(newer[k]["refusal"] for k in refused)), shared=len(shared),
                   opus5=sum(int(op[k]["primary"]) for k in shared),
                   opus55=sum(int(newer[k]["primary"]) for k in shared),
                   opus5_on_refused=sum(int(op[k]["primary"]) for k in refused))
    silent = [r for r in all_p0 if r["unmarked_input"] == "1"]
    fixed = [r for r in all_p0 if r["fixed_call"]]
    fixed_tasks = {r["task_id"] for r in fixed}
    for m in p0_runs:
        check({k for k, r in by["P0", m].items() if r["fixed_call"]} == fixed_tasks,
              "Inconsistent fixed-call cohort")
    file_tasks = {"L2Q28", "L2Q29", "L2Q30", "L2Q31", "L2Q32", "L2Q33", "L4Q63"}
    check(fixed_tasks == {k for k in tasks if tasks[k]["openness"] == "O1"} - file_tasks,
          "Unexpected execution cohort")
    diagnostics = dict(**first_turn_summary(all_p0), thinking_responses=len(all_p0) - len(main),
                       negative_controls=dict(flagged=len(silent), judge_pass=sum(int(r["judge"]) for r in silent)))
    stats = dict(models=len(settings), **first_turn_summary(main), all_p0=diagnostics,
                 top_model=results[0], top_failures=missed, by_openness=Counter(t["openness"] for t in tasks.values()),
                 opus55=compare, conditional_ranking=conditional_comparison(op, by["P0","gpt-6-astra"]),
                 paired_chemistry=qa, dialogue=dialogue,
                 temperature={m:transition(by["P0","claude-opus-4-6"],by["temperature",m])
                              for m in ("opus46-repeat-t0","opus46-t1")})
    workflows = workflow_scores(main, tasks)
    if output is not None:
        output["workflows"] = workflows
        output["thinking"] = pairs
    return results, stats


def report():
    """Compute the ranking, same-input diagnostic and controls from one set of outcomes."""
    from paired_qa import compare

    details = {}
    scores, diagnostics = reproduce(output=details)
    models = {r["configuration"]: r["display"] for r in read("data/models.csv") if r["main"] == "1"}
    pairs = compare(read("results/outcomes.csv"), models)
    qa = {models[r["configuration"]]: r for r in pairs}
    for row in scores:
        match = qa[row["model"]]
        row["questions"] = match["questions"]
        row["direct"] = match["direct"] if match["direct"] != "" else None
        row["via_code"] = match["via_code"]
    details["excluding_benzene"] = [
        dict(model=models[r["configuration"]], questions=r["questions_excluding_benzene"],
             direct=r["direct_excluding_benzene"] if r["direct"] != "" else None,
             via_code=r["via_code_excluding_benzene"]) for r in pairs
    ]
    return dict(ranking=scores, diagnostics=diagnostics, **details)


def overview(result):
    scores = result["ranking"]
    n = scores[0]["questions"]
    text = [
        f'| Rank | Model | Passes / {scores[0]["n"]} | H (%) | Astra (%) | Astra-Adj. (%) | Direct / {n} | Via code / {n} |',
        '| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: |',
    ]
    for position, row in enumerate(scores, 1):
        if position == 1 or row["passed"] != scores[position - 2]["passed"]:
            rank = position
        answer = row["direct"] if row["direct"] is not None else "—"
        text.append(
            f'| {rank} | {row["model"]} | {row["passed"]} | **{row["primary"]:.1f}** | '
            f'{row["judge"]:.1f} | {row["astra_adj"]:.1f} | {answer} | {row["via_code"]} |'
        )
    return "\n".join(text)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, help="Write the full report to a new JSON file")
    args = cli.parse_args()
    result = report()
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("x", encoding="utf-8") as stream:
            json.dump(result, stream, ensure_ascii=False, indent=2, allow_nan=False)
            stream.write("\n")
    print(overview(result))
