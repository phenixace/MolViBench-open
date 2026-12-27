"""Materialize the bilingual question edition. No reference execution or scoring."""

import csv
import io
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from task_data import load_questions

OUT = ROOT / "data" / "questions_v2"
SIZES = {1: 75, 2: 72, 3: 72, 4: 75, 5: 64}
STATUS = {
    "保留": "candidate",
    "多解": "candidate",
    "澄清": "candidate",
    "修订": "candidate",
    "暂缓": "hold",
    "合并": "merged",
    "排除": "excluded",
    "归档": "archived",
}
MERGED = {"L2Q45": "L1Q34", "L3Q39": "L1Q36", "L3Q51": "L3Q23"}
# These objectives require a second user preference after the initial follow-up.
GOAL_P2 = {"L5Q32", "L5Q59", "L5Q61"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def source(filename, width):
    for no, line in enumerate((HERE / filename).read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip() or line.startswith("#"):
            continue
        cells = line.split("|")
        require(
            len(cells) == width and all(x and x == x.strip() for x in cells),
            f"Malformed row in {filename} at line {no}",
        )
        yield cells


def table(name):
    with (HERE / name).open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, strict=True)


def keyed(rows):
    result = {}
    for key, value in rows:
        require(key not in result, f"Duplicate key {key}")
        result[key] = value
    return result


def expand(name, width):
    for level, ids, *values in source(name, width):
        for q in ids.split(","):
            yield f"L{level}Q{q}", values


def deltas(review):
    # v1's L4Q63 follow-up about file paths is already part of the new P0.
    for row in table("stages.csv"):
        key = row["task_id"]
        if key != "L4Q63":
            for stage in ("p1", "p2"):
                yield (key, stage.upper()), (row[f"{stage}_cn"], row[f"{stage}_en"])
    for key, row in review.items():
        if row["proposal"] == "澄清" and row["has_stages"] == "0":
            yield (key, "P1"), (row["followup_cn"], row["followup_en"])
    for key, (stage, cn, en) in expand("extra_followups.txt", 5):
        yield (key, stage), (cn, en)


def make_draft():
    review = keyed((r["task_id"], r) for r in table("review.csv"))
    tags = keyed(expand("openness.txt", 5))
    edits = keyed(
        (key, (cn, en, note))
        for filename in ("repairs.txt", "extra_prompts.txt")
        for key, cn, en, note in source(filename, 4)
    )
    turns = keyed(deltas(review))
    require(tags.keys() == review.keys(), "Unlabelled or unknown tasks")
    require(edits.keys() <= review.keys(), "Unknown P0 edit")
    require({k for k, r in review.items() if r["proposal"] == "修订"} <= edits.keys(), "Missing repair")
    require({k for k, r in review.items() if r["proposal"] == "合并"} == MERGED.keys(), "Merge list")
    require(
        all(review[d]["proposal"] in ("保留", "多解", "澄清", "修订") for d in MERGED.values()),
        "Merge targets must be candidates",
    )
    require(all(k in review and t in ("P1", "P2") for k, t in turns), "Unknown turn")
    questions, followups, changes = [], [], []
    for level, n in SIZES.items():
        base = [load_questions(ROOT / "data" / lang / f"level{level}.csv") for lang in ("cn", "en")]
        require(all(len(seq) == n for seq in base), f"Unexpected size L{level}")
        for i, old in enumerate(zip(*base), 1):
            key = f"L{level}Q{i}"
            row = review[key]
            require((row["cn_v1"], row["en_v1"]) == old, f"Stale v1 text {key}")
            status = STATUS[row["proposal"]]
            before, after, reason = tags[key]
            require({before, after} <= {"O1", "O2", "O3"}, f"Invalid openness {key}")
            cn, en, note = edits.get(key, (*old, ""))
            changed = (cn, en) != old
            require(changed == (key in edits) and (changed or before == after), f"Check P0 {key}")
            require(not changed or row["proposal"] in ("修订", "暂缓"), f"Unplanned edit {key}")
            p1, p2 = (turns.get((key, t)) for t in ("P1", "P2"))
            require(not p2 or p1, f"Missing P1 {key}")
            if status == "candidate" and (after in ("O2", "O3") or row["proposal"] == "澄清"):
                require(p1, f"Missing follow-up {key}")
            if key in GOAL_P2:
                require(after == "O3" and p2, f"Missing goal turn {key}")
            goal = "P0"
            if after == "O3":
                goal = "P2" if key in GOAL_P2 else "P1"
                if not p1:
                    goal = "unresolved"
            questions.append(
                dict(
                    task_id=key,
                    level=level,
                    question=i,
                    status=status,
                    merged_into=MERGED.get(key, ""),
                    openness=after,
                    openness_v1=before,
                    openness_reason=reason,
                    goal_stage=goal,
                    followup_count=int(bool(p1)) + int(bool(p2)),
                    cn_changed=int(cn != old[0]),
                    en_changed=int(en != old[1]),
                    p0_cn=cn,
                    p0_en=en,
                )
            )
            for stage, turn in (("P1", p1), ("P2", p2)):
                if turn:
                    require(
                        all(turn) and turn != (cn, en) and (not p2 or p1 != p2),
                        f"Empty or repeated turn {key}",
                    )
                    followups.append(
                        dict(task_id=key, status=status, stage=stage, cn=turn[0], en=turn[1])
                    )
            if changed or status != "candidate":
                changes.append(
                    dict(
                        task_id=key,
                        disposition=row["proposal"],
                        status=status,
                        merged_into=MERGED.get(key, ""),
                        cn_changed=int(cn != old[0]),
                        en_changed=int(en != old[1]),
                        openness_v1=before,
                        openness=after,
                        review_note=row["review_note"],
                        edit_note=note,
                        cn_v1=old[0],
                        cn_v2=cn,
                        en_v1=old[1],
                        en_v2=en,
                    )
                )
    require(len(questions) == len(review) and len(followups) == len(turns), "Unexpected extra IDs")
    return questions, followups, changes


def csv_text(rows, bom=True):
    buf = io.StringIO(newline="")
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return ("\ufeff" if bom else "") + buf.getvalue()


# Historical proposals and their drafts remain reproducible above. Freeze only
# after applying all decisions, without using results from submitted programs.
def make_v20():
    questions, drafts, edits = make_draft()
    previous = {r["task_id"]: r for r in table("review.csv")}
    decisions = keyed(
        (k, (status, target, note)) for k, status, target, note in source("final_decisions.txt", 4)
    )
    require(
        {r["task_id"] for r in questions if r["status"] == "hold"}
        == {k for k in decisions if previous[k]["proposal"] == "暂缓"},
        "Unresolved draft",
    )
    patches = keyed(
        ((k, stage), (note, cn, en))
        for ids, stage, note, cn, en in source("final_turns.txt", 5)
        for k in ids.split(",")
    )
    old_edits = {r["task_id"]: r for r in edits}
    turns = {(r["task_id"], r["stage"]): (r["cn"], r["en"]) for r in drafts}
    relabel = {
        "L2Q12": ("O2", "不对称取代苯可在不同环碳上氯代。"),
        "L3Q4": ("O2", "允许不同的芳环硝化位点。"),
        "L3Q5": ("O2", "允许不同的芳环磺化位点。"),
        "L5Q45": ("O3", "相似度可以比较候选之间，也可以对照母体。P1 指定比较对象。"),
    }
    followups, changes = [], []
    for row in questions:
        k = row["task_id"]
        old = previous[k]
        status, target, why = decisions.get(
            k,
            (
                "active" if row["status"] == "candidate" else row["status"],
                row["merged_into"],
                old["review_note"],
            ),
        )
        require(status in {"active", "merged", "excluded", "archived"}, k)
        row["merged_into"] = target if target != "-" else ""
        before = row.copy()
        row["status"] = status
        if k in relabel:
            row["openness"], row["openness_reason"] = relabel[k]
        altered = []
        notes = []
        delivered = []
        for stage in ("P0", "P1", "P2"):
            orig = (before["p0_cn"], before["p0_en"]) if stage == "P0" else turns.get((k, stage))
            delta = patches.pop((k, stage), None)
            now = orig
            if delta:
                require(status == "active" and orig != delta[1:], f"Stale decision {k} {stage}")
                now = delta[1:]
                notes.append(stage + " " + delta[0])
            if stage != "P0" and status != "active":
                now = None
            if now != orig:
                altered.append(stage)
            if not now:
                continue
            require(int(stage[1]) == len(delivered) and now not in delivered and all(now), k)
            delivered.append(now)
            if stage == "P0":
                row["p0_cn"], row["p0_en"] = now
            else:
                followups.append(dict(task_id=k, status=status, stage=stage, cn=now[0], en=now[1]))
        row["followup_count"] = len(delivered) - 1
        for lang in ("cn", "en"):
            row[lang + "_changed"] = int(row["p0_" + lang] != old[lang + "_v1"])
        if status == "active":
            require(row["openness"] == "O1" or len(delivered) >= 2, k)
            row["goal_stage"] = ("P2" if k in GOAL_P2 else "P1") if row["openness"] == "O3" else "P0"
            require(int(row["goal_stage"][1]) < len(delivered), k)
        else:
            row["goal_stage"] = ""
        changes.append(
            dict(
                task_id=k,
                disposition=old["proposal"],
                previous_status=before["status"],
                status=status,
                merged_into=row["merged_into"],
                cn_changed=row["cn_changed"],
                en_changed=row["en_changed"],
                openness_v1=row["openness_v1"],
                draft_openness=before["openness"],
                openness=row["openness"],
                final_turn_changes=" ".join(altered),
                review_note=old["review_note"],
                edit_note=old_edits.get(k, {}).get("edit_note", ""),
                final_decision=why
                if k in decisions
                else ("沿用原处置" if status != "active" else "保留"),
                final_reason=" / ".join(notes),
                cn_v1=old["cn_v1"],
                cn_v2=row["p0_cn"],
                en_v1=old["en_v1"],
                en_v2=row["p0_en"],
            )
        )
    require(not patches and decisions.keys() <= previous.keys(), "Unknown final patches")
    enabled = {r["task_id"] for r in questions if r["status"] == "active"}
    require(
        all(
            (r["merged_into"] in enabled) if r["status"] == "merged" else not r["merged_into"]
            for r in questions
        ),
        "Bad merge",
    )
    return questions, followups, changes


def clarifications():
    return keyed(
        ((k, stage), (note, cn, en)) for k, stage, note, cn, en in source("clarifications_2_0_1.txt", 5)
    )


def make_edition():
    questions, turns, changes = make_v20()
    updates = clarifications()
    revised = {}
    for row in turns:
        k, stage = row["task_id"], row["stage"]
        if (k, stage) in updates:
            note, cn, en = updates.pop((k, stage))
            require(stage in ("P1", "P2") and row["cn"] != cn and row["en"] != en, k)
            row.update(cn=cn, en=en)
            revised[k] = (stage, note)
    require(not updates, "Unknown revised follow-up")
    for row in changes:
        if row["task_id"] in revised:
            stage, note = revised[row["task_id"]]
            row["final_turn_changes"] = " ".join(
                sorted(set(row["final_turn_changes"].split()) | {stage})
            )
            row["final_reason"] = (
                (row["final_reason"] + " / " if row["final_reason"] else "")
                + "v2.0.1 "
                + stage
                + " "
                + note
            )
    return questions, turns, changes


PREVIOUS_P2 = {
    "L1Q1": "固定平均质量和报告精度",
    "L1Q23": "从电荷口径说明转为总净电荷",
    "L2Q1": "固定可比较的指纹定义",
    "L3Q24": "增加电荷守恒和隐式氢要求",
    "L4Q63": "明确空表的输出和固定列名",
    "L5Q15": "指定严格旋转键口径和重复项",
    "L5Q32": "指定两项目标的权衡公式",
    "L5Q37": "限定组数、覆盖和可复现性",
    "L5Q39": "指定相似度和四项同时通过的门槛",
    "L5Q59": "明确级联条件、打分顺序和返回数量",
    "L5Q61": "固定各级筛选、分簇和代表选择顺序",
}


def files(questions, followups, changes):
    import json, hashlib

    active = [r for r in questions if r["status"] == "active"]
    first = [{k: r[k] for k in ("task_id", "p0_cn", "p0_en")} for r in active]
    data = {
        "questions.csv": csv_text(questions),
        "active.csv": csv_text(first),
        "followups.csv": csv_text(followups),
    }
    for lang in ("cn", "en"):
        for level in SIZES:
            data[f"{lang}/level{level}.csv"] = csv_text(
                [{"question": q[f"p0_{lang}"]} for q in questions if q["level"] == level], bom=False
            )
    lock = {
        "edition": "MolViBench-v2.0.1",
        "active": len(active),
        "openness": dict(Counter(r["openness"] for r in active)),
        "followups": dict(Counter(r["stage"] for r in followups)),
        "sha256": {name: hashlib.sha256(body.encode()).hexdigest() for name, body in data.items()},
    }
    prior = HERE / "v2.0"
    prior_lock = json.loads((prior / "release.json").read_text())
    prior_turns = make_v20()[1]
    require(
        csv_text(prior_turns).encode() == (prior / "followups.csv").read_bytes(),
        "v2.0 follow-up archive changed",
    )
    for name, digest in prior_lock["sha256"].items():
        if name == "followups.csv":
            require(hashlib.sha256((prior / name).read_bytes()).hexdigest() == digest, "v2.0 checksum")
        else:
            require(lock["sha256"][name] == digest, f"Only follow-ups may change in this patch: {name}")
    lock_path = OUT / "release.json"
    content = json.dumps(lock, indent=2, sort_keys=True) + "\n"
    if lock_path.exists() and lock_path.read_bytes() != content.encode():
        raise ValueError(
            "Published question data changed. Version the release before replacing its lock."
        )
    for name, body in data.items():
        yield OUT / name, body
    yield OUT / "release.json", content
    updates = clarifications()
    patch_rows = []
    for before, after in zip(prior_turns, followups):
        if before == after:
            continue
        key = (after["task_id"], after["stage"])
        require(key == (before["task_id"], before["stage"]) and key in updates, "Patch order")
        patch_rows.append(
            dict(
                task_id=key[0],
                stage=key[1],
                prior_cn=before["cn"],
                cn=after["cn"],
                prior_en=before["en"],
                en=after["en"],
                reason=updates[key][0],
            )
        )
    require(len(patch_rows) == len(updates) and len(prior_turns) == len(followups), "Patch mismatch")
    yield HERE / "changes_2_0_1.csv", csv_text(patch_rows)
    yield HERE / "changes_v2.csv", csv_text(changes)
    yield HERE / "hold_decisions.csv", csv_text([r for r in changes if r["previous_status"] == "hold"])
    draft, prior_turns, _ = make_draft()
    old = {(r["task_id"], r["stage"]): (r["cn"], r["en"]) for r in prior_turns}
    old.update({(r["task_id"], "P0"): (r["p0_cn"], r["p0_en"]) for r in draft})
    now = {(r["task_id"], r["stage"]): (r["cn"], r["en"]) for r in followups}
    now.update({(r["task_id"], "P0"): (r["p0_cn"], r["p0_en"]) for r in questions})
    notes = {
        (k, stage): note
        for ids, stage, note, cn, en in source("final_turns.txt", 5)
        for k in ids.split(",")
    }
    notes.update({k: v[0] for k, v in updates.items()})
    differences = []
    second = []
    for q, change in zip(questions, changes):
        k = q["task_id"]
        for stage in change["final_turn_changes"].split():
            previous = old.get((k, stage), ("", ""))
            current = now.get((k, stage), ("", ""))
            differences.append(
                dict(
                    task_id=k,
                    status=q["status"],
                    stage=stage,
                    prior_cn=previous[0],
                    cn=current[0],
                    prior_en=previous[1],
                    en=current[1],
                    reason=notes.get((k, stage), change["final_decision"]),
                )
            )
        if (k, "P2") in now:
            added = (k, "P2") not in old
            origin = (
                "new"
                if added
                else "restored"
                if change["previous_status"] == "hold"
                else "revised"
                if now[k, "P2"] != old[k, "P2"]
                else "retained"
            )
            second.append(
                dict(
                    task_id=k,
                    openness=q["openness"],
                    p0=q["p0_cn"],
                    p1=now[k, "P1"][0],
                    p2=now[k, "P2"][0],
                    p0_en=q["p0_en"],
                    p1_en=now[k, "P1"][1],
                    p2_en=now[k, "P2"][1],
                    origin=origin,
                    added_in_freeze=int(added),
                    reason=notes.get((k, "P2")) or PREVIOUS_P2[k],
                )
            )
    yield HERE / "turn_changes.csv", csv_text(differences)
    yield HERE / "second_followups.csv", csv_text(second)


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Check generated files without writing")
    args = parser.parse_args()
    questions, followups, changes = make_edition()
    for path, content in files(questions, followups, changes):
        data = content.encode("utf-8")
        if args.check:
            require(path.is_file() and path.read_bytes() == data, f"Regenerate {path}")
        else:
            path.parent.mkdir(exist_ok=True, parents=True)
            path.write_bytes(data)
    candidates = [q for q in questions if q["status"] == "active"]
    print("status", Counter(r["status"] for r in questions))
    print("active", Counter(r["level"] for r in candidates), Counter(r["openness"] for r in candidates))
    print("follow-ups", Counter((r["status"], r["stage"]) for r in followups))
    print("P0 edits", Counter(r["status"] for r in changes if r["cn_changed"] or r["en_changed"]))


if __name__ == "__main__":
    main()
