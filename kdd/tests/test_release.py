import unittest
from export_prompts import messages
from reproduce import reproduce


class ReleaseTests(unittest.TestCase):
    def test_prompt_counts(self):
        first = list(messages())
        self.assertEqual(len(first), 338)
        self.assertTrue(all(len(x["messages"]) == 2 for x in first))
        self.assertEqual(len(list(messages(lang="cn"))), 338)
        history = {(x["task_id"], s): "reply-"+s for x in first for s in ["P0","P1"]}
        self.assertEqual(len(list(messages("P1", history=history))), 268)
        self.assertEqual(len(list(messages("P2", history=history))), 53)
        row = next(messages("P2", task="L5Q55", history=history))
        self.assertEqual([m["role"] for m in row["messages"]], ["system","user","assistant","user","assistant","user"])
        self.assertEqual(row["messages"][2]["content"], "reply-P0")
        self.assertNotIn("Murcko", str(row["messages"][:5]))
        self.assertIn("Murcko", row["messages"][5]["content"])
        with self.assertRaises(ValueError):
            list(messages("P2", task="L5Q55", history={("L5Q55","P0"): "x"}))

    def test_initial_request_template(self):
        import json
        from reproduce import ROOT

        first = {row["task_id"]: row for row in messages()}
        paired = list(messages(paired=True))
        with (ROOT / "audit/transfer_pilot/chemistry.jsonl").open(encoding="utf-8") as f:
            tasks = list(dict.fromkeys(json.loads(line)["task_id"] for line in f))
        self.assertEqual(paired, [first[task] for task in tasks])
        self.assertEqual(len(paired), 24)
        with self.assertRaises(ValueError):
            list(messages("P1", paired=True))
        for row in first.values():
            system, user = row["messages"]
            self.assertIn("You may use any Python standard library module. "
                          "Third-party packages are limited to rdkit, numpy, pandas, "
                          "scikit-learn, matplotlib, and selfies.", system["content"])
            self.assertIn("4. Return None for invalid input", user["content"])

    def test_single_instruction_across_turns(self):
        from generation_prompts import get_system_prompt, initial_request
        from evaluate.catalog import prompt

        for lang in ("en", "cn"):
            initial = list(messages(lang=lang))
            for row in initial:
                question = prompt(row["task_id"], lang)[0]
                self.assertEqual(row["messages"][1]["content"], initial_request(question, lang))
            history = {(r["task_id"], s): "visible" for r in initial for s in ("P0", "P1")}
            for stage in ("P0", "P1", "P2"):
                for row in messages(stage=stage, lang=lang, history=history):
                    systems = [m["content"] for m in row["messages"] if m["role"] == "system"]
                    self.assertEqual(systems, [get_system_prompt(lang)])
        with self.assertRaises(ValueError):
            list(messages(lang="unknown"))

    def test_recompute_uses_individual_decisions(self):
        from collections import Counter
        from unittest.mock import patch
        import reproduce as calc

        read = calc.read
        data = read("results/outcomes.csv")
        configs = {r["configuration"]: r["display"] for r in read("data/models.csv")
                   if r["main"] == "1"}
        main = [r for r in data if r["scope"] == "P0" and r["configuration"] in configs]
        scores, stats = reproduce()
        self.assertEqual({r["model"] for r in scores}, set(configs.values()))
        self.assertEqual(stats["models"], len(configs))
        self.assertEqual(stats["n"], len(main))
        for field in ("primary", "judge", "rules"):
            self.assertEqual(stats[field], round(100 * sum(r[field] == "1" for r in main) / len(main), 1))
        self.assertEqual(sum(x["passed"] for x in scores), sum(x["primary"] == "1" for x in main))
        self.assertEqual(stats["top_failures"], Counter(
            x["openness"] for x in main if configs[x["configuration"]] == scores[0]["model"]
            and x["primary"] == "0"))
        # Change a real in-memory decision, then check that only its row contributes the delta.
        target = next(r for r in main if r["primary"] == "1" and r["decision"] == "human")
        target["primary"] = "0"
        with patch.object(calc, "read", lambda path: data if path == "results/outcomes.csv" else read(path)):
            updated, _ = calc.reproduce()
        m = configs[target["configuration"]]
        counts = {r["model"]: r["passed"] for r in scores}
        self.assertEqual({r["model"]: r["passed"] for r in updated},
                         {model: total - (model == m) for model, total in counts.items()})

    def test_thinking_pairs_and_response_diagnostics(self):
        from reproduce import read
        p0 = [r for r in read("results/outcomes.csv") if r["scope"] == "P0"]
        cfg = read("data/models.csv")
        names = {r["configuration"]: r["display"] for r in cfg if r["main"] == "1"}
        modes = {r["configuration"]: r["thinking_for"] for r in cfg if r["thinking_for"]}
        self.assertEqual((len(names), len(modes)), (23, 2))
        exports = {}
        _, stats = reproduce(output=exports)
        pairs = {r["model"]: r for r in exports["thinking"]}
        self.assertEqual(set(pairs), {names[m] for m in modes.values()})
        for mode, standard in modes.items():
            x, y = [{r["task_id"] for r in p0 if r["configuration"] == m and r["primary"] == "1"}
                    for m in (standard, mode)]
            result = pairs[names[standard]]
            self.assertEqual((result["standard_passed"], result["thinking_passed"]), (len(x), len(y)))
            self.assertEqual((result["gains"], result["losses"]), (len(y - x), len(x - y)))
        all_p0 = stats["all_p0"]
        self.assertEqual(all_p0["n"], len(p0))
        self.assertEqual(all_p0["n"] - stats["n"], sum(p["n"] for p in pairs.values()))
        self.assertEqual(all_p0["judge_agreements"], sum(r["primary"] == r["judge"] for r in p0))
        self.assertEqual(all_p0["negative_controls"]["flagged"], sum(r["unmarked_input"] == "1" for r in p0))
        for row in exports["workflows"]:
            self.assertEqual(row["n"], len(names) * row["tasks"])

    def test_execution_covers_all_initial_tasks(self):
        from reproduce import read

        tasks = {r["task_id"]: r["openness"] for r in read("data/questions.csv") if r["status"] == "active"}
        main = {r["configuration"] for r in read("data/models.csv") if r["main"] == "1"}
        rows = read("results/outcomes.csv")
        self.assertTrue(all(bool(r["fixed_call"]) == (r["scope"] == "P0") for r in rows))
        p0 = [r for r in rows if r["scope"] == "P0"]
        _, stats = reproduce()
        for summary, group in [(stats, [r for r in p0 if r["configuration"] in main]), (stats["all_p0"], p0)]:
            self.assertEqual(summary["fixed_call_tasks"], len(tasks))
            self.assertEqual(summary["fixed_call_n"], len(group))
            esr = summary["execution"]
            completed = sum(r["fixed_call"] == "returned" for r in group)
            self.assertEqual(esr["n"], len(group))
            self.assertEqual(esr["esr"], round(100 * completed / len(group), 2))
            self.assertEqual(summary["fixed_call_disagreements"], sum(
                (r["fixed_call"] == "returned") != (r["primary"] == "1") for r in group))
            self.assertEqual(esr["astra_adj_passes"], sum(
                r["rule_state"] == "pass" or (r["rule_state"] == "insufficient" and r["judge"] == "1")
                for r in group))
            self.assertEqual(sum(block["completed"] for block in summary["execution_by_level"].values()),
                             completed)
            self.assertEqual(set(summary["execution_by_openness"]), set(tasks.values()))
            for label, block in summary["execution_by_openness"].items():
                subset = [r for r in group if tasks[r["task_id"]] == label]
                count = sum(r["fixed_call"] == "returned" for r in subset)
                self.assertEqual((block["n"], block["completed"]), (len(subset), count))
                self.assertEqual(block["esr"], round(100 * count / len(subset), 2))

    def test_inconsistent_execution_coverage_is_rejected(self):
        from unittest.mock import patch
        import reproduce as calc

        read = calc.read
        rows = read("results/outcomes.csv")
        with patch.object(calc, "read", lambda name: rows if name == "results/outcomes.csv" else read(name)):
            for scope, value in (("P0", ""), ("dialogue_P0", "returned"), ("temperature", "returned")):
                row = next(r for r in rows if r["scope"] == scope)
                with self.subTest(scope=scope), patch.dict(row, fixed_call=value):
                    with self.assertRaisesRegex(ValueError, "execution coverage"):
                        calc.reproduce()
            terminal = next(r for r in rows if r["scope"] == "P0" and r["decision"] == "length")
            with patch.dict(terminal, fixed_call="returned"):
                with self.assertRaisesRegex(ValueError, "Execution length status"):
                    calc.reproduce()

    def test_execution_is_independent_of_verdict(self):
        from reproduce import execution_summary
        row = dict(primary="0", rules="0", rule_state="fail", judge="1", fixed_call="returned")
        other = dict(row, primary="1", rule_state="insufficient", fixed_call="type_error")
        summary = execution_summary([row, other])
        self.assertEqual(summary["esr"], 50)
        self.assertEqual(summary["esr_vs_astra_adj"], 2)
        self.assertEqual(summary["astra_adj_vs_primary"], 0)
        with self.assertRaises(ValueError):
            execution_summary([dict(row, fixed_call="none")])

    def test_partial_results_are_rejected(self):
        from unittest.mock import patch
        import reproduce as calc
        read = calc.read
        rows = read("results/outcomes.csv")
        with patch.object(calc, "read", lambda name: rows[:-1] if name == "results/outcomes.csv" else read(name)):
            with self.assertRaises(ValueError):
                reproduce()
