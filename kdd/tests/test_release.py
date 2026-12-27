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
        with (ROOT / "audit/v2/transfer_pilot/chemistry.jsonl").open(encoding="utf-8") as f:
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
        import evaluate

        for lang in ("en", "cn"):
            initial = list(messages(lang=lang))
            self.assertEqual(getattr(evaluate, "SYSTEM_PROMPT_" + lang.upper()), get_system_prompt(lang))
            self.assertEqual(evaluate.make_prompt_basic("test", lang), initial_request("test", lang))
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
        main = [r for r in data if r["scope"] == "P0"]
        configs = {r["configuration"]: r["display"] for r in read("results/configurations.csv")}
        scores, stats = reproduce()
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

    def test_partial_results_are_rejected(self):
        from unittest.mock import patch
        import reproduce as calc
        read = calc.read
        rows = read("results/outcomes.csv")
        with patch.object(calc, "read", lambda name: rows[:-1] if name == "results/outcomes.csv" else read(name)):
            with self.assertRaises(ValueError):
                reproduce()
