"""Validate review exports without running submitted code."""
import json
from pathlib import Path
import re
import unittest

from review.prepare import prepare, examples
from evaluate.v2.catalog import prompt


class ReviewTests(unittest.TestCase):
    def evidence(self, task, stage, values):
        return dict(key=task, stage=stage, seed=42, en=prompt(task, "en", stage),
                    executable=True, code="raise RuntimeError('do not execute')",
                    program_id="hidden", state="fail", reason="hidden", cases=values)

    def test_redaction_and_null(self):
        args, reference = examples("L1Q2", "P0", 42)[0]
        row = self.evidence("L1Q2", "P0", [{"args": args, "output": None}])
        material = prepare(row)
        self.assertFalse({"program_id", "state", "reason", "sha256"} & material.keys())
        self.assertNotEqual(material["id"], prepare(row)["id"])
        self.assertEqual(material["cases"][0]["reference"], reference)
        self.assertIsNone(material["cases"][0]["output"])

    def test_alignment(self):
        args = examples("L1Q2", "P0", 42)[1][0]
        material = prepare(self.evidence("L1Q2", "P0", [{"args": args, "output": False}]))
        self.assertNotIn("reference", material["cases"][0])
        self.assertIs(material["cases"][0]["output"], False)

    def test_no_future_target(self):
        row = self.evidence("L5Q10", "P0", [{"args": [["CCO"]], "output": []}])
        material = prepare(row)
        self.assertTrue(material["await_preference"])
        self.assertNotIn("reference", material["cases"][0])
        self.assertEqual(len(material["en"]), 1)

    def test_practice_uses_current_references(self):
        source = (Path(__file__).resolve().parents[1] / "review/index.html").read_text()
        data = re.search(r'<script id="practice" type="application/json">(.*?)</script>', source, re.S)
        for record in json.loads(data.group(1)):
            self.assertTrue(record["id"].startswith("practice-"))
            self.assertEqual(record["en"], prompt(record["key"], "en", record["stage"]))
            refs = examples(record["key"], record["stage"], 42)
            self.assertEqual([(c["args"], c["reference"]) for c in record["cases"]], refs)
            self.assertNotIn("decision", record)

    def test_worker_messages(self):
        from audit.v2.review_outputs import english_error
        self.assertEqual(english_error("ValueError · \u975e\u6709\u9650\u503c"),
                         "ValueError · Nonfinite value")
        self.assertEqual(english_error("RuntimeError"), "RuntimeError")
