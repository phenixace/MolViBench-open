import csv
import gzip
import json
import tempfile
import unittest
from pathlib import Path

from programs import RESULTS, key, programs, verify


class ProgramArchiveTests(unittest.TestCase):
    def test_archive_matches_coding_decisions(self):
        with (RESULTS / "outcomes.csv").open(encoding="utf-8-sig", newline="") as stream:
            rows = {key(r): r for r in csv.DictReader(stream) if r["scope"] != "chemistry"}
        total, available = verify()
        self.assertEqual(total, len(rows))
        self.assertGreater(available, 0)
        digests = {}
        carried = {}
        for record in programs():
            k = key(record)
            row = rows[k]
            status = record["status"]
            digests[k] = record["sha256"]
            if row["primary"] == "1" or row["fixed_call"] == "returned":
                self.assertTrue(record["code"], k)
            if "fragment" in record:
                self.assertTrue(record["fragment"].strip())
                self.assertEqual(status, "inherited")
            if status == "mixed_response":
                self.assertEqual(row["fixed_call"], "syntax")
            if status == "inherited":
                stage = record["source_stage"]
                self.assertLess(stage, row["stage"])
                if stage == "P0" and ("dialogue_P0", *k[1:]) in rows:
                    stage = "dialogue_P0"
                carried[k] = (stage, *k[1:])
            elif record["code"] is not None:
                self.assertEqual(record["source_stage"], row["stage"])
                self.assertEqual(status, "submitted")
            else:
                self.assertIsNone(record["source_stage"])
                self.assertIn(status, {"no_program", "length_limit", "mixed_response"})
            self.assertEqual(status == "length_limit", row["decision"] == "length")
        for k, source in carried.items():
            self.assertTrue(digests[k])
            self.assertEqual(digests[k], digests[source])

    def test_tampered_code_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "data.jsonl.gz"
            record = dict(scope="P0", configuration="example", task_id="L1Q1",
                          code="pass", sha256="0" * 64)
            with gzip.open(path, "wt", encoding="utf-8") as stream:
                stream.write(json.dumps(record))
            with self.assertRaisesRegex(ValueError, "checksum mismatch"):
                list(programs(path))
