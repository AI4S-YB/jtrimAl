# SPDX-License-Identifier: GPL-3.0-or-later
"""Test the evidence gate without relying on local runs or changing a README."""
import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import validation_summary as summary


class SummaryTest(unittest.TestCase):
    def setUp(self):
        self.work = tempfile.TemporaryDirectory()
        self.addCleanup(self.work.cleanup)
        self.root = Path(self.work.name)
        self.output = self.root / "summary.json"
        self.readme = self.root / "README.md"
        self.markers = ("verification-table", "verification-provenance", "scale-table", "mega-table")
        self.before = "\n".join("<!-- %s:start -->\nold content\n<!-- %s:end -->" % (name, name)
                                for name in self.markers) + "\n"
        self.readme.write_text(self.before, encoding="utf-8")
        self.output.write_text("old JSON\n", encoding="utf-8")
        paths = patch.multiple(summary, ROOT=self.root, WORK=self.root, OUTPUT=self.output, README=self.readme)
        paths.start()
        self.addCleanup(paths.stop)

    def record(self, label, *entries, jar="1" * 64, skipped=None, end=True, changed_jar=False):
        path = self.root / ("run-" + label)
        path.mkdir()
        commit = "a" * 40
        data = {
            "provenance": {"commit": commit, "dirty_files": [],
                           "jar": {"sha256": jar, "bytes": 100, "build_jdk_spec": "11"},
                           "reference_binaries": {}, "environment": {"uname": "Linux test 5.15", "nice": 0}},
            "gates": [dict(name=name, rc=code, summary=counts) for name, code, counts in entries],
            "skipped": skipped or {},
        }
        if end:
            data["tree_at_end"] = {"commit": commit, "dirty_files": []}
            data["input_hashes_at_end"] = {"jar": "0" * 64 if changed_jar else jar, "reference_binaries": {}}
        (path / "gates.json").write_text(json.dumps(data), encoding="utf-8")
        return str(path)

    def main(self, *args):
        with patch.object(sys, "argv", ["validation_summary.py", *args]), \
                contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            return summary.main()

    def unchanged(self):
        self.assertEqual(self.before, self.readme.read_text(encoding="utf-8"))
        self.assertEqual("old JSON\n", self.output.read_text(encoding="utf-8"))

    def test_rejects_later_pass_overwriting_a_failure(self):
        failed = self.record("A", ("generate", 1, {}))
        passed = self.record("B", ("generate", 0, {}))
        with self.assertRaisesRegex(SystemExit, "non-overlapping"):
            self.main("--run", failed, "--run", passed, "--allow-partial", "--render")
        self.unchanged()

    def test_rejects_overlap_in_additional_build(self):
        original = self.record("A", ("generate", 0, {}))
        failed = self.record("B", ("generate", 1, {}), jar="2" * 64)
        passed = self.record("C", ("generate", 0, {}), jar="2" * 64)
        with self.assertRaisesRegex(SystemExit, "non-overlapping"):
            self.main("--run", original, "--other-build", failed, "--other-build", passed, "--allow-partial")
        self.unchanged()

    def test_success_without_report_is_a_failure(self):
        run = self.record("A", ("quick", 0, {}))
        self.assertEqual(1, self.main("--run", run, "--allow-partial", "--render"))
        self.unchanged()

    def test_skipped_gate_requires_allow_partial(self):
        run = self.record("A", ("generate", 0, {}), skipped={"pfam": "no data"})
        with patch.object(summary.run_full, "GATE_NAMES", ["generate", "pfam"]):
            with self.assertRaisesRegex(SystemExit, "do not cover: pfam"):
                self.main("--run", run)
            self.assertEqual(0, self.main("--run", run, "--allow-partial", "--no-write"))
        self.unchanged()

    def test_merge_allows_a_rerun_of_a_previously_skipped_gate(self):
        earlier = self.record("A", ("generate", 0, {}), skipped={"pfam": "no data"})
        later = self.record("B", ("pfam", 0, {"pass": 1, "total": 1, "fail": 0}))
        with patch.object(summary.run_full, "GATE_NAMES", ["generate", "pfam"]):
            self.assertEqual(0, self.main("--run", earlier, "--run", later))
        data = json.loads(self.output.read_text(encoding="utf-8"))
        self.assertEqual({}, data["skipped_gates"])
        self.assertEqual([], data["gates_not_run"])

    def test_rejects_changed_input(self):
        run = self.record("A", ("generate", 0, {}), changed_jar=True)
        with self.assertRaisesRegex(SystemExit, "binaries changed"):
            self.main("--run", run, "--allow-partial")
        self.unchanged()

    def test_rejects_interrupted_run(self):
        run = self.record("A", ("generate", 0, {}), end=False)
        with self.assertRaisesRegex(SystemExit, "not recorded when the run ended"):
            self.main("--run", run, "--allow-partial")
        self.unchanged()

    def test_no_write_applies_to_both_outputs(self):
        run = self.record("A", ("generate", 0, {}))
        self.assertEqual(0, self.main("--run", run, "--allow-partial", "--render", "--no-write"))
        self.unchanged()

    def test_committed_provenance_does_not_include_machine_paths(self):
        run = self.record("A", ("generate", 0, {}))
        path = Path(run) / "gates.json"
        data = json.loads(path.read_text(encoding="utf-8"))
        data["provenance"]["jar"]["path"] = "java/target/trimal.jar"
        data["provenance"]["environment"]["uname"] = "Linux private-host 5.15 x86_64 GNU/Linux"
        data["gates"][0]["command"] = ["/usr/bin/python3", "verify/suite.py", "--jar",
                                        "/private/checkout/java/target/trimal.jar"]
        path.write_text(json.dumps(data), encoding="utf-8")
        self.assertEqual(0, self.main("--run", run, "--allow-partial"))
        text = self.output.read_text(encoding="utf-8")
        self.assertNotIn("private", text)
        self.assertIn("Linux 5.15", text)
        self.assertEqual(["python3", "verify/suite.py", "--jar", "java/target/trimal.jar"],
                         json.loads(text)["gates"]["generate"]["command"])

    def test_subsecond_timings_do_not_round_to_zero(self):
        row = summary.timing_table([("wide", 0.021, 0.105)], "Job")[2]
        self.assertEqual("| `wide` | 0.021 s | 0.105 s | 0.2× |", row)

    def test_partial_render_does_not_keep_old_timings(self):
        run = self.record("A", ("generate", 0, {}))
        self.assertEqual(0, self.main("--run", run, "--allow-partial", "--render"))
        text = self.readme.read_text(encoding="utf-8")
        self.assertNotIn("old content", text)
        self.assertEqual(2, text.count("No completed timing run for this build."))


if __name__ == "__main__":
    unittest.main()
