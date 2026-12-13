"""Black-box conformance tests. No native builds, third-party packages, or network."""

import hashlib
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from demo import HERE, PYTHON, TOOL, prepare


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class Builder(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.work = Path(scratch.name)
        self.command = prepare(self.work)
        self.report = self.work / "report"
        self.summary = self.report / "summary.json"
        self.data = self.report / "decisions.tsv"

    def invoke(self, error=None, command=None):
        result = subprocess.run(
            command or self.command, cwd=self.work, text=True, capture_output=True
        )
        if error:
            self.assertEqual(result.returncode, 2, result)
            self.assertIn(error, result.stderr)
            self.assertNotIn("Traceback", result.stderr)
            self.assertEqual(result.stdout, "")
        else:
            self.assertEqual(result.returncode, 0, result.stderr)
        return result.stdout

    def update_hashes(self):
        meta = json.loads(self.summary.read_bytes())
        for name in meta["outputs_sha256"]:
            meta["outputs_sha256"][name] = sha(self.report / name)
        self.summary.write_text(json.dumps(meta))

    def test_copy_and_expected_output(self):
        expected = (HERE / "expected.tsv").read_text()
        self.assertEqual(self.invoke(command=[*PYTHON, HERE / "demo.py"]), expected)
        for name in ("analyze.py", "checked_revisit.py"):
            shutil.copyfile(HERE / name, self.work / name)
        local = list(self.command)
        local[local.index(HERE / "analyze.py")] = self.work / "analyze.py"
        shutil.rmtree(self.work / "archive")
        self.assertEqual(self.invoke(command=local), expected)

    def test_pins_and_completion(self):
        self.invoke("archive SHA-256", [*self.command[:-1], "f" * 64])
        for flag in ("--candidates", "--policies"):
            altered = list(self.command)
            i = altered.index(flag) + 1
            path = self.work / "other.tsv"
            path.write_bytes(altered[i].read_bytes() + b"\n")
            altered[i] = path
            self.invoke("SHA-256 mismatch", altered)
        pin = [*self.command, "--summary-sha256", sha(self.summary)]
        self.invoke(command=pin)
        self.summary.write_bytes(self.summary.read_bytes() + b" ")
        self.invoke("SHA-256 mismatch", pin)
        self.summary.unlink()
        self.invoke("summary.json")

    def test_wrong_order_counts_and_states_even_after_rehashing(self):
        pristine = self.data.read_text().splitlines()
        for number, field, replacement, error in (
            (18, "request", "1", "wrong request"),
            (1, "policy", "higher_quality", "wrong request"),
            (3, "forward", "1", "strand counts"),
            (1, "decision", "fail", "decision disagrees"),
            (1, "transition", "lost", "transition"),
            (7, "measurement", "measured", "zero-depth"),
            (11, "depth", "0", "four dots"),
            (13, "decision", "fail", "missing position"),
            (17, "depth", "1", "identical quality floors"),
        ):
            with self.subTest(number=number, field=field):
                lines = pristine.copy()
                fields = lines[number].split("\t")
                fields[pristine[0].split("\t").index(field)] = replacement
                lines[number] = "\t".join(fields)
                self.data.write_text("\n".join(lines) + "\n")
                self.update_hashes()
                self.invoke(error)

        # Preserve the counts and pass decision but change the repeated request's strand.
        lines = pristine.copy()
        lines[16] = lines[16].replace("\t4\t2\t2\t0\t", "\t4\t2\t1\t1\t")
        self.data.write_text("\n".join(lines) + "\n")
        self.update_hashes()
        self.invoke("inconsistent duplicate")

    def test_late_failures_publish_nothing(self):
        original = self.data.read_text()
        for body, error in (
            (original.rsplit("\n", 2)[0] + "\n", "missing or incomplete"),
            (original + original.splitlines()[-1] + "\n", "extra decision"),
        ):
            self.data.write_text(body)
            self.update_hashes()
            self.invoke(error)
        self.data.write_text(original)
        self.invoke("SHA-256 mismatch")
        bed = self.report / "gaps.bed"
        bed.write_text("toy\t3\t4\ntoy\t3\t4\n")
        self.update_hashes()
        self.invoke("gaps.bed disagrees")

    def test_summary_totals_and_status(self):
        meta = json.loads(self.summary.read_text())
        for key, value, error in (
            ("totals", {**meta["totals"], "pass": 3}, "decision totals"),
            ("status", "complete", "status"),
            ("format", "unknown", "revisit v1"),
            ("requests", 7, "request or recount"),
            ("producer", {"revisit.py": "0" * 64}, "missing revisit producer"),
            ("recounted_loci", 1, "recounted report still has gaps"),
        ):
            self.summary.write_text(json.dumps({**meta, key: value}))
            self.invoke(error)

    def test_definite_decisions_without_exact_counts(self):
        requests, rules = self.work / "one.tsv", self.work / "two.tsv"
        requests.write_text("contig\tpos\tref\talt\ntoy\t4\tA\tC\n")
        rules.write_text("\n".join((TOOL / "demo.tsv").read_text().splitlines()[:3]) + "\n")
        args = ["--candidates", requests, "--policies", rules, "--expect", self.command[-1]]
        for counts, status in (([], "complete"), (["--counts"], "partial")):
            out = self.work / status
            subprocess.run(
                [*PYTHON, TOOL / "revisit.py", self.work / "archive", *args, *counts, "--out", out],
                check=True,
                capture_output=True,
            )
            self.assertEqual(json.loads((out / "summary.json").read_text())["status"], status)
            table = self.invoke(command=[*PYTHON, HERE / "analyze.py", out, *args])
            self.assertTrue(table.endswith("measured\t2\t0\t1\t0\t0\t.\t.\n"), table)
