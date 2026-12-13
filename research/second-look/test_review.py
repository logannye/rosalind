"""Black-box controls for the public CLI and the independent review observer."""

import csv
import gzip
import hashlib
import json
import os
import runpy
import subprocess
import sys
import unittest
from pathlib import Path

import archive
import validate_panel

HERE = Path(__file__).resolve().parent
FIXTURES = runpy.run_path(str(HERE.parent / "filter-sensitivity" / "test_cli.py"))
RULES = """name	bq	mapq	min_depth	min_alt	min_strand	min_fraction
original	20	20	1	2	0	1/2
raised	30	40	1	2	0	0.5
"""


class Workflows(unittest.TestCase):
    def setUp(self):
        self.case = FIXTURES["Journey"]()
        self.case.setUp()
        self.addCleanup(self.case.doCleanups)
        self.root = self.case.root
        self.policy = self.root / "requests.tsv"
        self.policy.write_text(RULES)
        self.bundle = self.root / "saved"
        self.output = self.root / "report"

    def invoke(self, *args, error=None):
        offline = args[0] in ("compare", "verify")
        cmd = [sys.executable, "-B", *(["-E", "-S"] if offline else []), HERE / "review.py", *args]
        run = subprocess.run(cmd, cwd=self.root, capture_output=True, text=True)
        self.assertEqual(run.returncode, 2 if error else 0, run.stderr)
        if error:
            self.assertIn(error, run.stderr)
            self.assertNotIn("Traceback", run.stderr)
        return run.stdout

    def pack(self, *extra, error=None):
        self.invoke(
            "pack", self.case.tsv, "--bam", self.case.bam, *extra, "--out", self.bundle, error=error
        )
        if error:
            self.assertFalse(self.bundle.exists())

    def review(self, *extra, error=None):
        result = self.invoke(
            "compare",
            self.bundle,
            "--policies",
            self.policy,
            "--out",
            self.output,
            *extra,
            error=error,
        )
        if error:
            self.assertFalse(self.output.exists())
            return
        summary = json.loads((self.output / "summary.json").read_text())
        self.assertIn(summary["status"].upper(), result)
        for name in ("decisions.tsv", "report.html", "remeasure.bed"):
            self.assertEqual(
                hashlib.sha256((self.output / name).read_bytes()).hexdigest(),
                summary["outputs_sha256"][name],
            )
        with (self.output / "decisions.tsv").open() as f:
            return summary, list(csv.DictReader(f, delimiter="\t"))

    def test_pure_python_demo(self):
        self.invoke("demo", "--out", self.bundle)
        self.policy = HERE / "demo.tsv"
        stats, rows = self.review("--focus")
        self.assertEqual(stats["sample"], "SYNTHETIC")
        self.assertEqual(stats["archive_format"], archive.EXAMPLE)
        self.assertEqual([p["unresolved"] for p in stats["policies"]], [0, 0, 1])
        self.assertEqual(
            [r["transition"] for r in rows if r["policy"] == "higher_quality"],
            ["gained", "lost", "stable_fail"],
        )
        self.assertEqual((self.output / "remeasure.bed").read_text(), "toy\t3\t4\n")
        self.assertEqual(stats["omitted_all_fail_alts"], 9)

    def test_direct_and_relocated_archive(self):
        self.case.fixture()
        self.pack("--retain-alt", "2")
        self.assert_flips_and_zero()

    def assert_flips_and_zero(self):
        new = self.root / "moved"
        self.bundle.rename(new)
        self.bundle = new
        for path in (
            self.case.tsv,
            self.case.receipt,
            self.case.bam,
            Path(str(self.case.bam) + ".bai"),
            self.case.ref,
        ):
            path.unlink(missing_ok=True)
        meta = json.loads((new / "manifest.json").read_text())
        self.invoke("verify", new, "--expect", meta["archive_sha256"])
        self.invoke("verify", new, "--expect", "0" * 64, error="different archive")
        summary, rows = self.review("--expect", meta["archive_sha256"])
        self.assertEqual(summary["zero_depth_loci"], 1)
        self.assertEqual(len(rows), 18)
        self.assertEqual(summary["status"], "complete")
        self.assertEqual(
            [r["transition"] for r in rows if r["alt"] == "C" and r["policy"] == "raised"],
            ["gained", "lost", "stable_fail"],
        )
        self.assertEqual(
            [r["alt_count"] for r in rows if r["alt"] == "C"], ["2", "2", "2", "0", "0", "0"]
        )
        self.assertEqual((self.output / "remeasure.bed").read_bytes(), b"")
        self.output = self.root / "focused"
        focus, subset = self.review("--focus")
        self.assertEqual(focus["omitted_all_fail_alts"], 7)
        self.assertEqual(focus["policies"], summary["policies"])
        self.assertEqual(subset, [r for r in rows if r["pos"] != "3" and r["alt"] == "C"])

    def test_persisted_receipt_and_directed_plan(self):
        self.case.fixture(persisted=True)
        self.pack("--for-policies", self.policy, error="supply --descriptor")
        args = ["--descriptor", self.case.desc]
        plan = json.loads(self.invoke("plan", self.case.tsv, *args, "--policies", self.policy))
        self.assertEqual(plan["for_policies"], dict(detailed_loci=2, detailed_observations=9))
        self.assertEqual(plan["recommended"]["retain_alt"], 2)
        self.pack(*args, "--for-policies", self.policy)
        self.case.desc.unlink()
        self.assert_flips_and_zero()

    def test_source_unavailable_and_strict_batch_exit(self):
        self.case.fixture()
        self.case.bam.unlink()
        self.invoke(
            "pack", self.case.tsv, "--out", self.bundle, "--retain-alt", "2", error="need --bam"
        )
        self.assertFalse(self.bundle.exists())
        self.invoke("pack", self.case.tsv, "--out", self.bundle, "--retain-alt", "none")
        result = subprocess.run(
            [
                sys.executable,
                "-B",
                "-E",
                "-S",
                HERE / "review.py",
                "compare",
                self.bundle,
                "--policies",
                self.policy,
                "--out",
                self.output,
                "--require-complete",
            ],
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.returncode, 3, result.stderr)
        summary = json.loads((self.output / "summary.json").read_text())
        self.assertEqual(summary["status"], "partial")
        self.assertFalse(summary["bam_checked_at_capture"])

    def test_holes_and_no_overwrite(self):
        self.case.fixture()
        self.pack("--retain-alt", "none")
        summary, rows = self.review("--focus")
        self.assertEqual(summary["status"], "partial")
        self.assertEqual(summary["policies"][1]["unresolved"], 2)
        self.assertEqual([r["depth"] for r in rows if r["policy"] == "raised"], [".", "."])
        self.assertEqual((self.output / "remeasure.bed").read_text(), "chrT\t0\t1\nchrT\t1\t2\n")
        self.invoke(
            "compare",
            self.bundle,
            "--out",
            self.output,
            "--policies",
            self.policy,
            error="already exists",
        )
        self.assertEqual(json.loads((self.output / "summary.json").read_text()), summary)

    def test_offline_receipt_must_assign_sample_to_unique_groups(self):
        self.case.fixture()
        claim = json.loads(self.case.receipt.read_text())
        scope = json.loads(claim["params"]["evidence.sample_scope"])

        def update(**values):
            claim["params"]["evidence.sample_scope"] = json.dumps({**scope, **values})
            FIXTURES["seal"](claim)
            self.case.receipt.write_text(json.dumps(claim))

        for fields, error in [
            ({"selected_sample": "other"}, "sample assignment"),
            ({"declared_samples": ["other"]}, "sample assignment"),
            ({"read_groups": scope["read_groups"] * 2}, "unique read group"),
        ]:
            update(**fields)
            self.invoke("plan", self.case.tsv, "--policies", self.policy, error=error)
            self.invoke(
                "pack", self.case.tsv, "--retain-alt", "none", "--out", self.bundle, error=error
            )
            self.assertFalse(self.bundle.exists())
        update(read_groups=[*scope["read_groups"], {"id": "second", "sample": "one"}])
        self.invoke("plan", self.case.tsv, "--policies", self.policy)
        self.invoke("pack", self.case.tsv, "--retain-alt", "none", "--out", self.bundle)
        summary, _ = self.review()
        self.assertEqual(summary["sample"], "one")

    def test_input_identity_and_late_failure(self):
        self.case.fixture()
        bam = self.case.bam.read_bytes()
        self.case.bam.write_bytes(bam + b"x")
        self.pack("--retain-alt", "none", error="differs from the extraction")
        self.case.bam.write_bytes(bam)
        self.case.tsv.write_bytes(self.case.tsv.read_bytes().replace(b"chrT\t3", b"chrT\t4"))
        self.pack("--retain-alt", "2", error="TSV digest")
        self.assertFalse(list(self.root.glob(".second-look-*")))

    def test_bad_rules_refuse_before_publication(self):
        self.case.fixture()
        self.pack("--retain-alt", "1")
        for original, bad, error in (
            ("30", "19", "lower floors"),
            ("raised", "original", "unique"),
            ("0.5", "NaN", "decimal"),
            ("20", "21", "first policy"),
            ("1/2", "3/2", "fraction"),
            ("30", "255", "lower floors"),
        ):
            self.policy.write_text(RULES.replace(original, bad))
            self.review(error=error)

    def test_payload_and_manifest_corruption(self):
        self.case.fixture()
        self.pack("--retain-alt", "0")
        data = self.bundle / archive.PAYLOAD
        meta = self.bundle / "manifest.json"
        payload = data.read_bytes()
        data.write_bytes(payload[:-1])
        self.review(error="payload hash")
        data.write_bytes(payload)
        info = json.loads(meta.read_text())
        info["sample"] = "other"
        meta.write_text(json.dumps(info))
        self.review(error="identity mismatch")

    def test_hashes_alone_cannot_excuse_invalid_detail(self):
        self.case.fixture()
        self.pack("--retain-alt", "2")
        data = self.bundle / archive.PAYLOAD
        meta = self.bundle / "manifest.json"
        records = list(map(json.loads, gzip.decompress(data.read_bytes()).splitlines()))
        records[1][-1][0][-1] += 1
        data.write_bytes(gzip.compress(b"".join(json.dumps(r).encode() + b"\n" for r in records)))
        info = json.loads(meta.read_text())
        del info["archive_sha256"]
        info["payload_sha256"] = archive.digest(data)
        info["archive_sha256"] = archive.identity(info)
        meta.write_text(json.dumps(info))
        self.review(error="joint counts contradict")

    @unittest.skipUnless(os.getenv("ROSALIND_SENSITIVITY_BINARY"), "requires hosted native build")
    def test_native_bridge(self):
        self.case.make_reads()
        self.case.tsv.unlink()
        self.case.receipt.unlink()
        subprocess.run(
            [
                os.environ["ROSALIND_SENSITIVITY_BINARY"],
                "analyze",
                "evidence",
                "--reference",
                self.case.ref,
                "--alignments",
                self.case.bam,
                "--sample",
                "one",
                "--regions",
                self.case.bed,
                "--memory-budget-mb",
                "256",
                "--output",
                self.case.tsv,
            ],
            check=True,
        )
        self.pack("--for-policies", self.policy)
        self.assert_flips_and_zero()


class Observer(unittest.TestCase):
    def test_oracle_rejects_wrong_locus_counts_and_decisions(self):
        key = ["chrT", "1", "A", "C", "raised"]
        row = [*key, "pass", "joint", "2", "2", "2", "0", "gained"]

        def inspect(r):
            return validate_panel.inspect_row(r, "case", key, False, True, (2, 2, 2, 0), True, True)

        self.assertEqual(inspect(row), ("pass", "gained", True))
        for index, value in [(0, "other"), (5, "unresolved"), (5, "fail"), (8, "1"), (-1, "lost")]:
            damaged = list(row)
            damaged[index] = value
            with self.assertRaises(ValueError):
                inspect(damaged)
