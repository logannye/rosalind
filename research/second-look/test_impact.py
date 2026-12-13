"""Black-box controls for the regional SNV comparison, including a real revisit."""

import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

import impact

HERE = Path(__file__).resolve().parent
PYTHON = [sys.executable, "-B", "-S"]


class Impact(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.study = self.root / "study"
        shutil.copytree(HERE / "impact-example", self.study)
        self.lock = self.root / "lock"
        self.out = self.root / "result"
        self.truth = self.study / "truth.tsv"

    def invoke(self, command, *extra, error=None, out=None):
        out = out or self.out
        binding = [] if command == "freeze" else ["--lock", self.lock, "--expect", self.expected]
        result = subprocess.run(
            [*PYTHON, HERE / "impact.py", command, self.study, *binding, *extra, "--out", out],
            text=True,
            capture_output=True,
            cwd=self.root,
        )
        self.assertEqual(result.returncode, 2 if error else 0, result.stderr)
        if error:
            self.assertNotIn("Traceback", result.stderr)
            self.assertIn(error, result.stderr)
            self.assertFalse(out.exists())
            return
        digest = hashlib.sha256(out.read_bytes()).hexdigest()
        self.assertEqual(result.stdout.splitlines()[-1], digest)
        return digest

    def freeze(self):
        self.expected = self.invoke("freeze", out=self.lock)

    def protocol(self, **fields):
        path = self.study / "protocol.json"
        path.write_text(json.dumps({**json.loads(path.read_text()), **fields}))

    def test_fixed_workload_includes_preselection_losses(self):
        self.freeze()
        self.invoke("score")
        report = json.loads(self.out.read_text())
        self.assertEqual(report["alleles"], 24)
        self.assertEqual(report["observed_outcome"], "adverse")
        self.assertFalse(report["promotion_authorized"])
        self.assertEqual(report["technical_accuracy"], "not_evaluated")
        contrasts = report["comparisons"]
        self.assertEqual(contrasts["caller"]["median_delta"], "-1/4")
        self.assertIsNone(contrasts["caller"]["family_95_interval"])
        self.assertEqual(contrasts["counts"]["outcome"], "null")
        for arm in report["pooled"].values():
            self.assertEqual(arm["assessed_truth"], 8)
            self.assertEqual(arm["review_slots"], 4)
        observed = report["pooled"]["second_look"]
        for stage in ("not_generated", "filtered", "outside_budget", "reviewed"):
            self.assertEqual(observed["truth_" + stage], 2)
        self.assertEqual(observed["unknown_label_extremes"], ["2/9", "1/3"])
        self.assertEqual(observed["unknown_reviews"], 1)
        self.assertEqual(observed["false_reviews"], 1)

    def test_true_tie_and_invalid_protocol(self):
        self.protocol(review_budget=True)
        self.invoke("freeze", error="positive integer")
        self.protocol(review_budget=2)
        regions = self.study / "regions.tsv"
        original = regions.read_text()
        regions.write_text(original + original.splitlines()[1] + "\n")
        self.invoke("freeze", error="overlapping targets")
        regions.write_text(original)
        self.freeze()
        shutil.copyfile(self.study / "counts.tsv", self.study / "caller.tsv")
        self.invoke("score")
        report = json.loads(self.out.read_text())
        self.assertEqual(report["observed_outcome"], "null")
        self.assertFalse(report["independent_validation"])

    def test_no_assessed_positives(self):
        self.truth.write_text(self.truth.read_text().replace("positive", "unknown"))
        self.freeze()
        self.invoke("score")
        report = json.loads(self.out.read_text())
        self.assertEqual(report["observed_outcome"], "unassessable")
        self.assertIsNone(report["pooled"]["caller"]["assessed_recall"])

    def test_order_statistic_cutoffs(self):
        x = [Fraction(i, 100) for i in range(1, 12)]
        self.assertIsNone(impact.contrast(x[:6])["family_95_interval"])
        self.assertEqual(impact.contrast(x[:7])["family_95_interval"], ["1/100", "7/100"])
        self.assertFalse(impact.contrast(x[:7])["clears_margin"])
        self.assertEqual(impact.contrast(x)["family_95_interval"], ["1/50", "1/10"])
        self.assertTrue(impact.contrast(x)["clears_margin"])

    def test_seal_without_truth_and_reject_changes(self):
        self.freeze()
        self.truth.rename(self.root / "hidden")
        seal = self.invoke("seal", out=self.root / "seal")
        (self.root / "hidden").rename(self.truth)
        self.invoke("score", "--sealed", seal, out=self.root / "verified")
        path = self.study / "caller.tsv"
        lines = path.read_text().splitlines()
        path.write_text("\n".join([lines[0], *reversed(lines[1:])]) + "\n")
        self.invoke("score", "--sealed", seal, error="pre-unblinding")
        self.protocol(review_budget=1)
        self.invoke("score", error="frozen protocol")

    def test_region_label_and_lock_failures(self):
        old = self.truth.read_text()
        for broken, reason in [
            (old.replace("positive", "excluded", 1), "truth.tsv:2"),
            (old.replace("toy\t1", "toy\t5"), "wrong coordinate"),
            (old + old.splitlines()[1] + "\n", "duplicate allele"),
            ("\n".join(old.splitlines()[:-1]), "all three ALTs"),
        ]:
            self.truth.write_text(broken)
            self.invoke("freeze", error=reason)
        self.truth.write_text(old)
        self.freeze()
        self.truth.write_text(old.replace("positive", "negative"))
        self.invoke("score", error="inventory changed")
        self.expected = "0" * 64
        self.invoke("score", error="lock digest")

    def test_short_queues_bad_ranks_and_misalignment(self):
        self.freeze()
        file = self.study / "second_look.tsv"
        old = file.read_text()
        for broken, reason in [
            (old.replace("1\t1\t2\n", "1\t1\t1\n", 1), "unique ranks"),
            (old.replace("1\t1\t2\n", "1\t0\t.\n").replace("1\t1\t3\n", "1\t0\t.\n"), "slots"),
            (old.replace("1\t1\t2\n", "0\t1\t2\n", 1), "nested"),
            (old.replace("toy\t1", "toy\t9"), "wrong coordinate"),
            (
                old.replace("A\tC", "C\tA").replace("A\tG", "C\tG").replace("A\tT", "C\tT"),
                "coverage",
            ),
        ]:
            file.write_text(broken)
            self.invoke("seal", error=reason)

    def test_blinded_adapter(self):
        archive = self.root / "archive"
        subprocess.run(
            [*PYTHON, HERE / "review.py", "demo", "--out", archive], check=True, capture_output=True
        )
        manifest = json.loads((archive / "manifest.json").read_text())
        self.protocol(
            specimens={"SYNTHETIC": manifest["archive_sha256"]},
            review_budget=1,
            cohort="prospective",
        )
        shutil.copyfile(HERE / "demo.tsv", self.study / "policies.tsv")
        candidates = self.root / "candidates.tsv"
        candidates.write_text(
            "contig\tpos\tref\talt\n" + "".join(f"toy\t{i}\tA\tC\n" for i in (1, 2, 3))
        )
        review = self.study / "revisits" / "SYNTHETIC"
        review.parent.mkdir()
        subprocess.run(
            [
                *PYTHON,
                HERE / "revisit.py",
                archive,
                "--candidates",
                candidates,
                "--policies",
                HERE / "demo.tsv",
                "--out",
                review,
            ],
            check=True,
            capture_output=True,
        )
        for path in (
            self.truth,
            self.study / "regions.tsv",
            self.study / "caller.tsv",
            self.study / "counts.tsv",
        ):
            lines = path.read_text().splitlines()
            path.write_text(
                "\n".join(
                    line.replace("demo_1", "SYNTHETIC")
                    for line in lines
                    if not line.startswith("demo_2")
                )
                + "\n"
            )
        self.freeze()
        self.truth.rename(self.root / "hidden")
        priority = ["specimen\tcontig\tpos\tref\talt\tgenerated\tpriority"]
        for i in range(1, 5):
            for alt in "CGT":
                fields = f"1\t{i}" if i < 4 and alt == "C" else "0\t."
                priority.append(f"SYNTHETIC\ttoy\t{i}\tA\t{alt}\t{fields}")
        (self.study / "priority.tsv").write_text("\n".join(priority) + "\n")
        arm = self.root / "arm"
        self.invoke("adapt", out=arm)
        self.assertEqual(
            [line.split("\t")[5:] for line in arm.read_text().splitlines()[1::3]],
            [["1", "1", "1"], ["1", "0", "."], ["1", "0", "."], ["0", "0", "."]],
        )
        shutil.copyfile(arm, self.study / "second_look.tsv")
        seal = self.invoke("seal", out=self.root / "seal")
        (self.root / "hidden").rename(self.truth)
        self.invoke("score", error="pre-unblinding")
        self.invoke("score", "--sealed", seal, out=self.root / "verified")
        meta = review / "summary.json"
        summary = json.loads(meta.read_text())
        for change, error in [
            ({"status": "partial"}, "complete frozen review"),
            ({"sample": "other"}, "complete frozen review"),
            ({"candidates_sha256": "0" * 64}, "candidate list"),
            ({"requests": 2}, "request and outcome totals"),
        ]:
            meta.write_text(json.dumps({**summary, **change}))
            self.invoke("adapt", error=error)
        table = review / "decisions.tsv"
        original = table.read_text()
        for bad, reason in [
            (original.replace("measured", "unmeasured", 1), "definitive decisions"),
            (original.replace("measured\tpass", "measured\tunresolved", 1), "definitive decisions"),
            (original.replace("2\ttoy\t2", "2\ttoy\t1"), "unique requests"),
            (original.replace("5\t2\t2\t0", "5\t2\t2\t1", 1), "contradictory counts"),
        ]:
            table.write_text(bad)
            modified = {
                **summary["outputs_sha256"],
                "decisions.tsv": hashlib.sha256(table.read_bytes()).hexdigest(),
            }
            meta.write_text(json.dumps({**summary, "outputs_sha256": modified}))
            self.invoke("adapt", error=reason)
        table.write_text(original)
        meta.write_text(json.dumps(summary))
        (review / "gaps.bed").write_text("toy\t1\t2\n")
        self.invoke("adapt", error="gaps remain")
