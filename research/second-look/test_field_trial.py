"""Run the field-trial entry points on synthetic ledgers and optional S06 fixtures."""

import hashlib
import importlib.util
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

import field_trial


TOOL = Path(__file__).resolve().with_name("field_trial.py")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class Trial(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.study = self.root / "private"
        self.invoke("demo", "--out", self.study)
        self.lock = self.root / "lock"
        self.out = self.root / "result"
        self.requests = self.study / "requests.tsv"
        self.attempts = self.study / "attempts.tsv"
        self.captures = self.study / "captures.tsv"
        self.plan = self.study / "protocol.json"

    def invoke(self, command, *args, error=None):
        location = [] if command == "demo" else [self.study]
        result = subprocess.run(
            [sys.executable, "-B", "-S", TOOL, command, *location, *args],
            cwd=self.root,
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.returncode, 2 if error else 0, result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        for secret in ("sample_A", "sample_B", str(self.study)):
            self.assertNotIn(secret, result.stdout + result.stderr)
        if error:
            self.assertIn(error, result.stderr)
        return result.stdout.strip()

    def freeze(self):
        registration = self.invoke("register")
        digest = self.invoke("freeze", "--registered", registration, "--out", self.lock)
        self.assertEqual(digest, sha(self.lock))
        self.flags = ["--lock", self.lock, "--expect", digest]

    def score(self, error=None):
        self.invoke("score", *self.flags, "--out", self.out, error=error)
        if error:
            self.assertFalse(self.out.exists())
            return
        report = self.out.read_text()
        self.assertNotIn("sample_", report)
        self.assertNotIn("sha256", report)
        self.assertEqual(self.out.stat().st_mode & 0o077, 0)
        return json.loads(report)

    def test_consecutive_replay_and_retries(self):
        self.freeze()
        result = self.score()
        self.assertEqual(
            result["eligibility"], {"held_out": 3, "development": 1, "out_of_scope": 1}
        )
        arms = result["arms"]
        second = arms["second_look"]
        self.assertEqual(second["verified_offline"], 1)
        self.assertEqual(second["source_access_requests"], 2)
        self.assertEqual(second["assisted_requests"], 1)
        self.assertEqual(second["off_panel_requests"], 1)
        self.assertEqual(second["retries"], 1)
        self.assertEqual(second["outcomes"]["verified"], 3)
        self.assertEqual(second["attempts"]["failed"], 1)
        self.assertEqual(second["elapsed_with_capture_ms"], 19000)
        self.assertEqual(second["active_ms"], 3900)
        self.assertEqual(second["wait_ms"], 2100)
        self.assertEqual(second["stored_bytes"], 600000)
        self.assertEqual(second["bytes_read"], 3025088)
        self.assertEqual(second["one_off_specimens"], 1)
        self.assertEqual(arms["parquet"]["outcomes"]["missing"], 1)
        self.assertEqual(arms["fixed"]["outcomes"]["incomplete"], 1)
        self.assertEqual(arms["full_joint"]["outcomes"]["timeout"], 1)
        self.assertFalse(result["paired_elapsed"])
        self.assertEqual(result["next_step"], "retain_incumbent")
        self.assertEqual(
            result["by_condition"]["archive_cold"]["second_look"]["elapsed_with_capture_ms"], 11000
        )
        for stats in arms.values():
            self.assertEqual(sum(stats["outcomes"].values()), 3)
        self.invoke("score", *self.flags, "--out", self.out, error="fresh output")

    def test_freeze_detects_reassignment_and_dropped_request(self):
        old = self.requests.read_text()
        for bad, error in [
            (old.replace("sample_A", "pilot"), "development specimen"),
            (old.replace("4\t3", "5\t3"), "consecutive"),
            ("\n".join(old.splitlines()[:-1]), "prespecified number"),
            (old.replace("archive\tcold", "archive\twarm", 1), "one archive"),
        ]:
            self.requests.write_text(bad)
            self.invoke("freeze", "--out", self.lock, error=error)
            self.assertFalse(self.lock.exists())
        self.requests.write_text(old)
        self.freeze()
        self.requests.write_text(old.replace("sample_A", "aliased"))
        self.score(error="Frozen enrollment")

    def test_same_parent_and_candidates_must_keep_original_panel_scope(self):
        rows = [line.split("\t") for line in self.requests.read_text().splitlines()]
        rows[4][9] = rows[2][9]

        def write_requests():
            self.requests.write_text("".join("\t".join(row) + "\n" for row in rows))

        write_requests()
        self.invoke("freeze", "--out", self.lock, error="keep off_panel fixed")
        rows[4][7] = rows[2][7]
        write_requests()
        self.freeze()

    def test_capture_failure_with_source_fallback(self):
        self.freeze()
        original = self.captures.read_text()
        self.captures.write_text(
            original.replace("sample_A\tsecond_look\tok", "sample_A\tsecond_look\tfailed")
        )
        self.score("failed capture")
        self.captures.write_text(
            original.replace("sample_A\tincumbent\tok", "sample_A\tincumbent\tfailed")
        )
        result = self.score()
        incumbent = result["arms"]["incumbent"]
        self.assertEqual(incumbent["failed_captures"], 1)
        self.assertEqual(incumbent["capture_ms"], 6000)
        self.assertEqual(incumbent["outcomes"]["verified"], 3)
        self.assertEqual(incumbent["verified_offline"], 0)
        self.assertIn("incomplete_capture_accounting", result["holds"])
        self.assertFalse(result["paired_elapsed"])

    def test_attempt_and_capture_errors(self):
        self.freeze()
        old = self.attempts.read_text()
        rows = old.splitlines()
        for bad, error in [
            ("\n".join([*rows[:2], rows[1], *rows[3:]]), "frozen order"),
            (old.replace("2\tsecond_look", "1\tsecond_look"), "held-out request"),
            (old.replace("60000", "500"), "timing"),
            (old.replace("8192\t0\t0", "8192\t2\t0", 1), "flags"),
            (
                old.replace(
                    "exact\t1\tverified\t8000\t1000\t2000\t8192\t1",
                    "exact\t1\tverified\t8000\t1000\t2000\t8192\t0",
                    1,
                ),
                "exact rerun access",
            ),
        ]:
            self.attempts.write_text(bad)
            self.score(error)
        self.attempts.write_text(old)
        cap = self.captures.read_text()
        self.captures.write_text(cap + cap.splitlines()[1] + "\n")
        self.score("one capture")
        self.captures.write_text(cap.splitlines()[0] + "\n")
        self.assertIn("incomplete_capture_accounting", self.score()["holds"])

    def test_no_eligible_requests_or_private_values(self):
        self.plan.write_text(
            json.dumps({**json.loads(self.plan.read_text()), "target_requests": 1})
        )
        self.requests.write_text("\n".join(self.requests.read_text().splitlines()[:2]) + "\n")
        for path in (self.captures, self.attempts):
            path.write_text(path.read_text().splitlines()[0] + "\n")
        self.freeze()
        report = self.score()
        self.assertEqual(report["eligibility"]["held_out"], 0)
        self.assertIn("no_eligible_requests", report["holds"])
        self.assertEqual(report["paired_elapsed"], {})

    def test_report_independent_of_private_tokens(self):
        self.freeze()
        before = self.score()
        self.out.rename(self.root / "first")
        self.lock.rename(self.root / "initial")
        for path in (self.requests, self.captures):
            path.write_text(path.read_text().replace("sample_A", "other_token"))
        self.freeze()
        self.assertEqual(before, self.score())

    def test_correctness_overrides_all_time_gains(self):
        self.freeze()
        self.attempts.write_text(self.attempts.read_text().replace("incomplete", "wrong"))
        self.assertIn("stop_wrong_answer", self.score()["holds"])

    def test_matched_episodes_and_sign_limits(self):
        self.freeze()
        sheet = self.root / "sheet"
        self.invoke("sheet", *self.flags, "--out", sheet)
        lines = sheet.read_text().splitlines()
        self.assertEqual(len(lines), 19)
        self.assertEqual(lines[-1].split("\t")[:2], ["4", "second_look"])
        completed = [lines[0]]
        for row in lines[1:]:
            i, arm, attempt, *_ = row.split("\t")
            ms = "1000" if arm == "second_look" else "3000"
            completed.append(
                "\t".join(
                    (
                        i,
                        arm,
                        attempt,
                        "verified",
                        ms,
                        "1",
                        "0",
                        "1",
                        str(int(arm != "second_look")),
                        "0",
                        "a" * 64,
                    )
                )
            )
        self.attempts.write_text("\n".join(completed) + "\n")
        result = self.score()
        comparison = result["paired_elapsed"]["incumbent"]
        self.assertEqual(comparison["specimens"], 2)
        self.assertEqual(comparison["median_saving"], str((Fraction(4, 9) + Fraction(1, 3)) / 2))
        self.assertIsNone(comparison["family_95_interval"])
        self.assertIn("synthetic_control_only", result["holds"])
        self.out.rename(self.root / "all_matched")
        self.captures.write_text(
            self.captures.read_text().replace(
                "sample_A\tincumbent\tok", "sample_A\tincumbent\tfailed"
            )
        )
        failed = self.score()
        self.assertFalse(failed["paired_elapsed"])
        self.assertIn("incomplete_capture_accounting", failed["holds"])
        self.assertNotIn("incomplete_comparison", failed["holds"])
        margin = Fraction(1, 4)
        self.assertFalse(field_trial.interval([margin] * 7)["clears_time_threshold"])
        self.assertTrue(field_trial.interval([margin] * 8)["clears_time_threshold"])
        self.assertFalse(field_trial.interval([Fraction(249, 1000)] * 8)["clears_time_threshold"])
        self.assertFalse(
            field_trial.interval([Fraction(0)] + [margin] * 7)["clears_time_threshold"]
        )

    def test_field_registration_and_reference_integrity(self):
        plan = json.loads(self.plan.read_text())
        registered = self.invoke("register")
        self.plan.write_text(json.dumps({**plan, "cohort": "field"}))
        self.invoke("freeze", "--out", self.lock, error="registration")
        self.invoke("freeze", "--registered", registered, "--out", self.lock, error="registration")
        self.freeze()
        cols = self.requests.read_text().splitlines()[2].split("\t")
        root = self.study / "checks" / "2"
        root.mkdir(parents=True)
        record = dict(
            format="rosalind.field-match.v1",
            arm="incumbent",
            request=2,
            specimen=cols[2],
            archive_sha256=cols[8],
            candidates_sha256=cols[9],
            policies_sha256=cols[10],
            require_counts=False,
            method_sha256=plan["methods"]["incumbent"],
            reference_sha256="b" * 64,
            answer_sha256="c" * 64,
        )
        receipt = root / "incumbent.json"

        def update():
            receipt.write_text(json.dumps(record))
            self.attempts.write_text(
                "\n".join(
                    [
                        self.attempts.read_text().splitlines()[0],
                        "2\tincumbent\t1\tverified\t1\t1\t0\t0\t0\t0\t" + sha(receipt),
                    ]
                )
                + "\n"
            )

        update()
        self.score("normalized answer")
        record["answer_sha256"] = "b" * 64
        update()
        self.assertEqual(self.score()["arms"]["incumbent"]["outcomes"]["verified"], 1)

    @unittest.skipUnless(
        importlib.util.find_spec("pysam") and importlib.util.find_spec("blake3"),
        "S06 fixture dependencies unavailable",
    )
    def test_first_complete_offline_review_requires_original_coverage_and_registered_recipe(self):
        import test_revisit

        case = test_revisit.Revisit()
        case.setUp()
        self.addCleanup(case.doCleanups)
        archive = case.pack(cutoff="0")
        case.requests.write_text("contig\tpos\tref\talt\nchrT\t1\tA\tC\n")
        plan = {**json.loads(self.plan.read_text()), "cohort": "field", "target_requests": 1}
        self.plan.write_text(json.dumps(plan))
        header = self.requests.read_text().splitlines()[0]
        self.requests.write_text(
            header
            + f"\n1\t0\tone\theld_out\tarchive\tcold\t0\t0\t{archive}\t{sha(case.requests)}\t{sha(case.policy)}\n"
        )
        self.freeze()
        case.revisit("offline", offline=True)
        report = case.root / "offline"
        receipt = case.root / "observed"
        case.cli(
            "audit",
            "snv",
            case.first,
            "--expect",
            archive,
            *case.args,
            *case.sources,
            *case.ref,
            "--evidence",
            case.case.tsv,
            "--report",
            report,
            "--out",
            receipt,
        )
        dest = self.study / "checks" / "1"
        shutil.copytree(report, dest)
        proof = shutil.copyfile(receipt / "audit.json", dest / "audit.json")
        self.captures.write_text(
            self.captures.read_text().splitlines()[0] + "\none\tsecond_look\tok\t5\t1\t1\t1\n"
        )

        def write_attempt():
            self.attempts.write_text(
                self.attempts.read_text().splitlines()[0]
                + f"\n1\tsecond_look\t1\tverified\t10\t2\t0\t10\t0\t0\t{sha(proof)}\n"
            )

        write_attempt()
        self.assertEqual(self.score()["arms"]["second_look"]["verified_offline"], 1)
        self.out.rename(self.root / "valid")

        # Even a rehashed receipt cannot repair unregistered review code.
        original = proof.read_bytes()
        summary = dest / "summary.json"
        raw = summary.read_bytes()
        changed = json.loads(raw)
        changed["producer"]["revisit.py"] = "0" * 64
        summary.write_text(json.dumps(changed))
        proof.write_text(json.dumps({**json.loads(original), "report_sha256": sha(summary)}))
        write_attempt()
        self.score("registered Second Look recipe")
        matched = json.loads(proof.read_bytes())
        matched["producer"]["revisit.py"] = "0" * 64
        proof.write_text(json.dumps(matched))
        write_attempt()
        self.score("registered Second Look recipe")
        proof.write_bytes(original)
        summary.write_bytes(raw)
        write_attempt()

        self.lock.rename(self.root / "valid-lock")
        self.plan.write_text(
            json.dumps({**plan, "methods": {**plan["methods"], "second_look": "f" * 64}})
        )
        self.freeze()
        self.score("registered Second Look recipe")
        self.lock.rename(self.root / "other-method")
        self.plan.write_text(json.dumps(plan))
        self.requests.write_text(self.requests.read_text().replace("cold\t0\t0", "cold\t0\t1"))
        self.freeze()
        self.score("off_panel requires")

    @unittest.skipUnless(
        importlib.util.find_spec("pysam") and importlib.util.find_spec("blake3"),
        "S06 fixture dependencies unavailable",
    )
    def test_revisit_then_reopen_audited_extension(self):
        import test_revisit

        case = test_revisit.Revisit()
        case.setUp()
        self.addCleanup(case.doCleanups)
        archive = case.pack(omit=(2,))
        common = [
            "snv",
            case.first,
            "--expect",
            archive,
            *case.args,
            *case.sources,
            *case.ref,
            "--evidence",
            case.case.tsv,
        ]
        plan = json.loads(self.plan.read_text())
        self.plan.write_text(json.dumps({**plan, "cohort": "field", "target_requests": 2}))
        request_tail = f"one\theld_out\tarchive\tcold\t0\t1\t{archive}\t{sha(case.requests)}\t{sha(case.policy)}"
        self.requests.write_text(
            self.requests.read_text().splitlines()[0]
            + "\n1\t0\t"
            + request_tail
            + "\n2\t1\t"
            + request_tail
            + "\n"
        )
        self.freeze()
        self.captures.write_text(
            self.captures.read_text().splitlines()[0] + "\none\tsecond_look\tok\t5\t1\t1\t1\n"
        )
        attempts = [self.attempts.read_text().splitlines()[0]]
        for i in (1, 2):
            if i == 1:
                case.revisit("review1", *case.sources, *case.ref)
            else:
                delta = case.root / "review1" / "delta.json"
                case.revisit(
                    "review2", "--delta", delta, "--delta-sha256", sha(delta), offline=True
                )
                common.extend(["--delta", delta])
            report = case.root / f"review{i}"
            check = case.root / f"audit{i}"
            case.cli("audit", *common, "--report", report, "--out", check)
            dest = self.study / "checks" / str(i)
            shutil.copytree(report, dest)
            proof = shutil.copyfile(check / "audit.json", dest / "audit.json")
            attempts.append(
                f"{i}\tsecond_look\t1\tverified\t10\t2\t0\t10\t{2 - i}\t0\t{sha(proof)}"
            )
        self.attempts.write_text("\n".join(attempts) + "\n")
        old = self.attempts.read_text()
        self.attempts.write_text(old.replace("10\t1\t0", "10\t0\t0", 1))
        self.score("raw audit")
        self.attempts.write_text(old)
        table = dest / "decisions.tsv"
        original = table.read_bytes()
        table.write_bytes(original + b"\n")
        self.score("raw audit")
        table.write_bytes(original)
        second = self.score()["arms"]["second_look"]
        self.assertEqual(second["outcomes"]["verified"], 2)
        self.assertEqual(second["verified_offline"], 1)
