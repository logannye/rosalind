"""Check the public sky commands and a finite grid of small observing histories."""

import io
import itertools
import json
import shutil
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

import astronomy as sky


FIXTURE = Path(__file__).resolve().parent / "sky-example"


class SkyTests(unittest.TestCase):
    def setUp(self):
        workspace = tempfile.TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        root = Path(workspace.name)
        self.raw = root / "raw"
        shutil.copytree(FIXTURE, self.raw)
        self.archive = root / "saved.json"
        self.rules = root / "policies.tsv"
        shutil.copyfile(self.raw / "policies.tsv", self.rules)
        self.pack = ("pack", self.raw, "--out", self.archive)
        self.compare = ("compare", self.archive, "--policies", self.rules)
        self.check = ("check", self.raw, "--policies", self.rules)

    def cli(self, *args, reject=None):
        out, errors = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(errors):
            if reject:
                with self.assertRaises(SystemExit) as error:
                    sky.main(list(map(str, args)))
                self.assertEqual(error.exception.code, 2)
                self.assertIn(reject, errors.getvalue())
                self.assertEqual(out.getvalue(), "")
                return
            sky.main(list(map(str, args)))
        self.assertEqual(errors.getvalue(), "")
        return json.loads(out.getvalue())

    def test_hidden_source_exact_rows_and_new_request(self):
        reference = sky.fresh(self.raw, self.rules)
        summary = self.cli(*self.check)
        self.assertEqual(summary["rows_per_method"], 24)
        saved = self.cli(*self.pack)
        self.assertEqual(saved["archive_sha256"], summary["archive_sha256"])
        self.raw.rename(self.raw.parent / "hidden")
        report = self.cli(*self.compare, "--expect", saved["archive_sha256"])
        self.assertEqual(report["rows"], reference)
        self.assertEqual(report["status"], "partial")
        self.assertEqual(report, self.cli(*self.compare))
        expected = {
            "T-A": (3, [3, 2, 1, 1]),
            "T-B": (2, [1, 1, 1, 1]),
            "T-C": (2, [0, 0, 0, 0]),
            "T-D": (0, [None] * 4),
            "T-E": (1, [0, 0, 0, 0]),
            "T-F": (3, [3, 3, 3, 3]),
        }
        observed = []
        for target, (nights, counts) in expected.items():
            for name, minimum, n in zip(
                ("initial", "stricter", "high", "single"), (3, 3, 3, 1), counts, strict=True
            ):
                decision = "unmeasured" if n is None else ("pass" if n >= minimum else "fail")
                observed.append(
                    dict(
                        target=target,
                        policy=name,
                        observed_nights=nights,
                        qualifying_nights=n,
                        decision=decision,
                    )
                )
        self.assertEqual(report["rows"], observed)
        self.rules.write_text("name\tmin_score_milli\tmin_nights\nstrict\t1000\t1\n")
        revised = self.cli(*self.compare)
        self.assertNotEqual(revised["policies_sha256"], report["policies_sha256"])
        self.assertEqual([r["target"] for r in revised["rows"] if r["decision"] == "pass"], ["T-F"])

    def test_original_snapshot_survives_correction_and_deletion(self):
        original = self.cli(*self.pack)
        before = self.archive.read_bytes()
        detections = self.raw / "detections.tsv"
        content = detections.read_text()
        detections.write_text(content.replace("d03\tv03\t500", "d03\tv03\t820"))
        self.cli(*self.pack, reject="already exists")
        self.assertEqual(self.archive.read_bytes(), before)
        self.assertEqual(self.cli(*self.compare)["rows"][1]["decision"], "fail")
        other = self.archive.with_name("corrected.json")
        revised = self.cli("pack", self.raw, "--out", other)
        self.assertNotEqual(original["archive_sha256"], revised["archive_sha256"])
        self.cli(*self.compare, "--expect", revised["archive_sha256"], reject="wrong snapshot")
        self.assertEqual(
            self.cli("compare", other, "--policies", self.rules)["rows"][1]["decision"], "pass"
        )
        self.assertEqual(sky.fresh(self.raw, self.rules)[1]["decision"], "pass")
        detections.write_text(content.replace("d03\tv03\t500\tclean\n", ""))
        self.assertEqual(sky.fresh(self.raw, self.rules)[0]["qualifying_nights"], 2)
        self.cli(*self.check)
        detections.write_text(content)
        self.assertEqual(self.cli(*self.check)["archive_sha256"], original["archive_sha256"])

    def test_unsupported_or_corrupted_snapshots(self):
        self.cli(*self.pack)
        archive = self.archive.read_text()
        self.archive.write_text(archive.replace('"T-D": {},', ""))
        self.cli(*self.compare, reject="digest mismatch")
        self.archive.write_text(archive.replace('"T-D": {},', '"T-D": {}, "T-D": {},'))
        self.cli(*self.compare, reject="duplicate")
        for old, new, error in (
            ("sky.archive.v1", "sky.archive.v2", "unsupported archive"),
            ('"band": "r"', '"band": "g"', "quality profile"),
            ('"2025-02-01": 900', '"2025-02-01": true', "invalid nightly score"),
            ('"2025-02-01": 900', '"2025-02-01": 499', "invalid nightly score"),
        ):
            with self.subTest(new=new):
                data = json.loads(archive.replace(old, new))
                del data["archive_sha256"]
                data["archive_sha256"] = sky.identity(data)
                self.archive.write_text(json.dumps(data))
                self.cli(*self.compare, reject=error)

    def test_rejected_raw_data_precedes_output(self):
        for filename, old, new, reason in (
            ("targets", "T-C", "T-D", "duplicate ID"),
            ("visits", "v02", "v01", "duplicate ID"),
            ("visits", "T-A", "T-X", "unknown target"),
            ("visits", "DEMO", "OTHER", "only DEMO"),
            ("visits", "00Z", "00", "use UTC"),
            ("detections", "d02", "d01", "duplicate ID"),
            ("detections", "v01", "v00", "unknown visit"),
            ("detections", "900", "1001", "integer score"),
            ("detections", "clean", "unknown", "expected clean"),
        ):
            with self.subTest(new=new):
                path = self.raw / (filename + ".tsv")
                text = path.read_text()
                path.write_text(text.replace(old, new, 1))
                self.cli(*self.pack, reject=reason)
                self.assertFalse(self.archive.exists())
                path.write_text(text)

    def test_no_lowering_rounding_or_policy_aliases(self):
        self.cli(*self.pack)
        text = self.rules.read_text()
        for new in ("499", "500.0", "5e2", "-1", "", "NaN"):
            self.rules.write_text(text.replace("500", new))
            self.cli(*self.compare, reject="policies.tsv:2")
        self.rules.write_text(text.replace("stricter", "initial"))
        self.cli(*self.compare, reject="duplicate ID")

    def test_sql_can_detect_a_wrong_night_boundary(self):
        with patch.object(sky, "night", lambda timestamp: timestamp[:10]):
            self.cli(*self.check, reject="disagrees with raw SQL")
        self.cli(*self.check)

    def test_concentrated_reordered_detections_keep_one_night(self):
        path = self.raw / "detections.tsv"
        original = path.read_text()
        extra = [f"new{i}\tv05\t1000\tclean\n" for i in range(1000)]
        path.write_text(original + "".join(extra))
        first = sky.fresh(self.raw, self.rules)
        captured = self.cli(*self.check)
        path.write_text(original + "".join(reversed(extra)))
        self.assertNotEqual(self.cli(*self.check)["archive_sha256"], captured["archive_sha256"])
        self.assertEqual(first, sky.fresh(self.raw, self.rules))
        self.assertEqual([r["qualifying_nights"] for r in first if r["target"] == "T-B"], [1] * 4)

    def test_truncated_archive_and_recovery(self):
        self.cli(*self.pack)
        before = self.archive.read_bytes()
        self.archive.write_bytes(before[:100])
        self.cli(*self.compare, reject="compare failed")
        self.archive.write_bytes(before)
        self.assertEqual(self.cli(*self.compare)["rows"], sky.fresh(self.raw, self.rules))

    def test_three_visit_grid(self):
        cases = [None, (499, "clean"), (500, "clean"), (900, "clean"), (1000, "masked")]
        visits, detections, targets = {}, {}, []
        times = ("2025-02-01T19:30:00Z", "2025-02-02T01:20:00Z", "2025-02-02T19:30:00Z")
        for index, observations in enumerate(itertools.product(cases, repeat=3)):
            target = f"x{index:03}"
            targets.append(target)
            for j, (obs, stamp) in enumerate(zip(observations, times, strict=True)):
                key = f"{target}-{j}"
                visits[key] = target, stamp
                if obs:
                    detections[key] = (key, *obs)
        rules = {
            f"r{n}_{cut}": (cut, n) for n in (1, 2, 3) for cut in (500, 501, 899, 900, 901, 1000)
        }
        raw = targets, visits, detections, {}
        expected = sky.sql_rows(raw, rules)
        self.assertEqual(len(expected), 125 * 18)
        self.assertEqual(sky.review(sky.capture(raw), rules), expected)
        self.assertEqual(sky.simple_table(raw, rules), expected)

    def test_no_detections_has_a_complete_measured_neighbor(self):
        (self.raw / "targets.tsv").write_text("target\nT-A\n")
        (self.raw / "visits.tsv").write_text(
            "visit\ttarget\tutc\tcamera\tband\nv1\tT-A\t2024-01-01T01:00:00Z\tDEMO\tr\n"
        )
        (self.raw / "detections.tsv").write_text("detection\tvisit\tscore_milli\tquality\n")
        self.cli(*self.pack)
        report = self.cli(*self.compare)
        self.assertEqual(report["status"], "complete")
        self.assertTrue(all(r["qualifying_nights"] == 0 for r in report["rows"]))
        self.cli(*self.check)
