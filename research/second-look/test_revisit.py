"""Black-box ordered requests, source admission, snapshot bounds and independent fresh evidence."""

import csv
import itertools
import json
import os
import subprocess
import sys
import unittest
from pathlib import Path

import pysam

import archive
import cohort
from test_review import FIXTURES, HERE, RULES

REQUESTS = """contig	pos	ref	alt
chrT	2	A	C
chrT	1	A	G
chrT	3	A	C
chrT	1	A	C
chrT	2	A	C
"""


def table(path):
    with path.open() as src:
        return list(csv.DictReader(src, delimiter="\t"))


class Revisit(unittest.TestCase):
    def setUp(self):
        self.case = FIXTURES["Journey"]()
        self.case.setUp()
        self.addCleanup(self.case.doCleanups)
        self.root = self.case.root
        self.policy = self.root / "rules.tsv"
        self.policy.write_text(RULES)
        self.requests = self.root / "candidates.tsv"
        self.requests.write_text(REQUESTS)
        self.args = ["--policies", self.policy, "--candidates", self.requests]
        self.sources = ["--bam", self.case.bam, "--receipt", self.case.receipt]
        self.ref = ["--reference", self.root / "ref.fa"]
        self.first = self.root / "one"
        self.roster = self.root / "roster.tsv"

    def cli(self, program, *args, code=0, message=None, offline=False):
        proc = subprocess.run(
            [
                sys.executable,
                "-B",
                *(["-E", "-S"] if offline else []),
                HERE / (program + ".py"),
                *args,
            ],
            cwd=self.root,
            text=True,
            capture_output=True,
        )
        self.assertEqual(proc.returncode, code, proc.stdout + proc.stderr)
        self.assertNotIn("Traceback", proc.stderr)
        if message:
            self.assertIn(message, proc.stderr)
        return proc.stdout

    def pack(self, sample="one", omit=(), cutoff="none", name=None):
        case = self.case
        case.receipt.write_bytes(FIXTURES["FIXTURE"].with_suffix(".manifest.json").read_bytes())
        case.fixture()
        data = json.loads(case.receipt.read_text())
        params = data["params"]
        argv = json.loads(params["command_argv"])
        digest = FIXTURES["digest"]
        if sample != "one":
            with pysam.AlignmentFile(str(case.bam), "rb") as stream:
                header = stream.header.to_dict()
                header["RG"][0]["SM"] = sample
                with pysam.AlignmentFile(str(self.root / "second.bam"), "wb", header=header) as out:
                    for read in stream:
                        read.query_qualities = [60 - read.query_qualities[0]]
                        out.write(read)
            (self.root / "second.bam").replace(case.bam)
            pysam.index(str(case.bam))
            params["evidence.sample_scope"] = params["evidence.sample_scope"].replace(
                '"one"', json.dumps(sample)
            )
            for i, path in enumerate((case.bam, Path(str(case.bam) + ".bai"))):
                field = data["inputs"][i]
                argv[argv.index("@in:" + field["blake3"])] = "@in:" + digest(path)
                field["blake3"] = digest(path)
            case.tsv.write_text(case.tsv.read_text().replace("20:3,40:2", "20:2,40:3"))
        for opt, path in (
            ("--reference", case.ref),
            ("--reference-fai", Path(str(case.ref) + ".fai")),
        ):
            data["inputs"].append({"path": str(path), "blake3": digest(path)})
            argv.extend([opt, "@in:" + digest(path)])
        rows = case.tsv.read_text().splitlines(keepends=True)
        case.tsv.write_text("".join(row for i, row in enumerate(rows) if i not in omit))
        data["measurements"]["execution.emitted_loci"] = str(3 - len(omit))
        argv[argv.index("-o") + 1] = "@out:" + digest(case.tsv)
        params["command_argv"] = json.dumps(argv)
        data["outputs"][0]["blake3"] = digest(case.tsv)
        FIXTURES["seal"](data)
        case.receipt.write_text(json.dumps(data))
        root = self.root / (name or sample)
        self.cli(
            "review", "pack", case.tsv, "--bam", case.bam, "--retain-alt", cutoff, "--out", root
        )
        return archive.manifest(root)["archive_sha256"]

    def revisit(self, name, *extra, source=None, **kw):
        out = self.root / name
        self.cli("revisit", source or self.first, *self.args, *extra, "--out", out, **kw)
        if kw.get("code") == 2:
            self.assertFalse(out.exists())
            return
        meta = json.loads((out / "summary.json").read_text())
        for file, digest in meta["outputs_sha256"].items():
            self.assertEqual(archive.digest(out / file), digest)
        return meta, table(out / "decisions.tsv")

    def test_only_gaps_extended_then_offline_and_fresh(self):
        before = self.pack(omit=(2,))
        meta, rows = self.revisit("partial", "--require-complete", code=3, offline=True)
        self.assertEqual(
            [r["measurement"] for r in rows[::2]],
            ["unmeasured", "measured", "zero_depth", "measured", "unmeasured"],
        )
        self.assertEqual((self.root / "partial/gaps.bed").read_text(), "chrT\t0\t1\nchrT\t1\t2\n")
        self.revisit("missing", *self.sources, code=2, message="--reference")
        meta, completed = self.revisit("filled", *self.sources, *self.ref, "--require-complete")
        self.assertEqual(meta["recounted_loci"], 2)
        self.assertEqual(
            [r["transition"] for r in completed[1::2]],
            ["lost", "stable_fail", "stable_fail", "gained", "lost"],
        )
        self.assertEqual(archive.manifest(self.first)["archive_sha256"], before)
        delta = self.root / "filled/delta.json"
        pin = ["--delta", delta, "--delta-sha256", archive.digest(delta)]
        self.case.bam.unlink()
        self.case.ref.unlink()
        self.case.receipt.unlink()
        meta, replayed = self.revisit("offline", *pin, offline=True)
        self.assertEqual(meta["recounted_loci"], 0)
        self.assertEqual(replayed, completed)
        self.pack(name="fresh", cutoff="0")
        _, fresh = self.revisit("clean", source=self.root / "fresh")
        self.assertEqual(fresh, completed)
        self.revisit("stale", *pin, source=self.root / "fresh", code=2, message="parent")
        delta.write_bytes(delta.read_bytes() + b" ")
        self.revisit("changed", *pin, code=2, message="delta hash")

    def test_separate_counts_and_decisions(self):
        self.pack()
        self.requests.write_text("contig\tpos\tref\talt\nchrT\t1\tA\tG\n")
        meta, rows = self.revisit("enough", *self.sources)
        self.assertEqual(
            (meta["status"], meta["recounted_loci"], rows[1]["depth"]), ("complete", 0, ".")
        )
        meta, rows = self.revisit("counts", *self.sources, "--counts")
        self.assertEqual(
            (meta["recounted_loci"], rows[1]["depth"], rows[1]["alt_count"]), (1, "2", "0")
        )

    def test_ref_and_source_conflicts(self):
        self.pack(omit=(2,))
        for i, change in enumerate(("1\tT\tG", "1\tA\tA", "0\tA\tC")):
            self.requests.write_text(REQUESTS.replace("1\tA\tG", change))
            self.revisit(f"bad{i}", code=2, message=":5:" if not i else ":3:")
        self.requests.write_text(REQUESTS.replace("chrT", "chrT\x00ALIAS"))
        self.revisit("alias", *self.sources, *self.ref, code=2, message="visible ASCII")
        self.requests.write_text(REQUESTS.replace("2\tA\tC", "2\tG\tC"))
        self.revisit("wrong", *self.sources, *self.ref, code=2, message="REF differs")
        self.requests.write_text(REQUESTS)
        self.case.ref.write_text(">chrT\nAAG\n")
        self.revisit("drift", *self.sources, *self.ref, code=2, message="original indexed FASTA")
        self.pack("two")
        self.revisit("mismatch", *self.sources, *self.ref, code=2, message="does not match")

    def cohort_run(self, name, *extra, code=0, message=None, k=1, pin=None):
        out = self.root / name
        self.cli(
            "cohort",
            self.roster,
            "--expect",
            pin or archive.digest(self.roster),
            *self.args,
            "--at-least",
            str(k),
            "--out",
            out,
            *extra,
            offline=True,
            code=code,
            message=message,
        )
        if code == 2:
            self.assertFalse(out.exists())
            return
        return table(out / "aggregate.tsv")

    def make_roster(self):
        first = self.pack(cutoff="0")
        second = self.pack("two", cutoff="0")
        self.roster.write_text(
            "sample\tarchive\tarchive_sha256\tdelta\tdelta_sha256\n"
            f"one\tone\t{first}\t.\t.\ntwo\ttwo\t{second}\t.\t.\nmissing\t.\t.\t.\t.\n"
        )

    def test_snapshot_and_aggregate(self):
        self.make_roster()
        full = self.cohort_run("all", "--require-complete", code=3)
        early = self.cohort_run("early", "--aggregate-only")
        self.assertFalse((self.root / "early/members.tsv").exists())
        members = table(self.root / "all/members.tsv")
        self.assertEqual(len(members), 30)
        # Independently enumerated from CCAAA and CCAA, reversing quality bins for sample two.
        expect = {"one": "1000000110", "two": "1100000011"}
        for sample, pattern in expect.items():
            subset = [r for r in members if r["sample"] == sample]
            self.assertEqual(
                "".join("1" if r["decision"] == "pass" else "0" for r in subset), pattern
            )
        self.assertTrue(all(r["measurement"] == "missing" for r in members[20:]))
        for i, (a, b) in enumerate(zip(full, early, strict=True)):
            yes = sum(int(p[i]) for p in expect.values())
            self.assertEqual(
                (int(a["lower"]), int(a["upper"]), int(a["denominator"])), (yes, yes + 1, 3)
            )
            self.assertEqual(a["decision"], "pass" if yes else "unresolved")
            self.assertEqual(a["decision"], b["decision"])
            self.assertLessEqual(int(b["lower"]), yes)
            self.assertGreaterEqual(int(b["upper"]), yes + 1)
        self.assertTrue(any(int(row["skipped"]) for row in early))
        highs = self.cohort_run("unanimous", "--aggregate-only", k=3)
        self.assertTrue(any(r["decision"] == "fail" and int(r["skipped"]) for r in highs))

    def test_changed_roster_and_corrupt_late_member(self):
        self.make_roster()
        original = self.roster.read_text()
        key = archive.digest(self.roster)
        self.roster.write_text(original.split("missing")[0])
        self.cohort_run("changed", pin=key, code=2, message="roster mismatch")
        self.roster.write_text(original.replace("two\ttwo", "one\ttwo"))
        self.cohort_run("duplicate", code=2, message="unique")
        self.roster.write_text(original.replace("two\ttwo", "renamed\ttwo"))
        self.cohort_run("other", code=2, message="wrong named sample")
        self.roster.write_text(original)
        self.requests.write_text("contig\tpos\tref\talt\nchrT\t2\tA\tC\n")
        (self.root / "two" / archive.PAYLOAD).write_bytes(b"broken")
        self.cohort_run("late", "--aggregate-only", code=2, message="payload hash")

    @unittest.skipUnless(os.getenv("ROSALIND_SENSITIVITY_BINARY"), "requires hosted native build")
    def test_hosted_scheduled_extraction_through_replay_audit(self):
        case = self.case
        case.make_reads()
        case.tsv.unlink()
        case.receipt.unlink()
        case.bed.write_text("chrT\t0\t1\nchrT\t2\t3\n")
        subprocess.run(
            [
                os.environ["ROSALIND_SENSITIVITY_BINARY"],
                "analyze",
                "evidence",
                "--reference",
                case.ref,
                "--alignments",
                case.bam,
                "--sample",
                "one",
                "--regions",
                case.bed,
                "--memory-budget-mb",
                "256",
                "--output",
                case.tsv,
            ],
            check=True,
        )
        captured = self.cli(
            "schedules",
            case.tsv,
            "--bam",
            case.bam,
            "--retain-alt",
            "0",
            "--schedule",
            "tile",
            "--out",
            self.first,
        )
        sha = json.loads(captured)["archive_sha256"]
        result, _ = self.revisit(
            "hosted", *self.sources, *self.ref, "--expect", sha, "--counts", "--require-complete"
        )
        self.assertEqual(result["recounted_loci"], 1)
        self.cli(
            "audit",
            "snv",
            self.first,
            "--expect",
            sha,
            *self.args,
            *self.sources,
            *self.ref,
            "--evidence",
            case.tsv,
            "--report",
            self.root / "hosted",
            "--out",
            self.root / "audit",
        )

    def test_cohort_refuses_different_reference_even_at_matching_bases(self):
        self.make_roster()
        path = self.root / "two/manifest.json"
        info = json.loads(path.read_text())
        key = info.pop("archive_sha256")
        info["source"]["reference_blake3"] = "e" * 64
        info["archive_sha256"] = archive.identity(info)
        path.write_text(json.dumps(info))
        self.roster.write_text(self.roster.read_text().replace(key, info["archive_sha256"]))
        self.cohort_run(
            "different", "--aggregate-only", code=2, message="reference or quality floors"
        )

    def test_mixed_missing_quality_requires_native_evidence(self):
        case = self.case
        original = case.make_reads

        def mixed():
            original()
            other = self.root / "mixed.bam"
            with (
                pysam.AlignmentFile(str(case.bam), "rb") as src,
                pysam.AlignmentFile(str(other), "wb", header=src.header) as out,
            ):
                for read in src:
                    if read.reference_start == 1:
                        read.query_sequence = "AC"
                        read.query_qualities = [255, 40]
                        read.cigarstring = "1S1M"
                    out.write(read)
            other.replace(case.bam)
            pysam.index(str(case.bam))

        case.make_reads = mixed
        self.pack(omit=(2,))
        self.revisit("mixed", *self.sources, *self.ref, code=2, message="unavailable quality array")

    def test_delta_cohort_keeps_unmeasured_and_missing_separate(self):
        first = self.pack(omit=(2,))
        self.requests.write_text("contig\tpos\tref\talt\nchrT\t2\tA\tC\n")
        saved, _ = self.revisit("extended", *self.sources, *self.ref)
        sha = saved["outputs_sha256"]["delta.json"]
        second = self.pack("two", omit=(2,))
        self.roster.write_text(
            "sample\tarchive\tarchive_sha256\tdelta\tdelta_sha256\n"
            f"one\tone\t{first}\textended/delta.json\t{sha}\n"
            f"two\ttwo\t{second}\t.\t.\nabsent\t.\t.\t.\t.\n"
        )
        for k in (1, 2, 3):
            full = self.cohort_run(f"all{k}", k=k)
            fast = self.cohort_run(f"only{k}", "--aggregate-only", k=k)
            self.assertEqual(
                [(r["lower"], r["upper"], r["missing"], r["unmeasured"]) for r in full],
                [("1", "3", "1", "1"), ("0", "2", "1", "1")],
            )
            self.assertEqual([r["decision"] for r in full], [r["decision"] for r in fast])

    def test_replay_audit_raw_oracle_and_interruption(self):
        sha = self.pack(omit=(2,))
        args = [
            "snv",
            self.first,
            "--expect",
            sha,
            *self.args,
            *self.sources,
            *self.ref,
            "--evidence",
            self.case.tsv,
        ]
        self.revisit("pending")
        report = self.root / "pending"
        self.cli("audit", *args, "--report", report, "--out", self.root / "check1")
        stats = json.loads((self.root / "check1/audit.json").read_text())["result"]
        self.assertEqual(stats["unmeasured"], 4)
        self.assertEqual(stats["uncertain"], 1)
        self.revisit("filled", *self.sources, *self.ref)
        report = self.root / "filled"
        args.extend(["--report", report])
        self.cli("audit", *args, "--out", self.root / "check2")
        stats = json.loads((self.root / "check2/audit.json").read_text())["result"]
        self.assertEqual(stats, dict(exact_counts=10, definitive=10, rows=10))
        path = report / "summary.json"
        summary = json.loads(path.read_text())
        path.unlink()
        self.cli("audit", *args, "--out", self.root / "interrupted", code=2, message="summary.json")
        self.assertFalse((self.root / "interrupted").exists())
        summary["format"] = "rosalind.second-look.revisit.v2"
        path.write_text(json.dumps(summary))
        self.cli("audit", *args, "--out", self.root / "mixed", code=2, message="mismatched version")

    def test_fresh_observer_rejects_consistent_but_wrong_joint_cells(self):
        import gzip

        self.pack(cutoff="0")
        data = self.first / archive.PAYLOAD
        records = [json.loads(line) for line in gzip.decompress(data.read_bytes()).splitlines()]
        records[0][-1] = [["A", 0, 20, 60, 1], ["A", 0, 40, 60, 2], ["C", 0, 20, 60, 2]]
        data.write_bytes(gzip.compress(b"".join(json.dumps(r).encode() + b"\n" for r in records)))
        path = self.first / "manifest.json"
        meta = json.loads(path.read_text())
        del meta["archive_sha256"]
        meta["payload_sha256"] = archive.digest(data)
        meta["archive_sha256"] = archive.identity(meta)
        path.write_text(json.dumps(meta))
        self.revisit("consistent")
        self.cli(
            "audit",
            "snv",
            self.first,
            "--expect",
            meta["archive_sha256"],
            *self.args,
            *self.sources,
            "--evidence",
            self.case.tsv,
            "--report",
            self.root / "consistent",
            "--out",
            self.root / "reject",
            code=2,
            message="differs from fresh computation",
        )
        self.assertFalse((self.root / "reject").exists())

    def test_sky_replay_mixed_or_incomplete_review(self):
        raw = HERE / "sky-example"
        rules = raw / "policies.tsv"
        saved = self.root / "sky.json"
        report = self.root / "sky-review.json"
        key = json.loads(self.cli("astronomy", "pack", raw, "--out", saved, offline=True))[
            "archive_sha256"
        ]
        report.write_text(
            self.cli("astronomy", "compare", saved, "--policies", rules, offline=True)
        )
        args = [
            "sky",
            saved,
            "--expect",
            key,
            "--policies",
            rules,
            "--raw",
            raw,
            "--report",
            report,
        ]
        self.cli("audit", *args, "--out", self.root / "sky-audit", offline=True)
        result = json.loads((self.root / "sky-audit/audit.json").read_text())["result"]
        self.assertEqual(result, dict(rows=24, definitive=20, exact_counts=20, unmeasured=4))
        data = json.loads(report.read_text())
        data["rows"].pop()
        report.write_text(json.dumps(data))
        self.cli(
            "audit",
            *args,
            "--out",
            self.root / "truncated",
            offline=True,
            code=2,
            message="incomplete",
        )
        self.assertFalse((self.root / "truncated").exists())


class Intervals(unittest.TestCase):
    def test_every_completion_through_five_members(self):
        for n in range(1, 6):
            for assignment in itertools.product(("pass", "fail", "unresolved"), repeat=n):
                for k in range(1, n + 1):
                    state = cohort.Interval(n, k)
                    for i, decision in enumerate(assignment):
                        state.add("measured", decision)
                        unknown = n - i - 1 + assignment[: i + 1].count("unresolved")
                        positives = assignment[: i + 1].count("pass")
                        answers = {
                            positives + sum(bits) >= k
                            for bits in itertools.product((0, 1), repeat=unknown)
                        }
                        self.assertEqual(
                            state.decision,
                            "pass"
                            if answers == {True}
                            else "fail"
                            if answers == {False}
                            else "unresolved",
                        )
