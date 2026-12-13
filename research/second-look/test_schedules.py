"""Read the scheduled output using the unchanged public archive consumer."""

import gzip
import json
import subprocess
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

import pysam

import archive
import schedules
from test_review import FIXTURES, RULES

HERE = Path(__file__).resolve().parent


class Schedules(unittest.TestCase):
    def setUp(self):
        self.case = FIXTURES["Journey"]()
        self.case.setUp()
        self.addCleanup(self.case.doCleanups)
        self.case.fixture()
        self.root = self.case.root

    def pack(self, name, mode, *options, error=None):
        out = self.root / name
        cmd = [
            sys.executable,
            "-B",
            HERE / "schedules.py",
            self.case.tsv,
            "--bam",
            self.case.bam,
            "--out",
            out,
            "--schedule",
            mode,
            *options,
        ]
        done = subprocess.run(cmd, text=True, capture_output=True)
        if error:
            self.assertEqual(done.returncode, 2, done)
            self.assertIn(error, done.stderr)
            self.assertNotIn("Traceback", done.stderr)
            self.assertFalse(out.exists())
            self.assertFalse(list(self.root.glob(".second-look-*")))
            return
        self.assertEqual(done.returncode, 0, done.stderr)
        stats = json.loads(done.stdout)
        meta = archive.manifest(out, stats["archive_sha256"])
        self.assertEqual(stats["loci"], meta["loci"])
        return stats

    def test_capture_boundaries_preserve_bytes_and_decisions(self):
        policy = self.root / "rules.tsv"
        policy.write_text(RULES)
        modes = [
            ("replay", "8", 3),
            ("tile", "4", 2),
            ("tile", "8", 1),
            ("auto", "4", 3),
        ]
        for i, (mode, cells, expected) in enumerate(modes):
            name = f"saved{i}"
            flags = ["--max-cells", cells, "--retain-alt", "0"]
            stats = self.pack(name, mode, *flags)
            self.assertLessEqual(stats["peak_cells"], stats["peak_reserved"])
            self.assertLessEqual(stats["peak_reserved"], int(cells))
            self.assertEqual(stats["fetches"], expected)
            report = self.root / f"review{i}"
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    "-E",
                    "-S",
                    HERE / "review.py",
                    "compare",
                    self.root / name,
                    "--policies",
                    policy,
                    "--require-complete",
                    "--out",
                    report,
                ],
                check=True,
                capture_output=True,
            )
            self.assertEqual((report / "remeasure.bed").read_bytes(), b"")
            for file in ("manifest.json", archive.PAYLOAD):
                self.assertEqual(
                    (self.root / name / file).read_bytes(),
                    (self.root / "saved0" / file).read_bytes(),
                )
            self.assertEqual(
                (report / "decisions.tsv").read_bytes(),
                (self.root / "review0/decisions.tsv").read_bytes(),
            )
        self.assertIn("gained", (report / "decisions.tsv").read_text())
        self.assertIn("lost", (report / "decisions.tsv").read_text())

    def test_refuses_and_never_publishes_partial_data(self):
        single = self.pack("scarce", "auto", "--retain-alt", "0", "--max-fetches", "1")
        self.assertEqual((single["tiles"], single["fetches"]), (1, 1))
        for mode in schedules.MODES:
            self.pack("small", mode, "--retain-alt", "0", "--max-cells", "3", error="need 4")
            self.pack("bad", mode, "--retain-alt", "0", "--tile-loci", "0", error="positive")
            self.pack(
                "late",
                mode,
                "--retain-alt",
                "0",
                "--tile-loci",
                "1",
                "--max-fetches",
                "2",
                error="exhausted",
            )
        self.case.tsv.write_bytes(self.case.tsv.read_bytes().replace(b"20:2,40:2", b"20:1,40:3"))
        self.pack("altered", "tile", "--retain-alt", "0", "--tile-loci", "2", error="disagree")

    def test_for_policies_and_no_detail(self):
        policy = self.root / "rules.tsv"
        policy.write_text(RULES)
        result = self.pack("targeted", "tile", "--for-policies", policy)
        self.assertEqual((result["fetches"], result["detailed_loci"]), (1, 2))
        empty = self.pack("summaries", "tile", "--retain-alt", "none")
        self.assertEqual((empty["fetches"], empty["peak_cells"]), (0, 0))
        with gzip.open(self.root / "targeted" / archive.PAYLOAD) as data:
            self.assertEqual(
                [json.loads(line)[-1] is not None for line in data], [True, True, False]
            )

    def test_real_read_crosses_tiles_and_skips(self):
        # S, I, D, N and '=' exercise five distinct coordinate or base cases.
        path = self.root / "mixed.bam"
        header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "x", "LN": 12}]}
        with pysam.AlignmentFile(path, "wb", header=header) as out:
            read = pysam.AlignedSegment()
            read.query_name = "mixed"
            read.reference_id, read.reference_start = 0, 0
            read.flag = 16
            read.mapping_quality = 50
            read.cigarstring = "1S2M1I2M1D2M1N4M"
            read.query_sequence = "TA=TCGATTGCC"
            read.query_qualities = list(range(20, 32))
            read.set_tag("RG", "g")
            out.write(read)
        pysam.index(str(path))
        expected = [
            ("A", 21),
            ("G", 22),
            ("C", 24),
            ("G", 25),
            None,
            ("A", 26),
            ("T", 27),
            None,
            ("T", 28),
            ("G", 29),
            ("C", 30),
            ("C", 31),
        ]
        rows = []
        answers = []
        for pos, observed in enumerate(expected, 1):
            strands = {base: (0, int(bool(observed and base == observed[0]))) for base in "ACGT"}
            rows.append(
                SimpleNamespace(
                    contig="x",
                    pos=pos,
                    ref="G",
                    depth=int(observed is not None),
                    strands=strands,
                    bq={observed[1]: 1} if observed else {},
                    mapq={50: 1} if observed else {},
                )
            )
            answers.append([[observed[0], 1, observed[1], 50, 1]] if observed else [])
        source = SimpleNamespace(bq=20, mapq=20, loci=len(rows))
        with pysam.AlignmentFile(path, "rb") as bam:
            opened = bam, {"g": "sample"}, "sample"
            for mode in schedules.MODES:
                plan = schedules.Schedule(mode, tile_loci=8)
                results = list(plan.run(((row, True) for row in rows), opened, source))
                self.assertEqual(results, list(zip(rows, answers)))
                if mode == "auto":
                    self.assertEqual((plan.tiles, plan.replays), (1, 4))
                gap = schedules.Schedule(mode)
                subset = [(row, row.pos != 2) for row in rows if row.pos != 4]
                self.assertEqual(
                    list(gap.run(subset, opened, source)),
                    [(row, answers[row.pos - 1] if keep else None) for row, keep in subset],
                )
