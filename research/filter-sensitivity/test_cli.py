"""End-to-end controls for offline decisions, identity binding and selective recount."""

import csv
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pysam
from blake3 import blake3

HERE = Path(__file__).resolve().parent
FIXTURE = HERE.parents[1] / "docs/findings/evidence-engine-2026-09-05/curve/rosalind-96-1.tsv"


def digest(path):
    return blake3(path.read_bytes()).hexdigest()


def seal(receipt):
    def encode(obj):
        return blake3(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()

    params, metrics = receipt["params"], receipt["measurements"]
    params.pop("manifest_blake3", None)
    metrics.pop("measurement_blake3", None)
    params["manifest_blake3"] = encode(
        {
            "inputs": sorted(f["blake3"] for f in receipt["inputs"]),
            "outputs": [receipt["outputs"][0]["blake3"]],
            "params": params,
            "subcommand": receipt["subcommand"],
            "tool_version": receipt["tool_version"],
        }
    )
    metrics["measurement_blake3"] = encode(metrics)


class Journey(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.tsv = self.root / "input.tsv"
        self.receipt = self.root / "input.tsv.manifest.json"
        self.tsv.write_bytes(FIXTURE.read_bytes())
        self.receipt.write_bytes(FIXTURE.with_suffix(".manifest.json").read_bytes())
        self.out = self.root / "new"
        self.bam = self.root / "case.bam"

    def invoke(self, *flags, bq=26, mapq=60, error=None):
        run = subprocess.run(
            [
                sys.executable,
                "-B",
                HERE / "sensitivity.py",
                self.tsv,
                "--out",
                self.out,
                "--bq",
                str(bq),
                "--mapq",
                str(mapq),
                *flags,
            ],
            cwd=self.root,
            text=True,
            capture_output=True,
        )
        if error:
            self.assertEqual(run.returncode, 2, run)
            self.assertIn(error, run.stderr)
            self.assertNotIn("Traceback", run.stderr)
            self.assertFalse(self.out.exists())
            return
        self.assertEqual(run.returncode, 0, run.stderr)
        summary = json.loads((self.out / "summary.json").read_text())
        for name in ("decisions.tsv", "remeasure.bed"):
            self.assertEqual(summary["outputs_blake3"][name], digest(self.out / name))
        with (self.out / "decisions.tsv").open() as table:
            rows = list(csv.DictReader(table, delimiter="\t"))
        self.assertEqual(summary["alleles"], len(rows))
        return summary, rows

    def test_tutorial_and_no_overwrite(self):
        self.assertEqual(self.tsv.read_bytes(), FIXTURE.with_name("pysam-1.tsv").read_bytes())
        summary, rows = self.invoke()
        self.assertEqual(summary["offline"], {"pass": 3, "fail": 0, "unresolved": 1})
        self.assertEqual([r["decision"] for r in rows], ["pass", "pass", "unresolved", "pass"])
        self.assertEqual((self.out / "remeasure.bed").read_text(), "seq2\t504\t505\n")
        original = digest(self.out / "summary.json")
        result = subprocess.run(
            [
                sys.executable,
                HERE / "sensitivity.py",
                self.tsv,
                "--out",
                self.out,
                "--bq",
                "28",
                "--mapq",
                "60",
            ],
            text=True,
            capture_output=True,
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("already exists", result.stderr)
        self.assertEqual(original, digest(self.out / "summary.json"))

    def test_reject_relaxation_and_bad_screen(self):
        self.invoke(bq=19, error="Lower floors")
        self.invoke(mapq=19, error="Lower floors")
        self.invoke(bq=94, error="Lower floors")
        self.invoke(mapq=255, error="Lower floors")
        self.invoke("--min-fraction", "NaN", error="fraction")
        self.invoke("--min-depth", "0", error="depth")
        self.invoke("--resolve-bam", self.bam, error="adjacent")

    def test_late_corruption_and_order(self):
        raw = self.tsv.read_bytes()
        self.tsv.write_bytes(raw.replace(b"\t1344\t", b"\t1345\t"))
        self.invoke(error="digest")
        self.tsv.write_bytes(raw + raw.splitlines(keepends=True)[-1])
        self.invoke(error="duplicate")
        self.tsv.write_bytes(raw.replace(b"26:2,27:25", b"26:2,26:25"))
        self.invoke(error=":5:")
        self.tsv.write_bytes(raw.replace(b"26:2,27:25", b"26:2,27:24"))
        self.invoke(error="histogram total")
        self.tsv.write_bytes(raw.replace(b"26:2,27:25", b"19:2,27:25"))
        self.invoke(error="quality >= 20")
        self.tsv.write_bytes(raw.replace(b"a_fwd", b"a_rev"))
        self.invoke(error="missing evidence fields")

    def test_claim_and_measurement_integrity(self):
        original = self.receipt.read_text()
        for key, name, value, error in (
            ("params", "base_quality_threshold", "19", "claim hash"),
            ("measurements", "execution.emitted_loci", "1", "measurement hash"),
            ("params", "run_status", "resource-failed", "run_status"),
        ):
            receipt = json.loads(original)
            receipt[key][name] = value
            self.receipt.write_text(json.dumps(receipt))
            self.invoke(error=error)
        receipt = json.loads(original)
        receipt["params"]["evidence.fields"] = "7"
        seal(receipt)
        self.receipt.write_text(json.dumps(receipt))
        self.invoke(error="quality-histograms")

    def make_reads(self):
        # At locus 1 only the two ALTs survive, at locus 2 only the two REFs.
        header = {
            "HD": {"SO": "coordinate"},
            "SQ": [{"SN": "chrT", "LN": 3}],
            "RG": [{"ID": "test", "SM": "one"}],
        }
        with pysam.AlignmentFile(str(self.bam), "wb", header=header) as stream:
            for pos, bases in enumerate(("CCAAA", "CCAA")):
                for i, base in enumerate(bases):
                    read = pysam.AlignedSegment()
                    read.query_name = f"r{pos}_{i}"
                    read.reference_id, read.reference_start = 0, pos
                    read.mapping_quality, read.cigarstring = 60, "1M"
                    read.query_sequence = base
                    read.query_qualities = [40 if (i < 2) == (pos == 0) else 20]
                    read.set_tag("RG", "test")
                    stream.write(read)
        pysam.index(str(self.bam))
        self.ref = self.root / "ref.fa"
        self.ref.write_text(">chrT\nAAA\n")
        pysam.faidx(str(self.ref))
        self.bed = self.root / "three.bed"
        self.bed.write_text("chrT\t0\t3\n")

    def fixture(self, persisted=False):
        self.make_reads()
        names = "#contig pos ref requested_alts callable_depth a c g t a_fwd a_rev c_fwd c_rev g_fwd g_rev t_fwd t_rev base_quality_histogram mapping_quality_histogram"
        rows = [
            names,
            "chrT 1 A . 5 3 2 0 0 3 0 2 0 0 0 0 0 20:3,40:2 60:5",
            "chrT 2 A . 4 2 2 0 0 2 0 2 0 0 0 0 0 20:2,40:2 60:4",
            "chrT 3 A . 0 0 0 0 0 0 0 0 0 0 0 0 0 . .",
        ]
        self.tsv.write_text("".join(r.replace(" ", "\t") + "\n" for r in rows))
        scope = {
            "version": 1,
            "mode": "named",
            "selected_sample": "one",
            "read_groups": [{"id": "test", "sample": "one"}],
        }
        bam, index = digest(self.bam), digest(Path(str(self.bam) + ".bai"))
        receipt = json.loads(self.receipt.read_text())
        receipt["inputs"] = [{"path": "x", "blake3": v} for v in (bam, index)]
        receipt["outputs"][0]["blake3"] = digest(self.tsv)
        receipt["measurements"]["execution.emitted_loci"] = "3"
        params = receipt["params"]
        params.update(
            {
                "evidence.schema": "2",
                "evidence.fields": "23",
                "evidence.fields_version": "1",
                "evidence.sample_scope": json.dumps(scope),
            }
        )
        argv = [
            "analyze",
            "evidence",
            "--alignments",
            "@in:" + bam,
            "--alignment-index",
            "@in:" + index,
            "--base-quality-threshold",
            "20",
            "--mapq-threshold",
            "20",
        ]
        if persisted:
            self.desc = self.root / "dataset.descriptor.json"
            self.desc.write_text(
                json.dumps(
                    {
                        "version": 1,
                        "dataset_namespace": "example",
                        "compatibility_blake3": "match",
                        "sample_scope": scope,
                        "has_reference": True,
                        "semantics": "exact-read-summary-v1",
                        "counting_unit": "read",
                        "sampling": "none",
                        "fields": 23,
                        "profile": {
                            "min_mapq": 20,
                            "min_base_quality": 20,
                            "exclude_secondary": True,
                            "exclude_duplicates": True,
                            "exclude_supplementary": True,
                            "exclude_qc_fail": True,
                        },
                        "sources": [
                            {"role": "alignments", "blake3": bam},
                            {"role": "alignment-index", "blake3": index},
                        ],
                    }
                )
            )
            receipt["subcommand"] = "dataset extract"
            params.update(
                {
                    "dataset.namespace": "example",
                    "dataset.compatibility_blake3": "match",
                    "artifact.output.0.role": "evidence",
                    "evidence.semantics": "exact-read-summary-v1",
                }
            )
            del params["base_quality_threshold"], params["mapq_threshold"]
            receipt["inputs"] = [{"path": "dataset.descriptor.json", "blake3": digest(self.desc)}]
            argv = ["dataset", "extract", "--dataset-artifact", "@in:" + digest(self.desc)]
        params["command_argv"] = json.dumps(argv + ["-o", "@out:" + digest(self.tsv)])
        seal(receipt)
        self.receipt.write_text(json.dumps(receipt))

    def flips(self, *extra):
        summary, rows = self.invoke(
            "--all-alts",
            "--min-depth",
            "1",
            "--min-alt",
            "2",
            "--min-strand",
            "0",
            "--min-fraction",
            "0.5",
            "--resolve-bam",
            self.bam,
            *extra,
        )
        self.assertEqual(summary["zero_depth_loci"], 1)
        self.assertEqual(summary["recounted_loci"], 2)
        self.assertEqual(
            summary["transitions"], {"pass_to_fail": 1, "fail_to_pass": 1, "fail_to_fail": 7}
        )
        self.assertEqual((self.out / "remeasure.bed").read_text(), "chrT\t0\t1\nchrT\t1\t2\n")
        self.assertEqual([r["final"] for r in rows], ["pass"] + ["fail"] * 8)
        self.assertEqual(
            [r["recount_alt"] for r in rows if r["decision"] == "unresolved"], ["2", "0"]
        )

    def test_descriptor_and_two_flips(self):
        self.fixture(persisted=True)
        self.invoke("--all-alts", error="supply --descriptor")
        data = self.desc.read_bytes()
        self.desc.write_bytes(data + b"\n")
        self.invoke("--all-alts", "--descriptor", self.desc, error="descriptor hash")
        self.desc.write_bytes(data)
        self.flips("--descriptor", self.desc)

    def test_bam_identity_and_two_flips(self):
        self.fixture()
        original = self.bam.read_bytes()
        self.bam.write_bytes(original + b"x")
        self.invoke(
            "--all-alts",
            "--min-depth",
            "1",
            "--min-alt",
            "2",
            "--min-strand",
            "0",
            "--resolve-bam",
            self.bam,
            error="differs from the extraction",
        )
        self.bam.write_bytes(original)
        self.flips()

    def test_settled_never_opens_bam(self):
        self.fixture()
        self.invoke(error="--all-alts")
        self.bam.unlink()
        summary, rows = self.invoke("--all-alts", "--resolve-bam", self.bam, bq=20, mapq=20)
        self.assertEqual(len(rows), 9)
        self.assertEqual(summary["remeasure_loci"], 0)
        self.assertNotIn("resolution", summary)

    def test_reject_misattributed_recount(self):
        self.fixture()
        receipt = json.loads(self.receipt.read_text())
        scope = json.loads(receipt["params"]["evidence.sample_scope"])
        scope["selected_sample"] = "other"
        receipt["params"]["evidence.sample_scope"] = json.dumps(scope)
        seal(receipt)
        self.receipt.write_text(json.dumps(receipt))
        self.invoke(
            "--all-alts",
            "--resolve-bam",
            self.bam,
            "--min-depth",
            "1",
            "--min-alt",
            "2",
            "--min-strand",
            "0",
            error="sample assignment",
        )

    def test_multiallelic_one_bed_row_and_deterministic_rerun(self):
        raw = self.tsv.read_bytes().replace(b"548\tC\tA\t", b"548\tC\tA,T\t")
        self.tsv.write_bytes(raw)
        receipt = json.loads(self.receipt.read_text())
        old = receipt["outputs"][0]["blake3"]
        receipt["outputs"][0]["blake3"] = digest(self.tsv)
        p = receipt["params"]
        p["command_argv"] = p["command_argv"].replace(old, digest(self.tsv))
        seal(receipt)
        self.receipt.write_text(json.dumps(receipt))
        original, rows = self.invoke(bq=27)
        self.assertEqual(len(rows), 5)
        self.assertEqual([r["alt"] for r in rows[:2]], ["A", "T"])
        self.assertEqual(rows[1]["decision"], "fail")
        self.assertEqual(len((self.out / "remeasure.bed").read_text().splitlines()), 4)
        self.out = self.root / "repeat"
        self.assertEqual(self.invoke(bq=27), (original, rows))

    @unittest.skipUnless(
        os.environ.get("ROSALIND_SENSITIVITY_BINARY"), "requires the hosted native build"
    )
    def test_native_region_to_bam_resolution(self):
        self.make_reads()
        self.tsv.unlink()
        self.receipt.unlink()
        subprocess.run(
            [
                os.environ["ROSALIND_SENSITIVITY_BINARY"],
                "analyze",
                "evidence",
                "--reference",
                self.ref,
                "--alignments",
                self.bam,
                "--regions",
                self.bed,
                "--memory-budget-mb",
                "256",
                "--sample",
                "one",
                "--output",
                self.tsv,
            ],
            check=True,
        )
        self.flips()
