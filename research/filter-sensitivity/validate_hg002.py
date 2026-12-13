"""Check the three frozen HG002 screens against an independent raw BAM recount."""

import argparse
import csv
import hashlib
import json
import runpy
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction
from pathlib import Path
from typing import NamedTuple

import pysam
from blake3 import __version__ as blake3_version


HERE = Path(__file__).resolve().parent
CLI = HERE / "sensitivity.py"
ORACLE = HERE.parents[1] / "benchmarks/evidence/pysam_evidence.py"
PANEL = "prepared/panel.bed"
BAM = "prepared/window.bam"
CASE = "window-bam-regions-workers8-cache-r1"
COLD = f"matrix/artifacts/{CASE}-cold.tsv"
SAVED = f"matrix/artifacts/{CASE}-persisted.tsv"
NAMESPACE = "c2c2b55f8dfde512fd6e25c69251774286208c83694111b218712bd5c2ed0142"
DESCRIPTOR = f"matrix/cache/{CASE}/{NAMESPACE}/dataset.descriptor.json"
TSV_HASH = "a871c2ace85406ada80924d47a65b2b00eb5d51cc08b47e2dacf02bbc9e651a9"
PINS = {
    PANEL: "eefeb0bef289c6508ca554afd3c9cd573eb83f681a9228eac9dd0860cd73d389",
    BAM: "ad296f4b51b7139ffe9997b223480da2aad0fe06aef6ed8837dc012a9d297df3",
    BAM + ".bai": "4d3e4fbb4af01fd6186e9d83725602df5224d4e191dfd6c4dde103c7bd500f18",
    COLD: TSV_HASH,
    SAVED: TSV_HASH,
    DESCRIPTOR: "e79725f5c8502606574a7f1294fc28ef0e97cbeff3ca327d126243b7abc75eef",
    f"{COLD}.manifest.json": "cdc60a2804e4f2bc7987bde65476d8bb5f9de623254039dcd59aba051dc1c89b",
    f"{SAVED}.manifest.json": "51109aaec538646f77bd086e8cc3a835517431a32fc4ee0c64505d5e5ed5552d",
}


def sha256(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def check_inputs(root):
    for name, expected in PINS.items():
        if sha256(root / name) != expected:
            raise ValueError(f"{name}: restore the pinned 2026-09-18 input and retry")


class Screen(NamedTuple):
    bq: int
    mapq: int
    depth: int
    alt: int
    strand: int
    fraction: str

    def passes(self, counts, base, *, subset=False):
        depth, n = counts["callable_depth"], counts[base]
        if depth < self.depth or n < self.alt:
            return False
        if min(counts[base + "_fwd"], counts[base + "_rev"]) < self.strand:
            return False
        # Keeping every ALT and just enough other observations maximizes the fraction.
        denominator = max(self.depth, n) if subset else depth
        return Fraction(n, denominator) >= Fraction(self.fraction)


SCREENS = {
    "identity": Screen(20, 20, 1, 2, 0, "1/50"),
    "primary": Screen(30, 40, 1, 2, 0, "1/50"),
    "tutorial": Screen(30, 40, 10, 3, 1, "0"),
}


def recount(root):
    """Use the existing direct CIGAR oracle. Only reference bases come from TSV."""
    oracle = runpy.run_path(str(ORACLE))
    header = oracle["HEADER"]
    positions = {}
    with (root / PANEL).open() as source:
        targets = [(c, int(a), int(b)) for c, a, b, _ in csv.reader(source, delimiter="\t")]
    for chrom, start, end in targets:
        if end - start != 500:
            raise ValueError("panel.bed: expected 500 bases per target")
        for pos in range(start, end):
            positions[chrom, pos] = None
    if len(targets) != 20 or len(positions) != 10_000:
        raise ValueError("panel.bed: expected 20 disjoint targets")

    class Reference:
        def fetch(self, chrom, start, end):
            return positions[chrom, start]

    result = []
    with pysam.AlignmentFile(root / BAM, "rb", index_filename=str(root / (BAM + ".bai"))) as bam:
        groups = bam.header.to_dict()["RG"]
        if len(groups) != 1 or groups[0]["SM"] != "HG002":
            raise ValueError("window.bam: expected the single HG002 read group")
        for chrom, start, end in targets:
            if any(r.get_tag("RG") != groups[0]["ID"] for r in bam.fetch(chrom, start, end)):
                raise ValueError("window.bam: unexpected read group on panel")
        with (root / COLD).open() as source:
            rows = csv.reader(source, delimiter="\t")
            if next(rows) != header:
                raise ValueError("cold.tsv: expected all 34 oracle fields in v1 order")
            for line, ((chrom, pos), row) in enumerate(zip(positions, rows, strict=True), 2):
                if row[:2] != [chrom, str(pos + 1)] or row[2] not in tuple("ACGT"):
                    raise ValueError(f"cold.tsv:{line}: check BED order and canonical REF")
                ref = positions[chrom, pos] = row[2]
                pair = []
                for bq, mq in ((20, 20), (30, 40)):
                    values = oracle["row_for"](bam, Reference(), chrom, pos, ref, ".", mq, bq)
                    if bq == 20 and list(map(str, values)) != row:
                        raise ValueError(f"cold.tsv:{line}: BAM recount differs from v1 evidence")
                    pair.append(dict(zip(header, values, strict=True)))
                result.append((chrom, pos, ref, *pair))
    return result


def invoke(root, screen, out, resolve):
    evidence = root / (COLD if resolve else SAVED)
    mode = ["--resolve-bam", root / BAM] if resolve else ["--descriptor", root / DESCRIPTOR]
    args = [sys.executable, "-B", CLI, evidence, "--out", out, "--all-alts"]
    for key, value in screen._asdict().items():
        args.extend(["--" + (key if key in ("bq", "mapq") else "min-" + key), str(value)])
    subprocess.run([*args, *mode], check=True, stdout=subprocess.DEVNULL)


def observe(out, screen, reference, resolve):
    tighter = (screen.bq, screen.mapq) != (20, 20)
    possible, needs_reads = set(), set()
    reported = Counter()
    fields = "pass fail unresolved baseline_pass recount_pass fail_to_pass pass_to_fail counts_only_possible_pass"
    stats = Counter(dict.fromkeys(fields.split(), 0))
    signature = hashlib.sha256()
    with (out / "decisions.tsv").open() as source:
        rows = csv.DictReader(source, delimiter="\t")
        if not rows.fieldnames or len(set(rows.fieldnames)) != len(rows.fieldnames):
            raise ValueError("decisions.tsv: expected a header with unique column names")
        for chrom, pos, ref, old, strict in reference:
            fresh = strict if tighter else old
            for alt in "ACGT":
                if alt == ref:
                    continue
                row = next(rows, None)
                where = f"decisions.tsv:{rows.line_num}"
                want = (chrom, str(pos + 1), ref, alt)
                if row is None or tuple(row[k] for k in ("contig", "pos", "ref", "alt")) != want:
                    raise ValueError(f"{where}: restore one ordered row per non-REF allele")
                base = alt.lower()
                before = "pass" if screen.passes(old, base) else "fail"
                after = "pass" if screen.passes(fresh, base) else "fail"
                decision = row["decision"]
                if row["baseline"] != before or decision not in (after, "unresolved"):
                    raise ValueError(f"{where}: baseline or definite decision disagrees with BAM")
                if row["final"] != (after if resolve else decision):
                    raise ValueError(f"{where}: incorrect final decision for this mode")
                suffixes = ("depth", "alt", "fwd", "rev")
                keys = ("callable_depth", base, base + "_fwd", base + "_rev")
                if any(row["original_" + col] != str(old[k]) for col, k in zip(suffixes, keys)):
                    raise ValueError(f"{where}: original strand or depth counts differ from BAM")
                counts = [row["recount_" + col] for col in suffixes]
                if counts != ["."] * 4:
                    if counts != [str(fresh[k]) for k in keys]:
                        raise ValueError(f"{where}: incorrect BAM fallback counts")
                    reported[chrom, pos] += 1
                bounds = []
                for label, field in (("depth", "callable_depth"), ("alt", base)):
                    lo, hi = int(row[label + "_min"]), int(row[label + "_max"])
                    if not 0 <= lo <= fresh[field] <= hi <= old[field]:
                        raise ValueError(f"{where}: check {label} bounds against raw observations")
                    if not tighter and lo != hi:
                        raise ValueError(f"{where}: identity control needs exact {label} bounds")
                    bounds.extend((lo, hi))
                signature.update(f"{decision} {bounds}\n".encode())
                stats[decision] += 1
                stats["baseline_pass"] += before == "pass"
                stats["recount_pass"] += after == "pass"
                if before != after:
                    stats[f"{before}_to_{after}"] += 1
                can_pass = screen.passes(old, base, subset=tighter)
                if can_pass:
                    stats["counts_only_possible_pass"] += 1
                    possible.add((chrom, pos))
                if decision == "unresolved":
                    if not can_pass or not tighter:
                        raise ValueError(f"{where}: counts alone already settle this allele")
                    needs_reads.add((chrom, pos))
        if next(rows, None) is not None:
            raise ValueError("decisions.tsv: unexpected extra allele rows")
    expected = [f"{chrom}\t{pos}\t{pos + 1}" for chrom, pos in sorted(needs_reads)]
    if (out / "remeasure.bed").read_text().splitlines() != expected:
        raise ValueError(
            "remeasure.bed: expected each unresolved position exactly once in BED order"
        )
    expected_counts = {key: 3 for key in needs_reads} if resolve else {}
    if reported != expected_counts:
        raise ValueError(
            "decisions.tsv: expected raw counts at every fallback locus only in resolution mode"
        )
    summary = json.loads((out / "summary.json").read_text())
    if summary["recounted_loci"] != len(reported) or summary["remeasure_loci"] != len(needs_reads):
        raise ValueError("summary.json: incorrect number of requested or recounted loci")
    if summary["offline"] != {k: stats[k] for k in ("pass", "fail", "unresolved")}:
        raise ValueError("summary.json: offline decisions disagree with decisions.tsv")
    stats["counts_only_unresolved_loci"] = len(possible) if tighter else 0
    if summary["counts_only_unresolved_loci"] != stats["counts_only_unresolved_loci"]:
        raise ValueError("summary.json: counts-only baseline disagrees with independent screen")
    stats["counts_only_unresolved_alleles"] = stats["counts_only_possible_pass"] if tighter else 0
    stats["unresolved_loci"] = len(needs_reads)
    stats["definite"] = stats["pass"] + stats["fail"]
    stats["changed"] = stats["pass_to_fail"] + stats["fail_to_pass"]
    return stats, signature.hexdigest()


def validate(root):
    check_inputs(root)
    modules = ("bounds.py", "observations.py", "provenance.py", "remeasure.py")
    sources = (
        ORACLE,
        CLI,
        Path(__file__),
        HERE / "PROTOCOL.md",
        *(HERE / m for m in modules),
    )
    versions = {p.name: sha256(p) for p in sources}
    reference = recount(root)
    screens = {}
    for name, screen in SCREENS.items():
        checks = []
        for resolve in (False, True):
            with tempfile.TemporaryDirectory() as work:
                out = Path(work) / "report"
                invoke(root, screen, out, resolve)
                checks.append(observe(out, screen, reference, resolve))
        if checks[0] != checks[1]:
            raise ValueError(f"{name}: offline and resolved modes disagree on bounds or decisions")
        screens[name] = {"screen": screen._asdict(), **checks[0][0]}
    check_inputs(root)
    if any(sha256(p) != versions[p.name] for p in sources):
        raise ValueError("Source changed during validation. Rerun on a stable checkout.")
    primary = screens["primary"]
    return {
        "inputs_sha256": PINS,
        "code_sha256": versions,
        "python": sys.version.split()[0],
        "blake3": blake3_version,
        "pysam": pysam.__version__,
        "targets": 20,
        "positions": len(reference),
        "alleles_per_screen": 3 * len(reference),
        "screens": screens,
        "primary_loci_saved_vs_counts": primary["counts_only_unresolved_loci"]
        - primary["unresolved_loci"],
        "wrong_definite": 0,
        "interval_misses": 0,
        "resolved_mismatches": 0,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="local 2026-09-18 validation cache")
    print(json.dumps(validate(parser.parse_args().root.resolve()), indent=2, sort_keys=True))
