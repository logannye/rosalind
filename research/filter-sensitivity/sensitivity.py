"""Which SNV screens survive higher base and mapping quality thresholds?"""

import argparse
import csv
import json
import re
import tempfile
from collections import Counter
from fractions import Fraction
from pathlib import Path

from bounds import Screen, evaluate
from observations import loci
from provenance import source_from
from remeasure import file_hash, resolver


def fraction(value):
    if not re.fullmatch(r"(?:0|1|0\.[0-9]+|1\.0+|[0-9]+/[1-9][0-9]*)", value):
        raise argparse.ArgumentTypeError("use a fraction such as 1/50 or 0.02")
    return Fraction(value)


def parser():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("evidence", type=Path, help="Rosalind evidence TSV with quality histograms")
    p.add_argument("--receipt", type=Path, help="default: EVIDENCE.manifest.json")
    p.add_argument(
        "--descriptor", type=Path, help="original dataset.descriptor.json for dataset extract"
    )
    p.add_argument("--out", type=Path, required=True, help="new report directory")
    p.add_argument(
        "--all-alts", action="store_true", help="test all 3 substitutions at each measured position"
    )
    p.add_argument("--bq", type=int, required=True, help="new minimum base quality, up to 93")
    p.add_argument("--mapq", type=int, required=True, help="new minimum mapping quality, up to 254")
    p.add_argument("--min-depth", type=int, default=10, help="callable reads (default 10)")
    p.add_argument("--min-alt", type=int, default=3, help="ALT reads (default 3)")
    p.add_argument("--min-strand", type=int, default=1, help="ALT reads per strand (default 1)")
    p.add_argument(
        "--min-fraction",
        type=fraction,
        default=Fraction(0),
        help="ALT / callable, e.g. 1/50 (default 0)",
    )
    p.add_argument(
        "--resolve-bam",
        type=Path,
        help="settle unresolved loci with original named-sample BAM and .bam.bai",
    )
    return p


def analyze(args, source, screen, resolve, table, bed):
    output = csv.writer(
        table, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, quotechar=None
    )
    output.writerow(
        "contig pos ref alt baseline depth_min depth_max alt_min alt_max decision final "
        "original_depth original_alt original_fwd original_rev bq_pass mapq_pass "
        "recount_depth recount_alt recount_fwd recount_rev".split()
    )
    totals = Counter()
    decisions, final, changes = Counter(), Counter(), Counter()
    tightened = (source.bq, source.mapq) != (args.bq, args.mapq)
    for row in loci(args.evidence, source, args.all_alts):
        totals["zero_depth_loci"] += row.depth == 0
        b = sum(k for q, k in row.bq.items() if q >= args.bq)
        m = sum(k for q, k in row.mapq.items() if q >= args.mapq)
        bounds = {a: evaluate(row.depth, *row.strands[a], b, m, screen) for a in row.alts}
        if tightened and any(
            screen.possible_without_histograms(row.depth, *row.strands[a]) for a in row.alts
        ):
            totals["counts_only_unresolved_loci"] += 1
        measured = None
        if any(result.decision == "unresolved" for result in bounds.values()):
            totals["remeasure_loci"] += 1
            bed.write(f"{row.contig}\t{row.pos - 1}\t{row.pos}\n")
            if resolve is not None:
                measured = resolve(row, args.bq, args.mapq)
                totals["recounted_loci"] += 1
        for alt, result in bounds.items():
            f, r = row.strands[alt]
            before = screen.classify(row.depth, f, r)
            after = result.decision
            counts = (".",) * 4
            if measured is not None:
                depth, strands = measured
                fw, rv = strands[alt]
                counts = depth, fw + rv, fw, rv
                after = screen.classify(depth, fw, rv)
                if (
                    not result.depth_min <= depth <= result.depth_max
                    or not result.alt_min <= fw + rv <= result.alt_max
                    or result.decision not in ("unresolved", after)
                ):
                    raise ValueError(f"{row.contig}:{row.pos}: BAM result contradicts bounds")
            output.writerow(
                (
                    row.contig,
                    row.pos,
                    row.ref,
                    alt,
                    before,
                    result.depth_min,
                    result.depth_max,
                    result.alt_min,
                    result.alt_max,
                    result.decision,
                    after,
                    row.depth,
                    f + r,
                    f,
                    r,
                    b,
                    m,
                    *counts,
                )
            )
            decisions[result.decision] += 1
            final[after] += 1
            changes[f"{before}_to_{after}"] += 1
    labels = ("pass", "fail", "unresolved")
    return {
        "loci": source.loci,
        "alleles": sum(decisions.values()),
        "counts_only_unresolved_loci": totals["counts_only_unresolved_loci"],
        **{k: totals[k] for k in ("zero_depth_loci", "remeasure_loci", "recounted_loci")},
        "offline": {k: decisions[k] for k in labels},
        "final": {k: final[k] for k in labels},
        "transitions": dict(changes),
    }


def run(args):
    if args.out.exists():
        raise ValueError(f"{args.out} already exists. Choose a fresh --out directory.")
    receipt = args.receipt or Path(str(args.evidence) + ".manifest.json")
    source = source_from(receipt, args.descriptor)
    screen = Screen(args.min_depth, args.min_alt, args.min_strand, args.min_fraction)
    if not source.bq <= args.bq <= 93 or not source.mapq <= args.mapq <= 254:
        raise ValueError(
            f"use BQ {source.bq}..93 and MAPQ {source.mapq}..254. "
            "Lower floors require fresh extraction."
        )
    with tempfile.TemporaryDirectory(dir=args.out.parent) as work:
        tmp = Path(work)
        tsv, bed = tmp / "decisions.tsv", tmp / "remeasure.bed"
        with (
            resolver(args.resolve_bam, source) as resolve,
            tsv.open("x", encoding="utf8", newline="") as table,
            bed.open("x", encoding="utf8", newline="") as targets,
        ):
            summary = analyze(args, source, screen, resolve, table, targets)
        summary.update(
            schema="rosalind-filter-sensitivity-v1",
            code_blake3={
                module: file_hash(Path(__file__).with_name(module))
                for module in (
                    "bounds.py",
                    "observations.py",
                    "provenance.py",
                    "remeasure.py",
                    "sensitivity.py",
                )
            },
            input=source.identity,
            original={"bq": source.bq, "mapq": source.mapq},
            screen={
                "bq": args.bq,
                "mapq": args.mapq,
                "min_alt": screen.alt,
                "min_depth": screen.depth,
                "min_strand": screen.strand,
                "min_fraction": str(screen.fraction),
                "all_alts": args.all_alts,
            },
            outputs_blake3={f.name: file_hash(f) for f in (tsv, bed)},
        )
        if summary["recounted_loci"]:
            import pysam

            summary["resolution"] = {
                "bam_blake3": source.bam,
                "index_blake3": source.index,
                "pysam": pysam.__version__,
            }
        report = tmp / "summary.json"
        report.write_text(json.dumps(summary, sort_keys=True, indent=2) + "\n", encoding="utf8")
        args.out.mkdir(mode=0o700)
        for item in (tsv, bed, report):
            item.rename(args.out / item.name)
    return summary


if __name__ == "__main__":
    cli = parser()
    try:
        args = cli.parse_args()
        report = run(args)
    except (
        ValueError,
        KeyError,
        OSError,
        IndexError,
        TypeError,
        AttributeError,
        csv.Error,
    ) as error:
        cli.error(f"{error}. Check the TSV and matching receipt, then rerun with a fresh --out.")
    counts = report["offline"]
    print(f"{report['loci']} loci, {report['alleles']} ALT decisions")
    print(
        f"Offline decisions   {counts['pass']} pass, {counts['fail']} fail, {counts['unresolved']} unresolved"
    )
    print(
        f"Loci needing reads  {report['counts_only_unresolved_loci']} with counts alone, "
        f"{report['remeasure_loci']} with histograms"
    )
    if report["recounted_loci"]:
        print(f"Recounted loci      {report['recounted_loci']}")
    changes = report["transitions"]
    print(
        f"Confirmed changes   {changes.get('fail_to_pass', 0)} gained, {changes.get('pass_to_fail', 0)} lost"
    )
    if report["final"]["unresolved"]:
        print("See remeasure.bed for positions that still need reads.")
    print(f"Research screen only. See {args.out}/summary.json")
