"""Plan, capture and compare SNV screening rules on one named research sample."""

import argparse
import gzip
import io
import json
import sys
import tempfile
import zlib
from contextlib import contextmanager
from pathlib import Path

import archive
import screening

HERE = Path(__file__).resolve().parent


def parse_threshold(text):
    if text == "none":
        return None
    try:
        return screening.integer(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("use a nonnegative integer or none") from exc


def parser():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    commands = p.add_subparsers(dest="command", required=True)
    demo = commands.add_parser(
        "demo", help="write a four-position synthetic practice archive", allow_abbrev=False
    )
    plan = commands.add_parser(
        "plan", help="estimate unresolved screens for several detail levels", allow_abbrev=False
    )
    pack = commands.add_parser(
        "pack",
        help="capture a new portable archive from verified evidence and BAM",
        allow_abbrev=False,
    )
    compare = commands.add_parser(
        "compare", help="write a review using a local archive only", allow_abbrev=False
    )
    verify = commands.add_parser(
        "verify", help="validate an archive and its complete inventory offline", allow_abbrev=False
    )
    compare.add_argument(
        "--focus",
        action="store_true",
        help="keep all policy rows for ALTs that pass or remain unresolved anywhere, plus complete totals",
    )
    compare.add_argument(
        "--require-complete",
        action="store_true",
        help="exit 3 after saving a partial report if any decision needs a recount",
    )
    for cmd in (plan, pack):
        cmd.add_argument(
            "evidence",
            type=Path,
            help="Rosalind evidence TSV with strand counts and quality histograms",
        )
        cmd.add_argument("--receipt", type=Path, help="default EVIDENCE.manifest.json")
        cmd.add_argument(
            "--descriptor", type=Path, help="required only for a dataset extract receipt"
        )
    for cmd in (plan, compare):
        cmd.add_argument(
            "--policies",
            type=Path,
            required=True,
            help="tab-separated rules, first row is the baseline",
        )
    for cmd in (compare, verify):
        cmd.add_argument("archive", type=Path, help="archive directory")
        cmd.add_argument("--expect", help="pin the archive SHA-256 from a trusted capture")
    for cmd in (pack, compare, demo):
        cmd.add_argument("--out", type=Path, required=True, help="new directory, parent must exist")
    pack.add_argument(
        "--bam", type=Path, help="original named-sample BAM with adjacent .bam.bai for joint detail"
    )
    strategy = pack.add_mutually_exclusive_group(required=True)
    strategy.add_argument(
        "--for-policies",
        type=Path,
        help="store joint detail only for ambiguous positions under these rules",
    )
    strategy.add_argument(
        "--retain-alt",
        type=parse_threshold,
        metavar="K",
        help="retain joint counts if any alternate has K reads (0 for all, none for summaries)",
    )
    plan.add_argument(
        "--thresholds",
        type=parse_threshold,
        nargs="+",
        default=[0, 1, 2, 3, 5, 10, None],
        help="candidate K values (default 0 1 2 3 5 10 none)",
    )
    return p


def write_json(path, data):
    path.write_text(
        json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )


@contextmanager
def stage(destination, marker):
    """Publish into a new directory, with the validated completion record last."""
    if destination.exists() or destination.is_symlink():
        raise ValueError(f"{destination} already exists, choose a new --out directory")
    with tempfile.TemporaryDirectory(dir=destination.parent, prefix=".second-look-") as temp:
        root = Path(temp)
        yield root
        files = [f for f in root.iterdir() if f.name != marker]
        destination.mkdir(mode=0o700)
        for path in [*files, root / marker]:
            path.rename(destination / path.name)


def code_identity(*paths):
    return {path.name: archive.digest(path) for path in paths}


def receipt(args):
    return args.receipt or Path(str(args.evidence) + ".manifest.json")


def plan(args):
    from observations import loci
    from capture import named_source

    source = named_source(receipt(args), args.descriptor)
    rules, policies_hash = screening.policies(args.policies, source.bq, source.mapq)
    levels = sorted(set(args.thresholds), key=lambda k: (k is None, k))
    archive.check(len(levels) <= 64, "use at most 64 distinct detail levels")
    options = [
        dict(
            retain_alt=k,
            detailed_loci=0,
            detailed_observations=0,
            unresolved_loci=0,
            unresolved_by_policy={p.name: 0 for p in rules},
        )
        for k in levels
    ]
    targeted = dict(detailed_loci=0, detailed_observations=0)
    for raw in loci(args.evidence, source, all_alts=True):
        site = screening.from_locus(raw)
        peak = site.peak()
        uncertain = screening.uncertainty(site, rules)
        if uncertain:
            targeted["detailed_loci"] += 1
            targeted["detailed_observations"] += site.depth
        for opt in options:
            k = opt["retain_alt"]
            if k is not None and peak >= k:
                opt["detailed_loci"] += 1
                opt["detailed_observations"] += site.depth
            elif uncertain:
                opt["unresolved_loci"] += 1
                for name, count in uncertain.items():
                    opt["unresolved_by_policy"][name] += count
    eligible = [o for o in options if not o["unresolved_loci"]]
    print(
        json.dumps(
            dict(
                source=source.identity,
                policies_sha256=policies_hash,
                loci=source.loci,
                options=options,
                for_policies=targeted,
                recommended=eligible[-1] if eligible else None,
            ),
            indent=2,
        )
    )


def demo(args):
    # Both first loci have two alternate observations. Which bases lose support differs.
    rows = [
        [
            1,
            [3, 0, 2, 0, 0, 0, 0, 0],
            [[20, 3], [40, 2]],
            [["A", 0, 20, 60, 3], ["C", 0, 40, 60, 2]],
        ],
        [
            2,
            [2, 0, 2, 0, 0, 0, 0, 0],
            [[20, 2], [40, 2]],
            [["A", 0, 40, 60, 2], ["C", 0, 20, 60, 2]],
        ],
        [3, [0] * 8, [], None],
        [4, [1, 0, 1, 0, 0, 0, 0, 0], [[20, 1], [40, 1]], None],
    ]
    with stage(args.out, "manifest.json") as root:
        with (
            (root / archive.PAYLOAD).open("xb") as raw,
            gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as output,
        ):
            for pos, counts, histogram, cells in rows:
                mq = [[60, sum(counts)]] if sum(counts) else []
                record = ["toy", pos, "A", counts, histogram, mq, cells]
                output.write((json.dumps(record, separators=(",", ":")) + "\n").encode())
        meta = dict(
            format=archive.EXAMPLE,
            sample="SYNTHETIC",
            source={"kind": "illustration"},
            bq=20,
            mapq=20,
            loci=4,
            detailed_loci=2,
            detailed_observations=9,
            retain_alt=2,
            producer=code_identity(HERE / "review.py"),
        )
        seal(root, meta)
    print(f"Created synthetic archive at {args.out}. Compare with demo.tsv.")


def seal(root, meta):
    meta["payload_sha256"] = archive.digest(root / archive.PAYLOAD)
    meta["archive_sha256"] = archive.identity(meta)
    write_json(root / "manifest.json", meta)
    verify(root, meta["archive_sha256"])


def pack(args):
    import capture

    target = screening.policy_data(args.for_policies).decode() if args.for_policies else None
    with stage(args.out, "manifest.json") as root:
        with (
            (root / archive.PAYLOAD).open("xb") as raw,
            gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as zipped,
            io.TextIOWrapper(zipped, encoding="utf-8", newline="\n") as out,
        ):
            meta = capture.write(
                args.evidence,
                receipt(args),
                args.descriptor,
                args.bam,
                args.retain_alt,
                out,
                target,
            )
        if target is not None:
            meta["target_policies"] = target
        helpers = [
            screening.SIBLING / f"{name}.py"
            for name in ("observations", "provenance", "remeasure", "bounds")
        ]
        meta.update(
            format=archive.FORMAT,
            retain_alt=args.retain_alt,
            producer=code_identity(
                HERE / "review.py",
                HERE / "capture.py",
                HERE / "archive.py",
                HERE / "screening.py",
                *helpers,
            ),
        )
        seal(root, meta)
    print(f"Saved {meta['loci']:,} positions with joint detail at {meta['detailed_loci']:,}.")
    print(f"Archive SHA-256 {meta['archive_sha256']}")


def read_sites(root, meta):
    if "target_policies" not in meta:
        return archive.sites(root, meta, None)
    archive.check(
        meta["retain_alt"] is None and type(meta["target_policies"]) is str,
        "expected a single capture strategy",
    )
    rules = screening.parse_policies(
        meta["target_policies"], "target_policies", meta["bq"], meta["mapq"]
    )
    return archive.sites(root, meta, lambda site: bool(screening.uncertainty(site, rules)))


def verify(root, expected):
    meta = archive.manifest(root, expected)
    for _ in read_sites(root, meta):
        pass
    return meta


def compare(args):
    import report

    meta = archive.manifest(args.archive, args.expect)
    rules, policy_hash = screening.policies(args.policies, meta["bq"], meta["mapq"])
    with stage(args.out, "summary.json") as root:
        with (
            (root / "decisions.tsv").open("x", encoding="utf-8", newline="") as table,
            (root / "remeasure.bed").open("x", encoding="utf-8", newline="") as bed,
        ):
            stats, examples = screening.compare(
                read_sites(args.archive, meta), rules, table, bed, args.focus
            )
        summary = {
            k: meta[k]
            for k in (
                "archive_sha256",
                "sample",
                "loci",
                "retain_alt",
                "detailed_loci",
                "bq",
                "mapq",
            )
        }
        summary.update(
            stats,
            targeted="target_policies" in meta,
            archive_format=meta["format"],
            bam_checked_at_capture=meta.get("bam_checked", False),
            format="rosalind.second-look.review.v1",
            policies_sha256=policy_hash,
            status="partial" if stats["remeasure_loci"] else "complete",
            producer=code_identity(
                *(HERE / f"{name}.py" for name in ("review", "archive", "screening", "report")),
                screening.SIBLING / "bounds.py",
            ),
        )
        (root / "report.html").write_text(report.render(summary, examples), encoding="utf-8")
        summary["outputs_sha256"] = {
            name: archive.digest(root / name)
            for name in ("decisions.tsv", "remeasure.bed", "report.html")
        }
        write_json(root / "summary.json", summary)
    print(
        f"{summary['status'].upper()} over {meta['loci']:,} measured positions. Open {args.out / 'report.html'}"
    )
    for row in stats["policies"]:
        print(
            f"{row['name']:<18} {row['pass']:,} pass   {row['fail']:,} fail   {row['unresolved']:,} unresolved"
        )
    if args.focus:
        print(
            f"Focused table omits {stats['omitted_all_fail_alts']:,} ALTs failing all policies. Totals include all ALTs."
        )
    if stats["remeasure_loci"]:
        print(
            f"{stats['remeasure_loci']:,} positions need more evidence. See {args.out / 'remeasure.bed'}."
        )
        if args.require_complete:
            raise SystemExit(3)


def main():
    p = parser()
    if sys.version_info < (3, 11):
        p.error(
            f"Python {sys.version_info.major}.{sys.version_info.minor} is too old. "
            "Use Python 3.11 or newer, for example python3.12 review.py --help."
        )
    args = p.parse_args()
    try:
        if args.command == "demo":
            demo(args)
        elif args.command == "pack":
            pack(args)
        elif args.command == "plan":
            plan(args)
        elif args.command == "verify":
            meta = verify(args.archive, args.expect)
            print(f"Verified {meta['loci']:,} positions. Archive SHA-256 {meta['archive_sha256']}")
        else:
            compare(args)
    except ModuleNotFoundError as exc:
        p.error(f"{exc}. See the setup instructions in research/second-look/README.md")
    except (
        OSError,
        ValueError,
        KeyError,
        TypeError,
        IndexError,
        EOFError,
        zlib.error,
        RecursionError,
    ) as exc:
        p.error(f"{args.command} failed. Check the archive, input files and policy table. {exc}")


if __name__ == "__main__":
    main()
