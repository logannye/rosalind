"""Review an ordered SNV list offline. Supply original sources explicitly to fill just the gaps."""

import argparse
import hashlib
import json
import zlib
from collections import Counter
from contextlib import contextmanager
from dataclasses import dataclass, replace
from pathlib import Path

import archive
import review
import screening
from archive import BASES, check

FORMAT = "rosalind.second-look.revisit.v1"
DELTA = "rosalind.second-look.delta.v1"
COLUMNS = (
    "request contig pos ref alt policy measurement decision basis depth "
    "alt_count forward reverse transition"
).split()
ERRORS = (
    OSError,
    ValueError,
    TypeError,
    KeyError,
    IndexError,
    EOFError,
    RecursionError,
    zlib.error,
    ModuleNotFoundError,
    OverflowError,
)


@dataclass(frozen=True)
class Request:
    contig: str
    pos: int
    ref: str
    alt: str

    @property
    def key(self):
        return self.contig, self.pos

    def fields(self):
        return self.contig, self.pos, self.ref, self.alt


def read_bytes(path, limit):
    with path.open("rb") as src:
        data = src.read(limit + 1)
    check(len(data) <= limit, f"{path}: exceeds {limit} bytes, split the request")
    return data, hashlib.sha256(data).hexdigest()


def candidates(path):
    data, digest = read_bytes(path, 8 << 20)
    lines = data.decode().splitlines()
    check(
        lines and lines[0] == "contig\tpos\tref\talt",
        f"{path}:1: use tab-separated contig pos ref alt",
    )
    check(2 <= len(lines) <= 100001, f"{path}: provide 1 to 100,000 candidate rows")
    refs, requests = {}, []
    for line, text in enumerate(lines[1:], 2):
        try:
            contig, coordinate, ref, alt = text.split("\t")
            pos = screening.integer(coordinate)
            check(
                archive.valid_contig(contig) and 1 <= pos <= 2**32,
                "use a visible ASCII contig without whitespace and a one-based position",
            )
            check(
                ref in tuple(BASES) and alt in tuple(BASES) and ref != alt,
                "supply distinct uppercase REF and ALT bases (A/C/G/T)",
            )
            req = Request(contig, pos, ref, alt)
            check(refs.setdefault(req.key, ref) == ref, "conflicting reference bases")
            requests.append(req)
        except ValueError as exc:
            raise ValueError(f"{path}:{line}: {exc}") from exc
    return requests, digest


def read_delta(path, expected, meta):
    if path is None and expected is None:
        return {}
    check(path and expected, "use --delta FILE with its trusted --delta-sha256")
    raw, digest = read_bytes(path, 64 << 20)
    check(digest == expected, f"{path}: delta hash mismatch, restore the pinned file")
    data = json.loads(raw, object_pairs_hook=archive.unique)
    check(
        data["format"] == DELTA
        and data["parent"] == meta["archive_sha256"]
        and meta["format"] == archive.FORMAT,
        f"{path}: wrong delta version or parent archive",
    )
    check(isinstance(data["rows"], list) and data["rows"], f"{path}: empty delta")
    rows = {}
    for number, record in enumerate(data["rows"], 1):
        row = archive.parse_site(json.dumps(record), {**meta, "retain_alt": 0}, None)
        key = row.contig, row.pos
        check(key not in rows, f"{path}: duplicate delta locus at row {number}")
        rows[key] = row
    return rows


def save_delta(path, meta, rows):
    records = [
        [r.contig, r.pos, r.ref, r.counts, sorted(r.bq.items()), sorted(r.mapq.items()), r.cells]
        for _, r in sorted(rows.items())
    ]
    body = dict(format=DELTA, parent=meta["archive_sha256"], rows=records)
    path.write_text(json.dumps(body, separators=(",", ":")) + "\n", encoding="utf-8")
    check(read_delta(path, archive.digest(path), meta) == rows, "delta verification failed")


def inventory(root, meta, requests, delta):
    """Exhaust the entire archive even when a query concerns only its first row."""
    wanted = {r.key: r.ref for r in requests}
    result = {key: row for key, row in delta.items() if key in wanted}
    for row in review.read_sites(root, meta):
        key = row.contig, row.pos
        if key in delta:
            check(
                row.cells is None and row == replace(delta[key], cells=None),
                f"{key}: conflicting extension, restore the original archive and delta",
            )
        elif key in wanted:
            result[key] = row
    for key, row in result.items():
        check(row.ref == wanted[key], f"{key}: REF differs, check reference and coordinates")
    return result


def decisions(request, row, rules):
    for j, rule in enumerate(rules):
        if row is None:
            yield (rule.name, "unmeasured", "unresolved", "absent", *["."] * 4, "unresolved")
            continue
        state = "measured" if row.depth else "zero_depth"
        answer, basis, counts = screening.decide(
            row, request.alt, rule, screening.measure(row, rule)
        )
        if j == 0:
            baseline = answer
        yield (rule.name, state, answer, basis, *counts, screening.transition(baseline, answer))


def gaps(requests, rows, rules, counts):
    needed = {}
    for req in requests:
        if req.key in needed:
            continue
        for _, _, answer, basis, *_ in decisions(req, rows.get(req.key), rules):
            if answer == "unresolved" or (counts and basis == "bounds"):
                needed[req.key] = req
                break
    return needed


def source_for(meta, receipt, descriptor):
    from capture import named_source

    check(meta["format"] == archive.FORMAT, "synthetic archives cannot be extended")
    source = named_source(receipt, descriptor)
    original = meta["source"]
    check(
        (source.bq, source.mapq, source.loci, source.scope["selected_sample"])
        == (meta["bq"], meta["mapq"], meta["loci"], meta["sample"])
        and original["bam_blake3"] == source.bam
        and original["index_blake3"] == source.index
        and all(
            original.get(k) == source.identity[k]
            for k in ("receipt_blake3", "claim_blake3", "tsv_blake3")
        )
        and original.get("descriptor_blake3") == source.identity.get("descriptor_blake3")
        and all(
            k not in original or original[k] == source.identity.get(k)
            for k in ("reference_blake3", "fai_blake3")
        ),
        f"{receipt}: does not match this archive. Supply the original extraction receipt",
    )
    return source


@contextmanager
def reference(path, source):
    import pysam
    from remeasure import file_hash

    check(path is not None, "unmeasured loci require --reference original.fa and adjacent .fai")
    index = Path(str(path) + ".fai")

    def verify():
        for item, field in ((path, "reference_blake3"), (index, "fai_blake3")):
            check(
                source.identity.get(field)
                and item.is_file()
                and file_hash(item) == source.identity[field],
                f"{item}: provide the original indexed FASTA with both digests in the receipt",
            )

    verify()
    with pysam.FastaFile(str(path.resolve()), filepath_index=str(index.resolve())) as fasta:
        yield fasta
    verify()


def verify_refs(path, source, requests):
    with reference(path, source) as fasta:
        names = set(fasta.references)
        for r in requests:
            check(r.contig in names, f"{r.key}: unknown FASTA contig, check reference")
            check(
                fasta.fetch(r.contig, r.pos - 1, r.pos).upper() == r.ref,
                f"{r.contig}:{r.pos}: REF differs from FASTA, correct the candidate list",
            )


def extend(args, meta, rows, needed, delta):
    import capture
    from remeasure import open_bam

    source = source_for(meta, args.receipt, args.descriptor)
    missing = [r for k, r in needed.items() if k not in rows]
    if missing or args.reference:
        verify_refs(args.reference, source, missing)
    with open_bam(args.bam, source) as opened:
        names = set(opened[0].references)
        for key, req in sorted(needed.items()):
            check(
                req.contig in names and req.pos <= opened[0].get_reference_length(req.contig),
                f"{key}: coordinate outside BAM reference",
            )
            joint = capture.joint_at(opened, source, req, require_qualities=key not in rows)
            counts, bqs, mqs = [0] * 8, Counter(), Counter()
            for (base, rev, bq, mq), count in joint.items():
                counts[2 * BASES.index(base) + rev] += count
                bqs[bq] += count
                mqs[mq] += count
            cells = [[*k, n] for k, n in sorted(joint.items())]
            row = archive.Site(*key, req.ref, counts, dict(bqs), dict(mqs), cells)
            check(
                key not in rows or rows[key] == replace(row, cells=None),
                f"{key}: BAM recount contradicts archive, check the original sources",
            )
            delta[key] = rows[key] = row


def line(out, fields):
    out.write("\t".join(map(str, fields)) + "\n")


def inputs(parser):
    parser.add_argument("--candidates", required=True, type=Path, help="ordered SNV TSV, one-based")
    parser.add_argument("--policies", required=True, type=Path, help="baseline then revisions")
    parser.add_argument("--out", required=True, type=Path, help="new result directory")
    parser.add_argument("--require-complete", action="store_true", help="exit 3 on partial results")


def sources(parser):
    parser.add_argument("--receipt", type=Path, help="original extraction receipt")
    parser.add_argument("--descriptor", type=Path, help="dataset descriptor if applicable")
    parser.add_argument("--bam", type=Path, help="allow readback from this original indexed BAM")
    parser.add_argument("--reference", type=Path, help="original indexed FASTA for new positions")


def producer(*extra):
    return review.code_identity(
        *(
            review.HERE / f"{name}.py"
            for name in ("revisit", "archive", "screening", "review", *extra)
        ),
        screening.SIBLING / "bounds.py",
    )


def run(args):
    check(
        (args.bam and args.receipt)
        or not any((args.bam, args.receipt, args.reference, args.descriptor)),
        "to extend, supply both --bam and --receipt. Omit source options for offline review",
    )
    meta = archive.manifest(args.archive, args.expect)
    requests, query_hash = candidates(args.candidates)
    rules, policy_hash = screening.policies(args.policies, meta["bq"], meta["mapq"])
    delta = read_delta(args.delta, args.delta_sha256, meta)
    rows = inventory(args.archive, meta, requests, delta)
    needed = gaps(requests, rows, rules, args.counts)
    filled = 0
    code = producer()
    with review.stage(args.out, "summary.json") as dest:
        if args.bam and needed:
            extend(args, meta, rows, needed, delta)
            filled = len(needed)
            save_delta(dest / "delta.json", meta, delta)
            code.update(
                review.code_identity(
                    review.HERE / "capture.py",
                    *(
                        screening.SIBLING / f"{n}.py"
                        for n in ("provenance", "remeasure", "observations")
                    ),
                )
            )
            needed = gaps(requests, rows, rules, args.counts)
            check(not needed, "recount failed to resolve requested measurements")
        totals = Counter()
        with (dest / "decisions.tsv").open("x", encoding="utf-8", newline="") as table:
            line(table, COLUMNS)
            for i, req in enumerate(requests, 1):
                for result in decisions(req, rows.get(req.key), rules):
                    line(table, (i, *req.fields(), *result))
                    totals[result[2]] += 1
                    totals["exact_counts"] += result[4] != "."
        with (dest / "gaps.bed").open("x", encoding="utf-8", newline="") as bed:
            for contig, pos in sorted(needed):
                line(bed, (contig, pos - 1, pos))
        summary = dict(
            format=FORMAT,
            sample=meta["sample"],
            archive_sha256=meta["archive_sha256"],
            candidates_sha256=query_hash,
            policies_sha256=policy_hash,
            input_delta_sha256=args.delta_sha256,
            requests=len(requests),
            require_counts=args.counts,
            recounted_loci=filled,
            gap_loci=len(needed),
            totals=dict(totals),
            status="partial" if needed else "complete",
            outputs_sha256={p.name: archive.digest(p) for p in dest.iterdir()},
            producer=code,
        )
        review.write_json(dest / "summary.json", summary)
    print(
        f"{summary['status'].upper()} · {len(requests)} requests · {filled} recounted · "
        f"{len(needed)} gaps. See {args.out / 'decisions.tsv'}"
    )
    if filled:
        print("Delta SHA-256", summary["outputs_sha256"]["delta.json"])
    if needed:
        print(f"See {args.out / 'gaps.bed'}. Supply original sources to fill these positions.")
        if args.require_complete:
            raise SystemExit(3)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--expect", help="pin a trusted archive SHA-256")
    parser.add_argument("--delta", type=Path, help="reuse an earlier delta.json offline")
    parser.add_argument("--delta-sha256", help="pin the earlier delta SHA-256")
    parser.add_argument("--counts", action="store_true", help="require exact counts too")
    inputs(parser)
    sources(parser)
    args = parser.parse_args()
    try:
        run(args)
    except ERRORS as exc:
        parser.error(f"Cannot complete review. Check the named input. {exc}")


if __name__ == "__main__":
    main()
