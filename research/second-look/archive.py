"""Read an immutable, local Second Look archive without opening its original sources."""

from __future__ import annotations

import gzip
import hashlib
import json
import re
from collections import Counter
from dataclasses import dataclass


FORMAT = "rosalind.second-look.v1"
EXAMPLE = "rosalind.second-look.synthetic.v1"
PAYLOAD = "evidence.jsonl.gz"
BASES = "ACGT"
MAX_COUNT = 2**64 - 1
MAX_LINE = 32 << 20


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def identity(data):
    body = json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(body.encode()).hexdigest()


def unique(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate metadata key")
    return obj


def check(value, description):
    if not value:
        raise ValueError(description)


def uint(value, upper=MAX_COUNT):
    check(type(value) is int and 0 <= value <= upper, f"expected an integer from 0 to {upper}")
    return value


def valid_contig(value):
    return isinstance(value, str) and re.fullmatch(r"(?!#)[!-~]+", value)


def manifest(root, expected=None):
    path = root / "manifest.json"
    with path.open("rb") as src:
        raw = src.read((1 << 20) + 1)
    check(len(raw) <= 1 << 20, f"{path}: metadata exceeds 1 MiB")
    meta = json.loads(raw, object_pairs_hook=unique)
    check(
        isinstance(meta, dict) and meta.get("format") in (FORMAT, EXAMPLE),
        f"{path}: unsupported format",
    )
    key = meta.pop("archive_sha256")
    check(
        identity(meta) == key, f"{path}: archive identity mismatch, restore the original manifest"
    )
    check(expected is None or expected == key, f"{path}: different archive than requested")
    meta["archive_sha256"] = key
    check(
        isinstance(meta["sample"], str) and meta["sample"].strip() and meta["sample"].isprintable(),
        "missing sample",
    )
    uint(meta["bq"], 93)
    uint(meta["mapq"], 254)
    if meta["retain_alt"] is not None:
        uint(meta["retain_alt"])
    check(uint(meta["detailed_loci"]) <= uint(meta["loci"]), "invalid detailed locus count")
    uint(meta["detailed_observations"])
    source = meta["source"]
    if meta["format"] == EXAMPLE:
        check(
            meta["sample"] == "SYNTHETIC" and source == {"kind": "illustration"},
            "expected a labeled example",
        )
    else:
        for name in ("tsv_blake3", "claim_blake3", "bam_blake3", "index_blake3", "receipt_blake3"):
            check(re.fullmatch("[a-f0-9]{64}", source[name]), f"{path}: invalid {name}")
        for key in ("reference_blake3", "fai_blake3"):
            if key in source:
                check(re.fullmatch("[a-f0-9]{64}", source[key]), f"{path}: invalid {key}")
        check(source["sample_mode"] == "named", "expected named sample")
        check(
            type(meta["bam_checked"]) is bool
            and (meta["bam_checked"] or not meta["detailed_loci"]),
            "joint counts require BAM verification at capture",
        )
    check(digest(root / PAYLOAD) == meta["payload_sha256"], f"{root}: payload hash mismatch")
    return meta


def histogram(pairs, floor, maximum, depth):
    result = {}
    last = floor - 1
    check(type(pairs) is list, "expected histogram array")
    for q, n in pairs:
        check(uint(q, maximum) > last and uint(n) > 0, "invalid or unsorted quality bins")
        result[q] = n
        last = q
    check(sum(result.values()) == depth, "histogram total differs from depth")
    return result


@dataclass(frozen=True)
class Site:
    contig: str
    pos: int
    ref: str
    counts: list
    bq: dict
    mapq: dict
    cells: list | None

    @property
    def depth(self):
        return sum(self.counts)

    @property
    def alts(self):
        return BASES.replace(self.ref, "")

    def peak(self):
        return max(sum(self.counts[i : i + 2]) for i in range(0, 8, 2) if BASES[i // 2] != self.ref)


def parse_site(raw, meta, selector):
    contig, pos, ref, counts, bq, mq, cells = json.loads(raw)
    check(valid_contig(contig), "invalid contig, use visible ASCII without whitespace")
    check(uint(pos, 2**32) > 0 and ref in tuple(BASES), "invalid position or reference")
    check(type(counts) is list and len(counts) == 8, "expected eight base/strand counts")
    n = uint(sum(uint(k) for k in counts))
    row = Site(
        contig,
        pos,
        ref,
        counts,
        histogram(bq, meta["bq"], 93, n),
        histogram(mq, meta["mapq"], 254, n),
        cells,
    )
    k = meta["retain_alt"]
    selected = selector(row) if selector else k is not None and row.peak() >= k
    check((cells is not None) == selected, "incorrect detail selection")
    if cells is not None:
        check(isinstance(cells, list), "expected joint observations")
        strands, bases, maps = [0] * 8, Counter(), Counter()
        previous = None
        for base, rev, b, m, count in cells:
            check(base in tuple(BASES) and uint(count) > 0, "invalid joint count")
            key = (base, uint(rev, 1), uint(b, 93), uint(m, 254))
            check(previous is None or key > previous, "duplicate or unsorted joint observations")
            previous = key
            strands[2 * BASES.index(base) + rev] += count
            bases[b] += count
            maps[m] += count
        check(
            strands == counts and bases == row.bq and maps == row.mapq,
            "joint counts contradict summaries",
        )
    return row


def sites(root, meta, selector):
    check((selector is not None) == ("target_policies" in meta), "inconsistent policy selector")
    path = root / PAYLOAD
    seen = set()
    current = None
    total = detailed = observations = last = 0
    with gzip.open(path, "rb") as stream:
        while line := stream.readline(MAX_LINE + 1):
            total += 1
            try:
                check(
                    total <= meta["loci"] and len(line) <= MAX_LINE, "unexpected or oversized row"
                )
                row = parse_site(line, meta, selector)
                if row.contig != current:
                    check(row.contig not in seen, "repeated contig block")
                    seen.add(row.contig)
                    current, last = row.contig, 0
                check(row.pos > last, "duplicate or unsorted locus")
                last = row.pos
            except (ValueError, TypeError, KeyError, IndexError) as exc:
                raise ValueError(f"{path}:{total}: {exc}") from exc
            if row.cells is not None:
                detailed += 1
                observations += row.depth
            yield row
    check(
        (total, detailed, observations)
        == (meta["loci"], meta["detailed_loci"], meta["detailed_observations"]),
        f"{path}: incomplete or contradictory totals",
    )
    check(manifest(root, meta["archive_sha256"]) == meta, f"{root}: inputs changed during review")
