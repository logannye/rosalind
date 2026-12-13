"""Retain joint callable observations only where a non-reference base clears the floor."""

import json
from collections import Counter
from contextlib import nullcontext
from pathlib import Path
from typing import TextIO

import screening
from observations import BASES, Locus, loci
from provenance import Source, source_from
from remeasure import open_bam


def eligible_reads(opened, source, row, end, meter=None, require_qualities=False):
    """Visit an inclusive, contiguous run. Every position in this interval is selected."""
    bam, groups, selected = opened
    for read in bam.fetch(row.contig, row.pos - 1, end):
        if meter is not None:
            meter.visit(read)
        if read.is_unmapped:
            continue
        sample = groups.get(read.get_tag("RG")) if read.has_tag("RG") else None
        if not sample:
            raise ValueError(f"{row.contig}:{row.pos}: missing or unknown read group")
        if sample != selected or read.flag & (0x100 | 0x200 | 0x400 | 0x800):
            continue
        mq = read.mapping_quality
        if mq == 255 or mq < source.mapq:
            continue
        if read.query_qualities is None:
            if require_qualities:
                raise ValueError(
                    f"{row.contig}:{row.pos}: unavailable quality array at a new site. "
                    "Re-extract with the native reader to distinguish missing and mixed qualities."
                )
            continue
        if any(op == 6 for op, _ in read.cigartuples or ()):
            raise ValueError(f"{row.contig}:{row.pos}: padded CIGAR requires native extraction")
        yield read


def cell(read, offset, ref, floor):
    bq = read.query_qualities[offset]
    if bq == 255 or bq < floor:
        return None
    if bq > 93:
        raise ValueError("quality outside the 0..93 profile, check the original BAM")
    base = read.query_sequence[offset].upper()
    if base == "=":
        base = ref
    if base in BASES:
        return base, int(read.is_reverse), bq, read.mapping_quality
    return None


def joint_at(opened, source: Source, row, *, meter=None, require_qualities=False) -> Counter:
    """Recount at a one-based row.contig, row.pos and row.ref, without requiring margins."""
    joint = Counter()
    for read in eligible_reads(opened, source, row, row.pos, meter, require_qualities):
        # Full length keeps insertions and soft clips in the query coordinate system.
        positions = read.get_reference_positions(full_length=True)
        try:
            offset = positions.index(row.pos - 1)
        except ValueError:
            continue  # deletion or reference skip
        key = cell(read, offset, row.ref, source.bq)
        if key is not None:
            if meter is not None and key not in joint:
                meter.new_cell()
            joint[key] += 1
    return joint


def _detail(opened, source: Source, row: Locus) -> list:
    return confirmed(row, joint_at(opened, source, row))


def confirmed(row: Locus, joint: Counter) -> list:
    strands, bqs, mqs = Counter(), Counter(), Counter()
    for (base, reverse, bq, mq), count in joint.items():
        strands[base, reverse] += count
        bqs[bq] += count
        mqs[mq] += count
    observed = {base: (strands[base, 0], strands[base, 1]) for base in BASES}
    if observed != row.strands or bqs != row.bq or mqs != row.mapq:
        raise ValueError(
            f"{row.contig}:{row.pos}: BAM strand counts or quality histograms disagree with "
            "evidence. Check the original sample and extraction profile."
        )
    return [[*key, count] for key, count in sorted(joint.items())]


def named_source(receipt, descriptor):
    source = source_from(receipt, descriptor)
    scope = source.scope
    if (
        scope.get("mode") != "named"
        or type(scope.get("version")) is not int
        or scope["version"] != 1
        or scope.get("allows_unassigned", False) is not False
    ):
        raise ValueError(f"{receipt}: select a version 1 named sample during extraction")
    sample = scope.get("selected_sample")
    ids = set()
    samples = set()
    groups = scope.get("read_groups")
    if not isinstance(groups, list):
        raise ValueError(f"{receipt}: expected named read groups, re-extract with --sample")
    for entry in groups:
        if not isinstance(entry, dict):
            raise ValueError(f"{receipt}: invalid read group")
        key, name = entry.get("id"), entry.get("sample")
        if (
            not isinstance(key, str)
            or not key.strip()
            or key in ids
            or not isinstance(name, str)
            or not name.strip()
        ):
            raise ValueError(f"{receipt}: expected unique read group IDs with named samples")
        ids.add(key)
        samples.add(name)
    declared = scope.get("declared_samples", sorted(samples))
    if (
        not isinstance(sample, str)
        or sample not in samples
        or type(declared) is not list
        or len(declared) != len(samples)
        or set(declared) != samples
    ):
        raise ValueError(
            f"{receipt}: sample assignment contradicts read groups, check the receipt or re-extract"
        )
    return source


def selected_rows(evidence, source, opened, targets, retain_alt):
    for row in loci(evidence, source, all_alts=True):
        site = screening.from_locus(row)
        selected = (
            bool(screening.uncertainty(site, targets))
            if targets
            else retain_alt is not None and site.peak() >= retain_alt
        )
        if selected and opened is None:
            raise ValueError(
                f"{row.contig}:{row.pos}: joint counts need --bam. "
                "Use --retain-alt none to stay offline."
            )
        yield row, selected


def replay(rows, opened, source):
    for row, selected in rows:
        yield row, _detail(opened, source, row) if selected else None


def write(
    evidence: Path,
    receipt: Path,
    descriptor: Path | None,
    bam: Path | None,
    retain_alt: int | None,
    output: TextIO,
    target_policies: str | None = None,
    *,
    schedule=None,
) -> dict:
    """Stream into the caller's staging file. Only a successful return validates the full input."""
    if retain_alt is not None and (type(retain_alt) is not int or not 0 <= retain_alt < 2**64):
        raise ValueError("retain_alt must be an unsigned 64-bit integer or None")
    source = named_source(receipt, descriptor)
    targets = None
    if target_policies is not None:
        targets = screening.parse_policies(
            target_policies, "--for-policies", source.bq, source.mapq
        )
    detailed_loci = detailed_observations = 0
    with open_bam(bam, source) if bam else nullcontext() as opened:
        sample = source.scope["selected_sample"]
        rows = selected_rows(evidence, source, opened, targets, retain_alt)
        run = replay if schedule is None else schedule.run
        for row, detail in run(rows, opened, source):
            if detail is not None:
                detailed_loci += 1
                detailed_observations += row.depth
            record = [
                row.contig,
                row.pos,
                row.ref,
                [n for base in BASES for n in row.strands[base]],
                sorted(row.bq.items()),
                sorted(row.mapq.items()),
                detail,
            ]
            output.write(json.dumps(record, separators=(",", ":")) + "\n")
    return {
        "source": {**source.identity, "bam_blake3": source.bam, "index_blake3": source.index},
        "sample": sample,
        "bam_checked": bam is not None,
        "bq": source.bq,
        "mapq": source.mapq,
        "loci": source.loci,
        "detailed_loci": detailed_loci,
        "detailed_observations": detailed_observations,
    }
