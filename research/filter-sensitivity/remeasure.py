"""Optional local BAM readback at unresolved positions only."""

from collections import Counter
from contextlib import ExitStack, contextmanager
from pathlib import Path

from blake3 import blake3

from observations import BASES
from provenance import unique_keys


def file_hash(path):
    hasher = blake3()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


@contextmanager
def open_bam(path, source):
    try:
        import pysam
    except ImportError as exc:
        raise ValueError("install pysam==0.23.3 for --resolve-bam, or omit that option") from exc
    index = Path(str(path) + ".bai")
    if not path.is_file() or not index.is_file():
        raise ValueError("supply a local BAM with its original adjacent .bam.bai")
    if source.scope.get("mode") != "named" or source.scope.get("version") != 1:
        raise ValueError("BAM resolution requires recorded named-sample scope. Use offline mode.")
    if file_hash(path) != source.bam or file_hash(index) != source.index:
        raise ValueError("BAM or index differs from the extraction. Use the original pair.")
    with pysam.AlignmentFile(str(path.resolve()), "rb", index_filename=str(index.resolve())) as bam:
        if not bam.is_bam:
            raise ValueError("only indexed BAM is supported for resolution")
        groups = unique_keys([(g["ID"], g.get("SM")) for g in bam.header.to_dict().get("RG", [])])
        scope_groups = unique_keys(
            [(g["id"], g.get("sample")) for g in source.scope["read_groups"]]
        )
        selected = source.scope["selected_sample"]
        if not selected or selected not in groups.values() or groups != scope_groups:
            raise ValueError("recorded sample assignment differs from BAM header")
        yield bam, groups, selected
    if file_hash(path) != source.bam or file_hash(index) != source.index:
        raise ValueError("BAM or index changed during analysis")


@contextmanager
def resolver(path, source):
    """Open and hash BAM only if a position actually requires it."""
    with ExitStack() as stack:
        bam = None

        def resolve(row, bq, mapq):
            nonlocal bam
            if bam is None:
                bam = stack.enter_context(open_bam(path, source))
            return recount(bam, source, row, bq, mapq)

        yield resolve if path is not None else None


def recount(opened, source, row, bq, mapq):
    bam, groups, selected = opened
    old, new, base_hist, map_hist = Counter(), Counter(), Counter(), Counter()
    for read in bam.fetch(row.contig, row.pos - 1, row.pos):
        if read.is_unmapped:
            continue
        sample = groups.get(read.get_tag("RG")) if read.has_tag("RG") else None
        if not sample:
            raise ValueError(f"{row.contig}:{row.pos}: missing or unknown read group")
        if sample != selected or read.flag & (0x100 | 0x200 | 0x400 | 0x800):
            continue
        m = read.mapping_quality
        if m == 255 or m < source.mapq or read.query_qualities is None:
            continue
        if any(op == 6 for op, _ in read.cigartuples or ()):
            raise ValueError("padded CIGAR requires native re-extraction at the requested floors")
        q = next(
            (i for i, pos in read.get_aligned_pairs(matches_only=True) if pos == row.pos - 1), None
        )
        if q is None:
            continue
        quality = read.query_qualities[q]
        base = read.query_sequence[q].upper()
        if base == "=":
            base = row.ref
        if quality == 255 or quality < source.bq or base not in BASES:
            continue
        key = (base, read.is_reverse)
        old[key] += 1
        base_hist[quality] += 1
        map_hist[m] += 1
        if quality >= bq and m >= mapq:
            new[key] += 1
    strands = {a: (old[a, False], old[a, True]) for a in BASES}
    if strands != row.strands or base_hist != row.bq or map_hist != row.mapq:
        raise ValueError(f"{row.contig}:{row.pos}: original BAM recount disagrees with evidence")
    return sum(new.values()), {a: (new[a, False], new[a, True]) for a in BASES}
