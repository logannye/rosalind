"""Consume a complete regional or supplied-site TSV, one locus at a time."""

from dataclasses import dataclass

from blake3 import blake3

from provenance import uint

BASES = tuple("ACGT")


def histogram(raw, floor, limit, n):
    bins = {}
    last = floor - 1
    if raw != ".":
        for pair in raw.split(","):
            quality, count = pair.split(":")
            q, k = uint(quality, limit), uint(count)
            if q <= last or not k:
                raise ValueError(
                    f"expected increasing, positive histogram bins at quality >= {floor}"
                )
            bins[q] = k
            last = q
    if sum(bins.values()) != n:
        raise ValueError("histogram total differs from callable depth")
    return bins


@dataclass(frozen=True)
class Locus:
    contig: str
    pos: int
    ref: str
    alts: list
    depth: int
    strands: dict
    bq: dict
    mapq: dict


def parse_locus(row, source, all_alts):
    name, pos, ref = row["#contig"], uint(row["pos"], 2**32), row["ref"]
    if (
        not pos
        or not name
        or not name.isascii()
        or not name.isprintable()
        or " " in name
        or name.startswith("#")
    ):
        raise ValueError(
            "expected a visible ASCII contig without whitespace and one-based coordinate"
        )
    if ref not in BASES:
        raise ValueError("SNV screening requires an A/C/G/T reference")
    if all_alts:
        alts = [a for a in BASES if a != ref]
    else:
        alts = row["requested_alts"].split(",")
        if alts == ["."]:
            raise ValueError("no requested ALTs, use --all-alts for a region scan")
        if len(set(alts)) != len(alts) or any(a not in BASES or a == ref for a in alts):
            raise ValueError("expected distinct non-reference A/C/G/T ALTs")
    depth = uint(row["callable_depth"])
    strands = {}
    for base in BASES:
        key = base.lower()
        f, r = uint(row[key + "_fwd"]), uint(row[key + "_rev"])
        if f + r != uint(row[key]):
            raise ValueError(f"{key} count differs from strand total")
        strands[base] = (f, r)
    if sum(f + r for f, r in strands.values()) != depth:
        raise ValueError("allele counts differ from callable depth")
    bq = histogram(row["base_quality_histogram"], source.bq, 93, depth)
    mq = histogram(row["mapping_quality_histogram"], source.mapq, 254, depth)
    return Locus(name, pos, ref, alts, depth, strands, bq, mq)


def loci(path, source, all_alts):
    """Exhaust before publishing. Hash exactly the bytes parsed, including the header."""
    digest = blake3()
    seen, current, previous, count = set(), None, 0, 0
    with path.open("rb") as stream:
        header = stream.readline()
        digest.update(header)
        names = header.decode().rstrip("\r\n").split("\t")
        required = {
            "#contig",
            "pos",
            "ref",
            "requested_alts",
            "callable_depth",
            "base_quality_histogram",
            "mapping_quality_histogram",
        }
        required.update(b + suffix for b in "acgt" for suffix in ("", "_fwd", "_rev"))
        if len(set(names)) != len(names) or not required.issubset(names):
            raise ValueError(
                f"{path}:1: duplicate or missing evidence fields {sorted(required - set(names))}"
            )
        for number, raw in enumerate(stream, 2):
            digest.update(raw)
            values = raw.decode().rstrip("\r\n").split("\t")
            try:
                if len(values) != len(names):
                    raise ValueError("unexpected number of TSV fields")
                row = parse_locus(dict(zip(names, values)), source, all_alts)
                if current != row.contig:
                    if row.contig in seen:
                        raise ValueError("repeated contig block")
                    current, previous = row.contig, 0
                    seen.add(current)
                if row.pos <= previous:
                    raise ValueError("duplicate or unsorted evidence locus")
                previous = row.pos
            except ValueError as exc:
                raise ValueError(f"{path}:{number}: {exc}") from exc
            count += 1
            yield row
    if digest.hexdigest() != source.digest or count != source.loci:
        raise ValueError(f"{path}: TSV digest or locus count differs from receipt")
