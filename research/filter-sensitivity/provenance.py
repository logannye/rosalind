"""Check v5 evidence receipt integrity and recover the original profile offline."""

import json
import re
from dataclasses import dataclass

from blake3 import blake3


def uint(value, maximum=2**64 - 1):
    if (
        not isinstance(value, str)
        or not re.fullmatch(r"0|[1-9][0-9]{0,19}", value)
        or int(value) > maximum
    ):
        raise ValueError(f"expected integer 0 through {maximum}, got {str(value)[:40]!r}")
    return int(value)


def unique_keys(items):
    result = dict(items)
    if len(result) != len(items):
        raise ValueError("duplicate keys")
    return result


def read_json(path):
    with path.open("rb") as source:
        raw = source.read((32 << 20) + 1)
    if len(raw) > 32 << 20:
        raise ValueError(f"{path}: exceeds the 32 MiB metadata limit")
    return json.loads(raw, object_pairs_hook=unique_keys), blake3(raw).hexdigest()


def canonical_hash(obj):
    raw = json.dumps(obj, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
    return blake3(raw.encode()).hexdigest()


def require(obj, **values):
    for name, expected in values.items():
        if obj.get(name) != expected or type(obj[name]) is not type(expected):
            raise ValueError(f"expected {name}={expected!r}, got {obj.get(name)!r}")


def check_seals(receipt):
    # RunManifest::content_hash uses sorted digests, never recorded paths.
    claim = dict(receipt)
    measurements = dict(claim.pop("measurements"))
    claim["params"] = dict(claim["params"])
    expected = claim["params"].pop("manifest_blake3")
    for side in ("inputs", "outputs"):
        claim[side] = sorted(entry["blake3"] for entry in claim[side])
        if not all(re.fullmatch("[a-f0-9]{64}", value) for value in claim[side]):
            raise ValueError("malformed content digest")
    if canonical_hash(claim) != expected:
        raise ValueError("receipt claim hash mismatch")
    measured = measurements.pop("measurement_blake3")
    if canonical_hash(measurements) != measured:
        raise ValueError("receipt measurement hash mismatch")
    return claim["inputs"]


@dataclass(frozen=True)
class Source:
    bq: int
    mapq: int
    loci: int
    digest: str
    bam: str
    index: str
    scope: dict
    identity: dict


def source_from(receipt_path, descriptor_path=None):
    receipt, receipt_hash = read_json(receipt_path)
    params = receipt["params"]
    require(
        params,
        schema_version="5",
        run_status="completed",
        **{"producer.name": "rosalind", "evidence.profile": "shortread-dna-readcount-v1"},
    )
    inputs = check_seals(receipt)
    mask = uint(params["evidence.fields"], 127)
    required = 1 | 2 | 4 | 16
    if mask & required != required:
        raise ValueError("re-export with --fields depths,alleles,strands,quality-histograms")
    require(params, **{"evidence.schema": "1" if mask == 63 else "2"})
    if "evidence.fields_version" in params or mask != 63:
        require(params, **{"evidence.fields_version": "2" if mask & 64 else "1"})
    command = receipt["subcommand"]
    identity = {
        "receipt_blake3": receipt_hash,
        "claim_blake3": params["manifest_blake3"],
        "subcommand": command,
        "producer_version": receipt["tool_version"],
    }
    scope = json.loads(params.get("evidence.sample_scope", "{}"), object_pairs_hook=unique_keys)
    argv = json.loads(params["command_argv"])

    def marker(flag, kind=""):
        if argv.count(flag) != 1:
            raise ValueError(f"expected one {flag} in the recorded recipe")
        value = argv[argv.index(flag) + 1]
        if not value.startswith(kind):
            raise ValueError(f"missing {kind} content marker for {flag}")
        return value[len(kind) :]

    if command == "analyze evidence":
        if descriptor_path is not None:
            raise ValueError("omit --descriptor for direct analyze evidence receipts")
        require(
            params,
            **{
                "evidence.counting_unit": "read",
                "evidence.sampling": "none",
                "evidence.excluded_flags": "unmapped,secondary,supplementary,duplicate,qc-failed",
            },
        )
        bq, mapq = params["base_quality_threshold"], params["mapq_threshold"]
        if (marker("--base-quality-threshold"), marker("--mapq-threshold")) != (bq, mapq):
            raise ValueError("receipt quality floors disagree with the recorded recipe")
        if "--sample" in argv and scope.get("mode") == "named":
            if marker("--sample") != scope.get("selected_sample"):
                raise ValueError(f"{receipt_path}: named sample differs from recorded recipe")
        bam, index = marker("--alignments", "@in:"), marker("--alignment-index", "@in:")
        if bam not in inputs or index not in inputs:
            raise ValueError("alignment or index marker absent from receipt inputs")
        for flag, key in (("--reference", "reference_blake3"), ("--reference-fai", "fai_blake3")):
            if flag in argv:
                value = marker(flag, "@in:")
                if value not in inputs:
                    raise ValueError(f"{receipt_path}: {flag} marker absent from receipt inputs")
                identity[key] = value
        role = "exact-evidence"
    elif command == "dataset extract":
        if descriptor_path is None:
            raise ValueError(
                "supply --descriptor dataset.descriptor.json to recover original quality floors"
            )
        desc, digest = read_json(descriptor_path)
        if digest not in inputs:
            raise ValueError("descriptor hash absent from receipt inputs")
        require(params, **{"evidence.semantics": "exact-read-summary-v1"})
        if type(desc["fields"]) is not int or desc["fields"] & mask != mask:
            raise ValueError("descriptor does not supply the exported evidence fields")
        require(
            desc,
            version=1,
            dataset_namespace=params["dataset.namespace"],
            compatibility_blake3=params["dataset.compatibility_blake3"],
            counting_unit="read",
            sampling="none",
            semantics="exact-read-summary-v1",
            sample_scope=scope,
            has_reference=True,
        )
        profile = desc["profile"]
        require(
            profile,
            exclude_secondary=True,
            exclude_supplementary=True,
            exclude_qc_fail=True,
            exclude_duplicates=True,
        )
        bq, mapq = str(profile["min_base_quality"]), str(profile["min_mapq"])
        sources = unique_keys([(item["role"], item["blake3"]) for item in desc["sources"]])
        bam, index = sources["alignments"], sources["alignment-index"]
        for name, key in (("reference", "reference_blake3"), ("reference-fai", "fai_blake3")):
            if name in sources:
                identity[key] = sources[name]
        identity["descriptor_blake3"] = digest
        role = "evidence"
    else:
        raise ValueError("use an analyze evidence or dataset extract TSV receipt")

    output = marker("-o", "@out:")
    matches = [
        entry["blake3"]
        for i, entry in enumerate(receipt["outputs"])
        if params[f"artifact.output.{i}.role"] == role
        and params[f"artifact.output.{i}.format"] == "tsv"
    ]
    if matches != [output]:
        raise ValueError("expected exactly one matching evidence TSV output")
    loci = uint(receipt["measurements"]["execution.emitted_loci"])
    identity.update(tsv_blake3=output, sample_mode=scope.get("mode", "unrecorded"))
    return Source(uint(bq, 93), uint(mapq, 254), loci, output, bam, index, scope, identity)
