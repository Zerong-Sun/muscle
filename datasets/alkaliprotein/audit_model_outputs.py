"""Read-only FASTA audit for existing ProteinMPNN and MaskRGNN results.

This module can run on a Python 3.6 login node without installing dependencies.
Only file-level summaries leave the reader. No scoring or sampling is performed.
"""

import argparse
import hashlib
import json
import math
import re
from collections import Counter
from pathlib import Path
from statistics import mean


def entries(lines):
    header, pieces = None, []
    for line in lines:
        item = line.strip()
        if not item:
            continue
        if item.startswith(">"):
            if header is not None:
                yield header, "".join(pieces)
            header, pieces = item[1:], []
        elif header is None:
            raise ValueError("Expected a FASTA header")
        else:
            pieces.append(item)
    if header is None:
        raise ValueError("Empty FASTA")
    yield header, "".join(pieces)


def fields(header, model):
    if model == "MaskRGNN":
        parts = header.split("|")
        if not parts[0] or not any(p.startswith("ppl=") for p in parts[1:]):
            raise ValueError("Missing MaskRGNN metadata")
        return "sample", ["ppl"], parts[1:]
    if model != "ProteinMPNN":
        raise ValueError("Unsupported model")
    parts = [item.strip() for item in header.split(",")]
    if not parts[0]:
        raise ValueError("Missing ProteinMPNN name or temperature")
    if parts[0].startswith("T="):
        ids = [p for p in parts[1:] if p.startswith("sample=")]
        try:
            temperature = float(parts[0][2:])
        except ValueError:
            raise ValueError("Invalid temperature") from None
        if (
            not math.isfinite(temperature)
            or temperature <= 0
            or len(ids) != 1
            or not re.fullmatch(r"sample=[0-9]+", ids[0])
        ):
            raise ValueError("Invalid sample header")
        role = "sample"
    elif any(p.startswith("designed_chains=") for p in parts[1:]):
        role = "input"
    else:
        raise ValueError("Unknown ProteinMPNN record type")
    return role, ["score", "global_score"], parts[1:]


def audit_fasta(lines, model):
    roles = Counter()
    chains = Counter()
    values, seen = {}, set()
    for header, body in entries(lines):
        role, keys, metadata = fields(header, model)
        if not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWYX]+(?:/[ACDEFGHIKLMNPQRSTVWYX]+)*", body):
            raise ValueError("Invalid FASTA sequence or chain boundary")
        roles[role] += 1
        chains[body.count("/") + 1] += 1
        seen.add(hashlib.sha256(body.encode("ascii")).digest())
        for key in keys:
            raw = [s.split("=", 1)[1] for s in metadata if s.startswith(key + "=")]
            if len(raw) != 1:
                raise ValueError("Expected one value for " + key)
            try:
                number = float(raw[0])
            except ValueError:
                raise ValueError("Invalid number for " + key) from None
            if not math.isfinite(number) or number < (1 if key == "ppl" else 0):
                raise ValueError("Unavailable or out-of-range " + key)
            values.setdefault(role + "." + key, []).append(number)
    return {
        "schema": "alkaliprotein.model_output_audit.v1",
        "model": model,
        "roles": dict(roles),
        "chain_count_histogram": dict(chains),
        "records": sum(roles.values()),
        "distinct_sequence_strings": len(seen),
        "means_by_role": {k: mean(v) for k, v in values.items()},
        "metric": "exp_mean_position_entropy"
        if model == "MaskRGNN"
        else "negative_log_probability",
        "alkali_retention": None,
        "status": "format_checked_only",
    }


def digest(path):
    with path.open("rb") as source:
        h = hashlib.sha256()
        for chunk in iter(lambda: source.read(65536), b""):
            h.update(chunk)
        return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["ProteinMPNN", "MaskRGNN"])
    parser.add_argument("fasta", type=Path)
    parser.add_argument(
        "--reader-reference", type=Path, help="Local inference source for comparison"
    )
    args = parser.parse_args()
    with args.fasta.open(encoding="utf-8") as handle:
        result = audit_fasta(handle, args.model)
    result["fasta_sha256"] = digest(args.fasta)
    if args.reader_reference:
        # This file documents the format. It need not have produced the example.
        result["reference_source_sha256"] = digest(args.reader_reference)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
