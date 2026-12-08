"""Build a local, full-residue ESM-2 cache for the frozen Alkali training views."""

import argparse
import csv
import hashlib
import json
import platform
import resource
import subprocess
import tempfile
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np


@dataclass(frozen=True)
class Checkpoint:
    repo_id: str
    revision: str
    weights_sha256: str
    dimension: int


CHECKPOINTS = {
    "150m": Checkpoint(
        "biohub/esm2_t30_150M_UR50D",
        "a695f6045e2e32885fa60af20c13cb35398ce30c",
        "c3f1da8aea53bddd32c246c86168c23b9fd72341fb9db9a94436f855f5053566",
        640,
    ),
    "35m": Checkpoint(
        "biohub/esm2_t12_35M_UR50D",
        "6fbf070e65b0b7291e7bbcd451118c216cff79d8",
        "e35647818e0e064351d4531ed480d225a002567b4b2b93ad3a9246d753150fc0",
        480,
    ),
}
MODEL_FILES = (
    "config.json",
    "model.safetensors",
    "special_tokens_map.json",
    "tokenizer_config.json",
    "vocab.txt",
)
AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
WINDOW_LENGTH = 1022
WINDOW_OVERLAP = 256
COVERAGE_COLUMNS = (
    "sequence_id",
    "sequence_sha256",
    "chain_ids_json",
    "construct_ids_json",
    "length",
    "assembly",
    "length_bin",
    "window_count",
    "status",
    "feature_index",
    "reason",
)


@dataclass
class Chain:
    sequence: str
    chain_ids: set[str] = field(default_factory=set)
    construct_ids: set[str] = field(default_factory=set)
    assembly_states: set[str] = field(default_factory=set)

    @property
    def length_bin(self):
        length = len(self.sequence)
        if length <= 150:
            return "1-150"
        if length <= 400:
            return "151-400"
        if length <= WINDOW_LENGTH:
            return "401-1022"
        return "1023+"

    @property
    def assembly(self):
        for state in ("multichain", "one_chain_copy_number_unknown", "single_chain"):
            if state in self.assembly_states:
                return state
        raise ValueError("Sequence has no construct assembly state")


def file_sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def add_construct(chains, construct_id, parts):
    copies = [int(part["copy_number"]) if part["copy_number"] else None for part in parts]
    if not parts or any(copy is not None and copy < 1 for copy in copies):
        raise ValueError(f"Missing chains or invalid copy number for {construct_id}")
    if len(parts) > 1 or (copies[0] and copies[0] > 1):
        assembly = "multichain"
    else:
        assembly = "single_chain" if copies[0] == 1 else "one_chain_copy_number_unknown"
    for part in parts:
        sequence = part["sequence"]
        digest = part["sequence_sha256"]
        if not sequence or set(sequence) - AMINO_ACIDS:
            raise ValueError(f"Invalid amino-acid alphabet for chain {part['chain_id']}")
        if hashlib.sha256(sequence.encode("ascii")).hexdigest() != digest:
            raise ValueError(f"Sequence digest mismatch for chain {part['chain_id']}")
        chain = chains.setdefault(digest, Chain(sequence))
        chain.chain_ids.add(part["chain_id"])
        chain.construct_ids.add(construct_id)
        chain.assembly_states.add(assembly)


def read_chains(views):
    with (views / "observations.csv").open(encoding="utf-8", newline="") as stream:
        eligible = {
            row["construct_id"] for row in csv.DictReader(stream) if row["model_eligible"] == "true"
        }
    chains = {}
    with (views / "constructs.csv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            construct_id = row["construct_id"]
            if construct_id not in eligible:
                continue
            eligible.remove(construct_id)
            add_construct(chains, construct_id, json.loads(row["chains_json"]))
    if eligible or not chains:
        raise ValueError(
            f"Incomplete eligible construct–chain join ({len(eligible)} unjoined constructs)"
        )
    return chains


def read_scoring_chains(path):
    from audit_prospective import read_rows

    parts = read_rows(
        str(path),
        path.read_bytes(),
        (
            "construct_id",
            "chain_id",
            "sequence_sha256",
            "sequence",
            "chain_role",
            "copy_number",
        ),
    )
    grouped = defaultdict(list)
    chain_ids = set()
    for row in parts:
        if not row["construct_id"] or not row["chain_id"] or row["chain_id"] in chain_ids:
            raise ValueError("Require nonempty construct IDs and unique nonempty chain IDs")
        chain_ids.add(row["chain_id"])
        grouped[row["construct_id"]].append(row)
    if not grouped:
        raise ValueError("The scoring input has no chain records")
    chains = {}
    for construct_id, rows in grouped.items():
        add_construct(chains, construct_id, rows)
    return chains


def pilot_chains(chains, limit):
    if not limit or limit >= len(chains):
        return set(chains)
    strata = defaultdict(list)
    for digest, chain in sorted(chains.items(), key=lambda item: (len(item[1].sequence), item[0])):
        strata[(chain.assembly, chain.length_bin)].append(digest)
    # Sample across the length range in each stratum, including its endpoints.
    ordered = []
    for members in strata.values():
        alternating = []
        for index in range((len(members) + 1) // 2):
            alternating.append(members[index])
            if index < len(members) // 2:
                alternating.append(members[-index - 1])
        ordered.append(alternating)
    selected = [
        group[index]
        for index in range(max(map(len, ordered)))
        for group in ordered
        if index < len(group)
    ]
    return set(selected[:limit])


def windows(length):
    spans = [(0, min(WINDOW_LENGTH, length))]
    while spans[-1][1] < length:
        start = spans[-1][1] - WINDOW_OVERLAP
        spans.append((start, min(start + WINDOW_LENGTH, length)))
    return spans


def token_batches(members, chains, limit, tokens):
    strata = defaultdict(list)
    for digest in sorted(members, key=lambda key: (len(chains[key].sequence), key)):
        chain = chains[digest]
        if len(chain.sequence) > WINDOW_LENGTH:
            yield [digest]
        else:
            strata[(chain.assembly, chain.length_bin)].append(digest)
    for group in strata.values():
        batch = []
        for digest in group:
            padded_width = len(chains[digest].sequence) + 2
            if batch and (len(batch) == limit or padded_width * (len(batch) + 1) > tokens):
                yield batch
                batch = []
            batch.append(digest)
        if batch:
            yield batch


def sys_info(*command):
    try:
        return subprocess.check_output(
            command, text=True, timeout=10, stderr=subprocess.DEVNULL
        ).strip()
    except (OSError, subprocess.SubprocessError):
        return None


def load_model(args, torch):
    from huggingface_hub import snapshot_download
    from transformers import EsmModel, EsmTokenizer

    checkpoint = CHECKPOINTS[args.model]
    path = args.checkpoint_dir or Path(
        snapshot_download(
            checkpoint.repo_id,
            revision=checkpoint.revision,
            allow_patterns=MODEL_FILES,
            token=False,
            local_files_only=not args.download,
        )
    )
    if file_sha256(path / "model.safetensors") != checkpoint.weights_sha256:
        raise ValueError(f"Unexpected weights hash for {checkpoint.repo_id}")
    tokenizer = EsmTokenizer.from_pretrained(path, local_files_only=True)
    model, info = EsmModel.from_pretrained(
        path,
        add_pooling_layer=False,
        local_files_only=True,
        use_safetensors=True,
        output_loading_info=True,
    )
    if info["missing_keys"] or info["mismatched_keys"]:
        raise ValueError(f"Incomplete model load for {checkpoint.repo_id}: {info}")
    model.to(device=args.device, dtype=torch.float32).eval().requires_grad_(False)
    return model, tokenizer


def residues(model, tokenizer, torch, sequences, device):
    encoded = tokenizer(
        sequences,
        padding=True,
        truncation=False,
        return_special_tokens_mask=True,
        return_tensors="pt",
    )
    mask = encoded["attention_mask"].bool() & ~encoded.pop("special_tokens_mask").bool()
    if mask.sum(dim=1).tolist() != list(map(len, sequences)):
        raise ValueError("Tokenizer did not produce exactly one non-special token per residue")
    with torch.inference_mode():
        state = model(**encoded.to(device)).last_hidden_state.float().cpu()
        return [hidden[keep].numpy() for hidden, keep in zip(state, mask, strict=True)]


def extract_batch(model, tokenizer, torch, sequences, device, dimension):
    if len(sequences) == 1 and len(sequences[0]) > WINDOW_LENGTH:
        sequence = sequences[0]
        combined = np.zeros((len(sequence), dimension), dtype=np.float32)
        count = np.zeros(len(sequence), dtype=np.int32)
        for start, end in windows(len(sequence)):
            (encoded,) = residues(model, tokenizer, torch, [sequence[start:end]], device)
            combined[start:end] += encoded
            count[start:end] += 1
        if not np.all(count > 0):
            raise ValueError("Residue windows left positions uncovered")
        vectors = [(combined / count[:, None].astype(np.float32)).mean(axis=0)]
    else:
        vectors = [
            encoded.mean(axis=0) for encoded in residues(model, tokenizer, torch, sequences, device)
        ]
    if any(vector.shape != (dimension,) or not np.isfinite(vector).all() for vector in vectors):
        raise ValueError("Invalid embedding dimension or non-finite values")
    return vectors


def extract(args, chains, selected, torch):
    clock = perf_counter()
    model, tokenizer = load_model(args, torch)
    load_seconds = perf_counter() - clock
    extraction_start = perf_counter()
    dimension = CHECKPOINTS[args.model].dimension
    vectors, errors, timings = {}, {}, []

    def run(batch):
        start = perf_counter()
        try:
            result = extract_batch(
                model,
                tokenizer,
                torch,
                [chains[digest].sequence for digest in batch],
                args.device,
                dimension,
            )
        except (RuntimeError, ValueError) as error:
            if args.device == "mps":
                torch.mps.empty_cache()
            if len(batch) == 1:
                errors[batch[0]] = f"{type(error).__name__}: {error}"
            else:
                midpoint = len(batch) // 2
                run(batch[:midpoint])
                run(batch[midpoint:])
            return
        elapsed = perf_counter() - start
        vectors.update(zip(batch, result, strict=True))
        first = chains[batch[0]]
        timings.append(
            {
                "length_bin": first.length_bin,
                "assembly": first.assembly,
                "batch_size": len(batch),
                "max_residues": max(len(chains[key].sequence) for key in batch),
                "elapsed_s": elapsed,
                "mps_driver_allocated_bytes_after": torch.mps.driver_allocated_memory()
                if args.device == "mps"
                else None,
            }
        )

    for batch in token_batches(selected, chains, args.max_batch_size, args.tokens_per_batch):
        run(batch)
    return vectors, errors, timings, load_seconds, perf_counter() - extraction_start


def coverage_rows(chains, vectors, errors):
    indices = {digest: index for index, digest in enumerate(sorted(vectors))}
    for digest, chain in sorted(chains.items()):
        if digest in indices:
            status = "available"
        elif digest in errors:
            status = "failed"
        else:
            status = "not_selected"
        yield dict(
            sequence_id=digest,
            sequence_sha256=digest,
            chain_ids_json=json.dumps(sorted(chain.chain_ids)),
            construct_ids_json=json.dumps(sorted(chain.construct_ids)),
            length=len(chain.sequence),
            assembly=chain.assembly,
            length_bin=chain.length_bin,
            window_count=len(windows(len(chain.sequence))),
            status=status,
            feature_index=indices.get(digest, ""),
            reason=errors.get(digest, ""),
        )


def write_atomic(destination, write, *, binary=False):
    kwargs = {} if binary else {"encoding": "utf-8", "newline": ""}
    with tempfile.NamedTemporaryFile(
        dir=destination.parent, mode="wb" if binary else "w", delete=False, **kwargs
    ) as stream:
        temporary = Path(stream.name)
        try:
            write(stream)
            stream.close()
            temporary.replace(destination)
        finally:
            temporary.unlink(missing_ok=True)


def write_results(args, chains, vectors, errors, metadata):
    npz = args.output
    npz.parent.mkdir(parents=True, exist_ok=True)
    coverage = npz.with_suffix(".coverage.csv")
    keys = sorted(vectors)
    matrix = (
        np.stack([vectors[key] for key in keys])
        if keys
        else np.empty((0, CHECKPOINTS[args.model].dimension), np.float32)
    )

    def write_coverage(stream):
        writer = csv.DictWriter(stream, fieldnames=COVERAGE_COLUMNS)
        writer.writeheader()
        writer.writerows(coverage_rows(chains, vectors, errors))

    write_atomic(coverage, write_coverage)
    write_atomic(
        npz,
        lambda stream: np.savez_compressed(
            stream,
            sequence_sha256=np.asarray(keys, dtype="U64"),
            embeddings=matrix,
        ),
        binary=True,
    )
    metadata.update(
        shape=list(matrix.shape), npz_sha256=file_sha256(npz), coverage_sha256=file_sha256(coverage)
    )
    write_atomic(
        npz.with_suffix(".npz.json"),
        lambda stream: json.dump(metadata, stream, indent=2, sort_keys=True),
    )


def timing_summary(chains, timings):
    sizes = defaultdict(int)
    for chain in chains.values():
        sizes[(chain.assembly, chain.length_bin)] += 1
    per_chain = defaultdict(list)
    for batch in timings:
        per_chain[(batch["assembly"], batch["length_bin"])].extend(
            [batch["elapsed_s"] / batch["batch_size"]] * batch["batch_size"],
        )
    return [
        dict(
            assembly=assembly,
            length_bin=length_bin,
            n_eligible=sizes[key],
            n_timed=len(per_chain[key]),
            median_seconds_per_chain=median(per_chain[key]) if per_chain[key] else None,
        )
        for key in sorted(sizes)
        for assembly, length_bin in [key]
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs_arg = parser.add_mutually_exclusive_group(required=True)
    inputs_arg.add_argument("--views", type=Path)
    inputs_arg.add_argument("--chains", type=Path, help="Embed outcome-blinded inference chains")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--model", default="150m", choices=CHECKPOINTS)
    parser.add_argument("--device", default="auto", choices=("auto", "cpu", "mps", "cuda"))
    parser.add_argument("--checkpoint-dir", type=Path, help="Use a local model snapshot")
    parser.add_argument(
        "--download",
        action="store_true",
        help="Download only the pinned public checkpoint files if absent",
    )
    parser.add_argument("--pilot-size", type=int, default=0, help="0 extracts all eligible chains")
    parser.add_argument("--max-batch-size", type=int, default=4)
    parser.add_argument("--tokens-per-batch", type=int, default=1600)
    parser.add_argument("--cpu-threads", type=int, default=4)
    args = parser.parse_args()
    if not args.output.name.endswith(".npz"):
        parser.error("--output must end in .npz")
    if (
        min(args.max_batch_size, args.cpu_threads) < 1
        or args.pilot_size < 0
        or args.tokens_per_batch < WINDOW_LENGTH + 2
    ):
        parser.error("invalid pilot, batch, token or thread limit")

    import torch
    import transformers

    devices = {
        "mps": torch.backends.mps.is_available(),
        "cuda": torch.cuda.is_available(),
        "cpu": True,
    }
    if args.device == "auto":
        args.device = next(name for name in ("mps", "cuda", "cpu") if devices[name])
    if not devices[args.device]:
        parser.error(f"{args.device} is unavailable")
    torch.set_num_threads(args.cpu_threads)
    before = sys_info("memory_pressure", "-Q")
    if args.views:
        inputs = {
            name: file_sha256(args.views / name) for name in ("observations.csv", "constructs.csv")
        }
        chains = read_chains(args.views)
    else:
        inputs = {"scoring_chains.csv": file_sha256(args.chains)}
        chains = read_scoring_chains(args.chains)
    selected = pilot_chains(chains, args.pilot_size)
    vectors, errors, timings, load_s, elapsed_s = extract(args, chains, selected, torch)
    rows = timing_summary(chains, timings)
    after = sys_info("memory_pressure", "-Q")
    checkpoint = CHECKPOINTS[args.model]
    metadata = dict(
        model=args.model,
        repo_id=checkpoint.repo_id,
        revision=checkpoint.revision,
        weights_sha256=checkpoint.weights_sha256,
        device=args.device,
        dtype="float32",
        pooling="last_hidden_state_mean_non_special_residues",
        long_chain_protocol={
            "window_length": WINDOW_LENGTH,
            "overlap": WINDOW_OVERLAP,
            "merge": "mean_by_residue_coordinate",
        },
        construct_protocol="each_chain_separately; aggregate only with every chain present",
        input_sha256=inputs,
        n_eligible=len(chains),
        n_requested=len(selected),
        n_failed=len(errors),
        model_load_s=load_s,
        elapsed_s=elapsed_s,
        n_batches=len(timings),
        batch_timings=timings,
        strata=rows,
        estimated_full_extraction_s=sum(
            row["n_eligible"] * row["median_seconds_per_chain"] for row in rows
        )
        if all(row["median_seconds_per_chain"] is not None for row in rows)
        else None,
        soft_memory_query_before=before,
        soft_memory_query_after=after,
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        * (1 if platform.system() == "Darwin" else 1024),
        max_batch_end_mps_driver_bytes=max(
            (row["mps_driver_allocated_bytes_after"] for row in timings), default=None
        )
        if args.device == "mps"
        else None,
        platform=platform.platform(),
        processor=sys_info("sysctl", "-n", "machdep.cpu.brand_string"),
        hardware_ram_bytes=sys_info("sysctl", "-n", "hw.memsize"),
        python_version=platform.python_version(),
        mps_built=torch.backends.mps.is_built(),
        mps_available=devices["mps"],
        torch_version=str(torch.__version__),
        transformers_version=transformers.__version__,
        numpy_version=np.__version__,
        pilot_size=args.pilot_size,
        max_batch_size=args.max_batch_size,
        tokens_per_batch=args.tokens_per_batch,
        cpu_threads=args.cpu_threads,
    )
    write_results(args, chains, vectors, errors, metadata)
    print(
        f"{args.model} {args.device}: cached {len(vectors)}/{len(selected)} chains "
        f"in {elapsed_s:.2f}s after {load_s:.2f}s load"
    )
    if errors:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
