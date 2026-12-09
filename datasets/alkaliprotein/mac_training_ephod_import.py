"""Capture and package matched EpHod and ESM-1v features for the Alkali baseline.

Run `capture` in the pinned upstream EpHod environment after populating
the torch hub cache from the official checkpoint sources. Then run `pack`
in the baseline environment to verify and convert the captured artifacts.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata
import json
import platform
import re
import resource
import sys
import tempfile
import time
from pathlib import Path

REVISION = "e823cd2f1172258dc1e81cc00326e6975f22d10a"
SOURCES = {
    "ephod/__init__.py": "40f97e8cfcc7db2837669605c964c0f0eb03621da2dfb26f5f7afae9e1b6acbf",
    "ephod/training/__init__.py": (
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    ),
    "ephod/run.py": "8bde8b8be81a513ef468f8e9b8e4ebbf4b07f7b6073fbbc9afa2f48d08d94f2b",
    "ephod/training/nn_models.py": (
        "7301be27ea56a7bd46068223abb8569c9e20bb3b3a6b52acd01dee3ff757f427"
    ),
    "ephod/data/ESM1v-SVR.pkl": "629723a22b3691d8b177abb8d8c8c36d8e36b4a16d2bf7eec616ea2afef16bdb",
}
ESM1V_FILENAME = "esm1v_t33_650M_UR90S_1.pt"
RLATTR_FILENAME = "ESM1v-RLATtr.pt"
RAW_FILES = ("esm1v_means.csv", "phopt_predictions.csv", "embeddings.csv")
HEX_SHA = re.compile(r"[0-9a-f]{64}")
AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")


def digest(path):
    output = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            output.update(block)
    return output.hexdigest()


def read_fasta(path):
    records = {}
    key = None
    for line in path.read_text(encoding="ascii").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            key = line[1:]
            if not HEX_SHA.fullmatch(key) or key in records:
                raise ValueError("EpHod FASTA headers must be unique SHA-256 sequence IDs")
            records[key] = ""
        elif key is None:
            raise ValueError("EpHod FASTA sequence before first header")
        else:
            records[key] += line
    if not records:
        raise ValueError("No EpHod FASTA records")
    for key, sequence in records.items():
        if not 0 < len(sequence) <= 1022 or set(sequence) - AMINO_ACIDS:
            raise ValueError(f"Invalid or overlength EpHod sequence {key}")
        if hashlib.sha256(sequence.encode("ascii")).hexdigest() != key:
            raise ValueError(f"EpHod FASTA sequence content differs from its ID {key}")
    return records


def capture(args, records):
    import numpy as np

    if args.run_dir.exists():
        raise FileExistsError(f"EpHod capture output already exists: {args.run_dir}")
    for relative, expected in SOURCES.items():
        if digest(args.upstream / relative) != expected:
            raise ValueError(f"EpHod pinned source differs: {relative}")
    import torch

    weights = {ESM1V_FILENAME: args.esm1v_sha256, RLATTR_FILENAME: args.rlat_sha256}
    checkpoints = Path(torch.hub.get_dir()) / "checkpoints"
    missing = [filename for filename in weights if not (checkpoints / filename).is_file()]
    if missing:
        raise FileNotFoundError(
            f"Missing official checkpoints in {checkpoints}: {', '.join(missing)}"
        )
    for filename, expected in weights.items():
        path = checkpoints / filename
        if not HEX_SHA.fullmatch(expected) or digest(path) != expected:
            raise ValueError(f"Checkpoint digest differs: {path}")

    sys.path.insert(0, str(args.upstream.resolve()))
    from ephod import run as official

    if Path(official.__file__).resolve() != (args.upstream / "ephod/run.py").resolve():
        raise ValueError("Imported EpHod entrypoint differs from the checksum-verified source")
    get_embeddings = official.EpHodModel.get_ESM1v_embeddings
    raw_means = {}

    def capture_esm1v(model, accessions, sequences):
        hidden = get_embeddings(model, accessions, sequences)
        if len(accessions) != 1 or len(sequences) != 1:
            raise ValueError("EpHod must use its original batch size of one")
        key, sequence = str(accessions[0]), str(sequences[0])
        if records.get(key) != sequence or key in raw_means:
            raise ValueError("Unexpected or truncated sequence returned by EpHod")
        if tuple(hidden.shape) != (1, 1280, len(sequence) + 2):
            raise ValueError("ESM-1v tensor must include one start and one end token")
        raw_means[key] = hidden[0, :, 1:-1].float().mean(dim=1).cpu().numpy()
        return hidden

    args.run_dir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.run_dir.parent) as work:
        output = Path(work) / "capture"
        official.EpHodModel.get_ESM1v_embeddings = capture_esm1v
        original_argv = sys.argv
        start = time.perf_counter()
        try:
            sys.argv = [
                "ephod/run.py",
                "--fasta_path",
                str(args.fasta.resolve()),
                "--save_dir",
                str(output),
                "--csv_name",
                "phopt_predictions.csv",
                "--save_embeddings",
                "1",
            ]
            official.main()
        finally:
            sys.argv = original_argv
            official.EpHodModel.get_ESM1v_embeddings = get_embeddings
        inference_seconds = time.perf_counter() - start
        if raw_means.keys() != records.keys():
            raise ValueError("Incomplete ESM-1v capture")
        with (output / RAW_FILES[0]).open("w", newline="", encoding="ascii") as stream:
            writer = csv.writer(stream)
            writer.writerow(["", *range(1280)])
            writer.writerows([key, *raw_means[key]] for key in raw_means)
        metadata = {
            "revision": REVISION,
            "weights_sha256": weights,
            "fasta_sha256": digest(args.fasta),
            "source_sha256": SOURCES,
            "outputs_sha256": {name: digest(output / name) for name in RAW_FILES},
            "platform": platform.platform(),
            "python_version": platform.python_version(),
            "torch_version": str(torch.__version__),
            "fair_esm_version": importlib.metadata.version("fair-esm"),
            "scikit_learn_version": importlib.metadata.version("scikit-learn"),
            "joblib_version": importlib.metadata.version("joblib"),
            "pandas_version": importlib.metadata.version("pandas"),
            "numpy_version": np.__version__,
            "device": "cuda" if torch.cuda.is_available() else "cpu",
            "batch_size": 1,
            "load_and_inference_seconds": inference_seconds,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            * (1 if platform.system() == "Darwin" else 1024),
        }
        (output / "capture.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
        output.rename(args.run_dir)
    print(f"Captured official EpHod and raw ESM-1v for {len(records)} chains")


def read_matrix(path, columns, ids):
    import numpy as np

    rows = {}
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream)
        if next(reader, None) != ["", *columns]:
            raise ValueError(f"Unexpected header in {path.name}")
        for row in reader:
            if len(row) != len(columns) + 1 or row[0] in rows or row[0] not in ids:
                raise ValueError(
                    f"Unexpected width, duplicate ID or unrecognized ID in {path.name}"
                )
            rows[row[0]] = row[1:]
    if rows.keys() != set(ids):
        raise ValueError(f"Missing FASTA IDs in {path.name}")
    array = np.asarray([rows[key] for key in ids], dtype=np.float32)
    if not np.isfinite(array).all():
        raise ValueError(f"Non-finite values in {path.name}")
    return array


def pack(args, records):
    import numpy as np

    capture_manifest = args.run_dir / "capture.json"
    metadata = json.loads(capture_manifest.read_text(encoding="utf-8"))
    if (
        metadata["revision"] != REVISION
        or metadata["source_sha256"] != SOURCES
        or metadata["fasta_sha256"] != digest(args.fasta)
        or metadata["batch_size"] != 1
        or metadata["weights_sha256"].keys() != {ESM1V_FILENAME, RLATTR_FILENAME}
        or any(not HEX_SHA.fullmatch(value) for value in metadata["weights_sha256"].values())
    ):
        raise ValueError("EpHod capture provenance differs from pinned source or eligible FASTA")
    for name in RAW_FILES:
        if metadata["outputs_sha256"][name] != digest(args.run_dir / name):
            raise ValueError(f"EpHod capture checksum differs: {name}")
    ids = sorted(records)
    esm1v = read_matrix(args.run_dir / RAW_FILES[0], [str(i) for i in range(1280)], ids)
    pred = read_matrix(args.run_dir / RAW_FILES[1], ["RLATtr", "SVR", "Ensemble"], ids)
    rlat = read_matrix(args.run_dir / RAW_FILES[2], [str(i) for i in range(2560)], ids)
    if not np.allclose(pred[:, 2], (pred[:, 0] + pred[:, 1]) / 2, rtol=1e-6, atol=1e-6):
        raise ValueError("EpHod Ensemble differs from the official RLATtr and SVR mean")
    blocks = {
        "esm1v.npz": (esm1v, "ESM1v 650M repr layer 33 mean of residues, excluding start/end"),
        "phopt.npz": (pred[:, [2]], "EpHod official Ensemble pHopt scalar"),
        "rlattr.npz": (rlat, "EpHod official 2560-dimensional RLATtr embedding"),
    }
    args.output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output) as work:
        staging = Path(work)
        for filename, (array, feature) in blocks.items():
            path = staging / filename
            np.savez_compressed(
                path, sequence_sha256=np.asarray(ids, dtype="U64"), embeddings=array
            )
            sidecar = {
                **metadata,
                "feature": feature,
                "capture_sha256": digest(capture_manifest),
                "npz_sha256": digest(path),
                "shape": list(array.shape),
                "dtype": "float32",
            }
            (staging / f"{filename}.json").write_text(
                json.dumps(sidecar, indent=2), encoding="utf-8"
            )
        for filename in blocks:
            (staging / filename).replace(args.output / filename)
            (staging / f"{filename}.json").replace(args.output / f"{filename}.json")
    print(f"Packaged matched EpHod features for {len(ids)} chains")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    launch = modes.add_parser("capture", help="Run pinned EpHod in the upstream environment")
    convert = modes.add_parser("pack", help="Convert a checksum-verified capture to NPZ")
    for command in (launch, convert):
        command.add_argument("--fasta", type=Path, required=True)
        command.add_argument("--run-dir", type=Path, required=True)
    launch.add_argument("--upstream", type=Path, required=True)
    launch.add_argument("--esm1v-sha256", required=True)
    launch.add_argument("--rlat-sha256", required=True)
    convert.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    records = read_fasta(args.fasta)
    if args.mode == "capture":
        capture(args, records)
    else:
        pack(args, records)


if __name__ == "__main__":
    main()
