"""Offline CPU-only ESM-2 features for D1. Invoke as a module from the repo root."""

import argparse
import csv
import json
import os
import platform
from datetime import datetime
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
from time import perf_counter, process_time

MODEL = "facebook/esm2_t6_8M_UR50D"
REVISION = "c731040fcd8d73dceaa04b0a8e6329b345b0f5df"
FILES = {
    "model.safetensors": "24c5fa474c48f3b754b86efe752d5f189d2bcd88190fa2270fc92b2ef3034189",
    "config.json": "facb9355e8252149f6f99dff5fd1e32e890c3c655362b261d0c81cd6b5839c85",
    "special_tokens_map.json": "3aedcd4211c0d43aec4e607ff60a63255f3174ead795e997350f09a5f8cd9ee1",
    "tokenizer_config.json": "7e9161ecdb548ec45a41cbc6b24aa4476fdd418461f491c4207baa99419a29ad",
    "vocab.txt": "0b82cc0a7c7cf9e567b1e5892d793285b9fbae822c964ca48696f7db44598e03",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    target = args.output / "features.npz"
    manifest = args.output / "manifest.json"
    if target.exists() or manifest.exists():
        raise FileExistsError("Use a new output directory for each run.")
    started = datetime.now().astimezone().isoformat()
    wall, cpu = perf_counter(), process_time()
    for name, checksum in FILES.items():
        if digest(args.snapshot / name) != checksum:
            raise ValueError(f"Unexpected file for {MODEL}@{REVISION}: {name}")

    os.environ.update(HF_HUB_OFFLINE="1", TRANSFORMERS_OFFLINE="1", HF_HUB_DISABLE_TELEMETRY="1")
    import numpy as np
    import torch
    from transformers import EsmModel, EsmTokenizer

    from molecular_dynamics.database.frontier.a2.v1 import sources

    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    tokenizer = EsmTokenizer.from_pretrained(args.snapshot, local_files_only=True)
    model, info = EsmModel.from_pretrained(
        args.snapshot,
        local_files_only=True,
        use_safetensors=True,
        add_pooling_layer=False,
        output_loading_info=True,
    )
    if info["missing_keys"] or info["mismatched_keys"] or info["error_msgs"]:
        raise ValueError(info)
    model.to("cpu").eval()
    with (sources.OBS / "source.csv").open(newline="") as stream:
        domains = [r["domain"] for r in csv.DictReader(stream)]
    if set(domains) != {"1ha8A00", "1e8rA00", "1kloA01", "1kwgA03", "1gcyA02"} or len(domains) != 5:
        raise ValueError("D1 domain list has changed.")

    features, hashes, times = {}, {}, {}
    with torch.inference_mode():
        for domain in domains:
            identity = sources._identity(domain)
            seq = identity["sequence"]
            hashes[domain] = identity["sequence_hash"]
            start = perf_counter()
            inputs = tokenizer(seq, return_tensors="pt")
            ids = inputs["input_ids"][0].tolist()
            if tokenizer.convert_ids_to_tokens(ids) != ["<cls>", *seq, "<eos>"]:
                raise ValueError(f"{domain}: token and residue order differ")
            arr = model(**inputs).last_hidden_state[0, 1:-1].numpy().copy()
            times[domain] = perf_counter() - start
            if (
                arr.shape != (len(seq), 320)
                or arr.dtype != np.float32
                or not np.isfinite(arr).all()
            ):
                raise ValueError(f"{domain}: invalid embedding")
            features[domain] = arr
    np.savez_compressed(target, **features)
    with np.load(target, allow_pickle=False) as saved:
        for key, arr in features.items():
            np.testing.assert_array_equal(saved[key], arr)
    report = {
        "model": MODEL,
        "revision": REVISION,
        "source": f"https://huggingface.co/{MODEL}/tree/{REVISION}",
        "snapshot_sha256": FILES,
        "snapshot_bytes": sum((args.snapshot / name).stat().st_size for name in FILES),
        "embed_py_sha256": digest(Path(__file__)),
        "sequence_hashes": hashes,
        "shapes": {key: list(arr.shape) for key, arr in features.items()},
        "layer": 6,
        "representation": "last_hidden_state[0,1:-1], float32, no pooling",
        "pretraining_exposure": "unknown",
        "features_sha256": digest(target),
        "features_bytes": target.stat().st_size,
        "started": started,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "packages": {
            p: version(p)
            for p in (
                "torch",
                "numpy",
                "transformers",
                "safetensors",
                "tokenizers",
                "huggingface-hub",
            )
        },
        "device": "cpu",
        "threads": 1,
        "per_sequence_wall_s": times,
        "wall_s": perf_counter() - wall,
        "cpu_s": process_time() - cpu,
    }
    manifest.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
