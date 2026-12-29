"""Optional CPU reconstruction of the nine fixed ESM-2 encodings. No labels."""

import csv
import hashlib
import json
import os
import sys
import time
from importlib.metadata import version
from pathlib import Path


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def encode(snapshot, dest):
    start = time.perf_counter()
    cpu = time.process_time()
    src = Path(__file__).resolve().parent / "inputs"
    meta = json.loads((src / "pretraining.json").read_text())
    for file, signature in meta["snapshot_sha256"].items():
        if digest(snapshot / file) != signature:
            raise ValueError(file)
    os.environ.update(HF_HUB_OFFLINE="1", TRANSFORMERS_OFFLINE="1", HF_HUB_DISABLE_TELEMETRY="1")
    import numpy as np
    import torch
    from transformers import EsmModel, EsmTokenizer

    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    tokenizer = EsmTokenizer.from_pretrained(snapshot, local_files_only=True)
    model, warnings = EsmModel.from_pretrained(
        snapshot,
        use_safetensors=True,
        local_files_only=True,
        output_loading_info=True,
        add_pooling_layer=False,
    )
    if any(warnings[k] for k in ("missing_keys", "mismatched_keys", "error_msgs")):
        raise ValueError(warnings)
    model.to("cpu").eval()
    arrays = {}
    with torch.inference_mode(), (src / "panel.csv").open() as h:
        for row in csv.DictReader(h):
            seq = row["sequence"]
            x = tokenizer(seq, return_tensors="pt")
            if tokenizer.convert_ids_to_tokens(x["input_ids"][0].tolist()) != [
                "<cls>",
                *seq,
                "<eos>",
            ]:
                raise ValueError("token mapping changed")
            arrays[row["domain"]] = model(**x).last_hidden_state[0, 1:-1].numpy().copy()
    with (dest / "esm.npz").open("xb") as h:
        np.savez_compressed(h, **arrays)
    info = dict(
        snapshot=meta["revision"],
        model="facebook/esm2_t6_8M_UR50D",
        representation="last_hidden_state[0,1:-1], float32",
        device="cpu",
        threads=1,
        sha256=digest(dest / "esm.npz"),
        wall_s=time.perf_counter() - start,
        cpu_s=time.process_time() - cpu,
        versions={
            p: version(p)
            for p in (
                "torch",
                "transformers",
                "numpy",
                "safetensors",
                "tokenizers",
                "huggingface-hub",
            )
        },
    )
    (dest / "encoding.json").write_text(json.dumps(info, indent=2) + "\n")


if __name__ == "__main__":
    encode(Path(sys.argv[1]), Path(sys.argv[2]))
