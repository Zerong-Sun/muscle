"""Local, identifier-only audit. No model invocation or measurement retrieval."""

import argparse
import hashlib
import json
import re
from pathlib import Path

import duckdb
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
DB = ROOT / "outputs/properties/v8/local/properties.duckdb"
COHORT = ROOT / "evaluations/2026-12-18/models_v6/results.json"
WEIGHTS = "e35647818e0e064351d4531ed480d225a002567b4b2b93ad3a9246d753150fc0"
REVISION = "6fbf070e65b0b7291e7bbcd451118c216cff79d8"
MODEL = "biohub/esm2_t12_35M_UR50D"
POOLING = "last_hidden_state_mean_non_special_residues"


def audit():
    # Use only previous development keys. No label, raw sequence, mutation or held-set read.
    with duckdb.connect(str(DB), read_only=True) as db:
        matches = db.sql("select child_hash,parent_hash,pmid from v6_development_tm").fetchall()
    variants, parents, studies = (set(col) for col in zip(*matches, strict=True))
    cohort = json.loads(COHORT.read_text())["cohorts"]["screened_s2"]
    assert len(matches) == cohort["training_rows"] == 240
    assert len(variants) == 72
    assert len(parents) == cohort["groups"] == 9
    assert len(studies) == cohort["sources"] == 17
    assert sum(cohort["group_size"].values()) == cohort["n"] == 857
    inventory = []
    keys = set()
    for meta in sorted((ROOT / "outputs").rglob("*.npz.json")):
        config = json.loads(meta.read_text())
        if config.get("weights_sha256") != WEIGHTS:
            continue
        assert config["repo_id"] == MODEL and config["revision"] == REVISION
        assert config["pooling"] == POOLING
        path = meta.with_suffix("")
        with path.open("rb") as fp:
            sha = hashlib.file_digest(fp, "sha256").hexdigest()
        if sha != config.get("npz_sha256"):
            raise ValueError("Cache checksum mismatch")
        with np.load(path, allow_pickle=False) as archive:
            ids = archive["sequence_sha256"].tolist()
        assert config["shape"] == [len(ids), 480]
        assert all(re.fullmatch("[0-9a-f]{64}", item) for item in ids)
        inventory.append((sha, len(ids)))
        keys.update(ids)
    if not inventory:
        raise ValueError("No matching caches available")
    return dict(
        model=MODEL,
        revision=REVISION,
        weights_sha256=WEIGHTS,
        pooling=POOLING,
        source="v6_development_tm",
        cohort="screened_s2",
        articles=len(studies),
        development_rows=len(matches),
        comparisons=cohort["n"],
        n_variants=len(variants),
        n_parents=len(parents),
        n_files=len(inventory),
        n_unique_files=len(set(inventory)),
        n_cache_rows=sum(n for _, n in inventory),
        n_distinct_cache_keys=len(keys),
        inventory_sha256=hashlib.sha256(json.dumps(sorted(inventory)).encode()).hexdigest(),
        n_matched_variants=len(keys & variants),
        n_matched_parents=len(keys & parents),
        inference_performed=False,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    data = audit()
    result = json.dumps(data, indent=2) + "\n"
    target = HERE / "coverage.json"
    if parser.parse_args().write:
        with target.open("x") as f:
            f.write(result)
    if result != target.read_text():
        raise ValueError("Audit inputs changed. Archive a new batch instead of overwriting.")
    print(result)
