"""Acceptance checks against the archived releases and their published summaries."""

import subprocess
import sys

import numpy as np
import pytest
from c3_dose import ROOT
from c3_evidence import build
from c3_shared import ARCHIVE, HERE, read, rows, sha, verify_files
from c3_summary import summarize
from simulator import load_release, simulate


@pytest.mark.parametrize("folder", [ARCHIVE, ROOT])
def test_published_ages_match_permission_masks(folder):
    doc = load_release(folder)
    counter = 0
    for group, system in doc["systems"].items():
        for i, trial in enumerate(system["trials"]):
            allowed = {tuple(pair) for pair in trial["residual"]}
            for k, entry in enumerate(system["contexts"]):
                for age in doc["ages"]:
                    ans = simulate(doc, group, i, entry, age)
                    assert ans["source"]["entry_index"] == k
                    assert ans["valid_physical_time"] is False
                    if age == 0:
                        assert ans["mode"] == trial["mode"]
                    elif (age, k) in allowed:
                        assert ans["mode"] == "joint"
                        assert ans["events"][0]["age"] == age
                        counter += 1
                    else:
                        assert ans["mode"] == "abstain" and ans["waiting_time"] is None
    assert counter == sum(int(r["released_residual"]) for r in rows(folder / "decisions.csv"))


def test_commitment_and_tamper_rejection(tmp_path):
    for f in ("kernel.json", "manifest.json", "freeze.json", "calibration.json", "test.json"):
        (tmp_path / f).write_bytes((ARCHIVE / f).read_bytes())
    assert load_release(tmp_path)["systems"]
    (tmp_path / "calibration.json").write_text("{}")
    with pytest.raises(ValueError, match="review"):
        load_release(tmp_path)
    (tmp_path / "kernel.json").write_text("{}")
    with pytest.raises(ValueError, match="checksum"):
        load_release(tmp_path)


def test_blind_comparisons_and_training_isolation():
    for root in (ARCHIVE, ROOT):
        tasks = read(root / "tasks.json")
        assert all(set(r) == {"n", "seed", "sha256"} for r in tasks.values())
        for key in tasks:
            file = root / "train" / (key + ".npz")
            with np.load(file) as data:
                assert set(data.files) == {"duration", "dest", "known"}
                assert (data["duration"] <= 10).all()
                assert ((~data["known"]).sum(1) == 128).all()
    both = read(ARCHIVE / "kernel.json")["systems"]
    for good, bad in zip(
        both["double/full"]["trials"], both["outside/full"]["trials"], strict=True
    ):
        assert good["id"] == bad["id"] and good["sha256"] == bad["sha256"]
        assert good["mode"] == "joint" and bad["mode"] == "exit_only"
        assert "rates" not in bad and "cuts" not in bad
    for base in ("memory_strong", "triple_strong"):
        for version in ("n2", "shuffle", "frame0.5"):
            g = both[base + "/" + version]
            assert all(t["mode"] == "abstain" for t in g["trials"])


def test_reproduce_descriptive_outputs(tmp_path):
    summarize(tmp_path / "audit-003")
    build(tmp_path / "evidence-003")
    for f in tmp_path.rglob("*"):
        if f.is_file() and f.name != "costs.csv":
            assert sha(f) == sha(ARCHIVE.parent / f.relative_to(tmp_path)), f
    h = ARCHIVE.parent / "handoff-003"
    audit = read(h / "handoff.json")
    assert audit["valid_physical_time"] is False
    verify_files(HERE.parents[1], audit["source_sha256"])
    verify_files(h, audit["output_sha256"])


@pytest.mark.parametrize(
    ("panel", "group", "age", "mode"),
    [
        ("dose", "memory_weak/n6144", "1", "joint"),
        ("main", "memory_weak/n1536", "0", "exit_only"),
        ("main", "memory_strong/n2", "0", "abstain"),
        ("main", "memory_weak/n6144", "0", "abstain"),
    ],
)
def test_readme_commands(panel, group, age, mode):
    import json

    args = [
        sys.executable,
        "-B",
        HERE / "simulator.py",
        group,
        "0",
        "0",
        "1",
        "-1",
        "0",
        "--age",
        age,
        "--panel",
        panel,
    ]
    result = json.loads(subprocess.check_output(args, text=True))
    assert result["mode"] == mode and not result["valid_physical_time"]


def test_new_b1_release_has_no_authorized_time():
    """The later B1-v2 release overlaps the first intake. Don't add denominators."""
    current = HERE.parents[1] / "b1/v2/results/2026-12-29/B1-v2"
    review = read(current / "audit.json")
    assert review["role"] == "no_physical_labels"
    seen = set()
    for name, n in [("summary.csv", 45), ("local.csv", 36)]:
        assert sha(current / name) == review["outputs"][name]
        records = rows(current / name)
        assert len(records) == n and all(r["decision"] == "continuous_only" for r in records)
        seen.update(r["case"] for r in records)
    assert len(seen) == 81
