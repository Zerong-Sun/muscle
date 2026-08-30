from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from muscle_p0.sources import SourceSpec, fetch_git_sources, ingest_complexa, ingest_motifbench


def test_ingest_pinned_source_formats(tmp_path: Path) -> None:
    complexa = tmp_path / "complexa"
    targets = complexa / "configs/targets"
    targets.mkdir(parents=True)
    (targets / "targets_dict.yaml").write_text(
        """
target_dict_cfg:
  01_TEST:
    source: bindcraft_targets
    target_filename: TEST
    target_input: A1-100
    hotspot_residues: [A10, A20]
    binder_length: [60, 100]
    pdb_id: 1ABC
""".strip()
        + "\n"
    )
    binder = ingest_complexa(complexa, "a" * 40)
    assert len(binder) == 1
    assert binder[0].length == 80
    assert binder[0].partner_length == 100

    motifbench = tmp_path / "motifbench"
    motifbench.mkdir()
    (motifbench / "test_cases.csv").write_text(
        "pdb_id,motif_residues,redesign_idcs,length,group\n1LDB,A186-206,,125,1\n"
    )
    motifs = ingest_motifbench(motifbench, "b" * 40)
    assert len(motifs) == 1
    assert motifs[0].motif_residues == ("A186-206",)


def test_fetch_git_source_resolves_and_reuses_exact_commit(tmp_path: Path) -> None:
    source = tmp_path / "source"
    source.mkdir()
    subprocess.run(["git", "init", "-q", str(source)], check=True)
    required = source / "fixture.txt"
    required.write_text("fixture\n")
    subprocess.run(["git", "-C", str(source), "add", "fixture.txt"], check=True)
    subprocess.run(
        [
            "git",
            "-C",
            str(source),
            "-c",
            "user.name=Fixture",
            "-c",
            "user.email=fixture@example.test",
            "commit",
            "-qm",
            "fixture",
        ],
        check=True,
    )
    revision = subprocess.run(
        ["git", "-C", str(source), "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    spec = SourceSpec(
        name="local-fixture",
        kind="git",
        uri=str(source),
        revision=revision,
        snapshot=revision,
        use="test",
        required_paths=("fixture.txt",),
    )
    cache = tmp_path / "cache"
    first = fetch_git_sources([spec], cache)
    second = fetch_git_sources([spec], cache)
    assert first == second
    assert first["local-fixture"]["revision"] == revision


def test_fetch_rejects_moving_git_revision(tmp_path: Path) -> None:
    spec = SourceSpec(
        name="bad",
        kind="git",
        uri=str(tmp_path),
        revision="main",
        snapshot="main",
        use="test",
    )
    with pytest.raises(ValueError, match="exact 40-character"):
        fetch_git_sources([spec], tmp_path / "cache")
