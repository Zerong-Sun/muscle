"""Exercise snapshot and release validation with a small deterministic fixture."""

import csv
import json
from hashlib import sha256
from importlib import import_module
from pathlib import Path
from zipfile import ZipFile

import pytest


@pytest.fixture
def dataset(monkeypatch, tmp_path):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"))
    builder = import_module("build_dataset")
    verifier = import_module("verify_dataset")
    release = import_module("package_release")
    tables = {name: [] for name in builder.TABLES}
    splits = {}
    for i, letter in enumerate("ACD"):
        oid, cid = f"test-ob-{i}", f"test-ct-{i}"
        url = f"https://example.invalid/source-{i}"
        tables["constructs"].append({"construct_id": cid, "sequence_status": "verified_complete"})
        tables["chains"].append(
            {
                "chain_id": f"test-ch-{i}",
                "construct_id": cid,
                "sequence": letter,
                "sequence_sha256": sha256(letter.encode()).hexdigest(),
            }
        )
        tables["sources"].append({"source_id": f"s{i}", "source_urls_json": json.dumps([url])})
        tables["observations"].append(
            {
                "observation_id": oid,
                "construct_id": cid,
                "source_id": f"s{i}",
                "source_url": url,
                "exposure_id": "exposure",
                "readout_id": "readout",
                "study_id": f"study-{i}",
                "family_id": f"family-{i}",
                "parent_id": f"parent-{i}",
                "task_id": "test-outcome",
                "domain": "example",
                "unit": "percent",
                "label_kind": "point",
                "value": "42",
                "evidence_role": "direct",
                "candidate_status": "direct_full_sequence_candidate",
                "redistribution": "reviewed",
                "rights_basis": "Synthetic unit-test data",
            }
        )
        splits[oid] = {
            "observation_id": oid,
            "evidence_group": f"g{i}",
            "partition": "development",
        }
    tables["splits"] = list(splits.values())
    tables["development_folds"] = list(builder.development_folds(tables["observations"], splits))
    tables["exposures"] = [{"exposure_id": "exposure"}]
    tables["readout_protocols"] = [{"readout_id": "readout"}]
    tables["tasks"] = [{"task_id": "test-outcome", "domain": "example", "unit": "percent"}]
    tables["coverage"] = [
        {
            "task_id": "test-outcome",
            "evidence_role": "direct",
            **dict.fromkeys(("rows", "constructs", "studies", "families", "evidence_groups"), 3),
        }
    ]

    def write(scope="redistribution_reviewed"):
        base = tmp_path / "snapshot"
        base.mkdir(exist_ok=True)
        entries = {}
        for name, rows in tables.items():
            path = base / f"{name}.csv"
            columns = builder.TABLES[name].split()
            with path.open("w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=columns)
                writer.writeheader()
                writer.writerows(rows)
            entries[name] = {"rows": len(rows), "sha256": sha256(path.read_bytes()).hexdigest()}
        manifest = {
            "scope": scope,
            "partitions": {"development": 3, "blind_test": 0},
            "tables": entries,
        }
        (base / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
        return base

    return tables, write, verifier, release


@pytest.mark.parametrize("text", ("id,id\na,b\n", "id,cell\na,b,c\n", "id,cell\na\n"))
def test_csv_header_and_row_shape_validate_even_with_matching_hash(dataset, tmp_path, text):
    _, _, verifier, _ = dataset
    path = tmp_path / "bad.csv"
    data = text.encode()
    path.write_bytes(data)
    with pytest.raises(ValueError, match="CSV header|row does not match"):
        verifier.read_checked_table(path, {"rows": 1, "sha256": sha256(data).hexdigest()}, ("id",))


@pytest.mark.parametrize("label", ("NaN", "inf", "-inf"))
def test_snapshot_rejects_nonfinite_measurements(dataset, label):
    rows, write, verifier, _ = dataset
    rows["observations"][0]["value"] = label
    with pytest.raises(ValueError, match="non-finite label"):
        verifier.verify(write())


def test_snapshot_requires_a_chain_for_complete_candidate(dataset):
    rows, write, verifier, _ = dataset
    rows["chains"].pop()
    with pytest.raises(ValueError, match="eligibility"):
        verifier.verify(write())


def test_snapshot_rejects_dropped_and_invalid_folds(dataset):
    rows, write, verifier, _ = dataset
    pristine = rows["development_folds"]
    bad = [dict(row) for row in pristine]
    next(row for row in bad if row["assignment"] == "train")["assignment"] = "skip"
    rows["development_folds"] = bad
    with pytest.raises(ValueError, match="incorrect development assignment"):
        verifier.verify(write())
    rows["development_folds"] = [
        row for row in pristine if row["fold_id"] != pristine[0]["fold_id"]
    ]
    with pytest.raises(ValueError, match="Missing development holdout"):
        verifier.verify(write())


def test_release_requires_public_scope_even_if_all_rows_are_reviewed(dataset, tmp_path):
    _, write, verifier, release = dataset
    local = write(scope="local")
    assert len(verifier.verify(local)["observations"]) == 3
    with pytest.raises(ValueError, match="redistribution-reviewed snapshot"):
        release.package(local, tmp_path / "release", "0.6.2")


def test_rebuild_replaces_obsolete_optional_bundle_and_rejects_unmanaged_files(dataset, tmp_path):
    _, write, verifier, release = dataset
    snapshot = write()
    destination = tmp_path / "release"
    release.package(snapshot, destination, "0.6.2")
    files = destination / "hf-files"
    (files / "audit_bundle.zip").write_bytes(b"older optional artifact")
    release.package(snapshot, destination, "0.6.2")
    assert len(verifier.verify(files)["observations"]) == 3
    with ZipFile(destination / "alkaliprotein-v0.6.2.zip") as archive:
        assert set(archive.namelist()) == {path.name for path in files.iterdir()}
    custom = files / "manual-notes.txt"
    custom.write_text("leave me in place", encoding="utf-8")
    with pytest.raises(ValueError, match="unmanaged files"):
        release.package(snapshot, destination, "0.6.2")
    assert custom.read_text(encoding="utf-8") == "leave me in place"
