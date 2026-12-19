"""Aggregate checks for archived data. No archived files required."""

import csv
from importlib import import_module
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest


@pytest.fixture
def audit(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"))
    return import_module("audit_legacy_evidence")


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def test_legacy_audit_counts_and_weights(tmp_path, audit):
    training, observations, predictions = [], [], []
    for i, (chain, fold, error) in enumerate([("a", 1, 0), ("a", 1, 4), ("b", 1, 8), ("c", 2, 9)]):
        key = str(i)
        training.append(
            dict(
                measurement_id=key,
                scaffold_family="Protein A",
                source_family="s",
                endpoint="column_dbc10",
                label_type="retention_pct",
                label_value=40.0,
                sequence_sha256=chain,
            )
        )
        observations.append(
            dict(
                local_id=key,
                study_id="s",
                task_id="column_dbc10",
                value="40",
                parent_id="",
                unit="percent",
            )
        )
        predictions.append(
            dict(
                protocol="protein_a_dbc_leave_vendor_out",
                method="archived",
                measurement_id=key,
                fold=fold,
                sequence_sha256=chain,
                observed_pct=40,
                predicted_pct=40 + error,
            )
        )
    training.append(dict(training[0], measurement_id="other", endpoint="spr_binding_response"))
    observations.append(dict(observations[0], local_id="other", task_id="spr_binding_response"))
    path = tmp_path / audit.TRAINING
    path.parent.mkdir(parents=True)
    pq.write_table(pa.Table.from_pylist(training), path)
    write_csv(tmp_path / audit.OBSERVATIONS, observations)
    for path in audit.ARCHIVES.values():
        write_csv(tmp_path / path, predictions)

    report = audit.run_audit(tmp_path)
    assert report["identical_links"] == 5
    assert report["additional_observations"] == 0
    assert report["protein_a_dbc_spr_shared_chains"] == 1
    assert report["protein_a_verified_native_engineered_pairs"] == 0
    assert report["panels"]["protein_a_dbc"]["unique_chains"] == 3
    metric = report["predictions"]["v05"]["protein_a_dbc_leave_vendor_out"]["archived"]
    assert metric == {"rows": 4, "folds": 2, "mae_pp": 7, "worst_fold_mae_pp": 9}
    predictions[-1]["fold"] = 1
    write_csv(tmp_path / audit.ARCHIVES["v05"], predictions)
    with pytest.raises(ValueError, match="test fold"):
        audit.run_audit(tmp_path)


def test_links_must_be_unambiguous_and_unchanged(audit):
    old = dict(
        measurement_id="x",
        source_family="s",
        endpoint="e",
        label_value=1,
        label_type="retention_pct",
    )
    current = dict(local_id="x", study_id="s", task_id="e", value="1", unit="percent")
    for rows in (
        [],
        [current, current],
        [dict(current, value="2")],
        [dict(current, task_id="f")],
        [dict(current, unit="fraction")],
    ):
        with pytest.raises(ValueError):
            audit.reconcile([old], rows)
    with pytest.raises(ValueError):
        audit.reconcile([old, old], [current])


def test_reject_invalid_fold_evidence(audit):
    old = dict(sequence_sha256="a", label_value=3)
    panel = {"ch1_bli": {"one": old, "two": old}}
    one = dict(
        measurement_id="one",
        sequence_sha256="a",
        method="m",
        observed_pct=3,
        predicted_pct=4,
        fold="1",
        protocol="bli_ch1_grouped",
    )
    two = dict(one, measurement_id="two")
    for changed in (
        dict(two, fold="2"),
        dict(two, observed_pct=1),
        dict(two, predicted_pct="nan"),
        one,
    ):
        with pytest.raises(ValueError):
            audit.recheck_predictions([one, changed], panel)
    with pytest.raises(ValueError, match="Incomplete"):
        audit.recheck_predictions([one], panel)
