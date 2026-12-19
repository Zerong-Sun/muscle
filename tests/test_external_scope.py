"""Test external archive identity, grouping and retrospective constant bounds."""

import csv
import json
from hashlib import sha256
from importlib import import_module
from io import StringIO
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = (
    ROOT
    / "outputs/alkaliprotein/aggregation-review-2026-12-13"
    / "hf-reference/external_validation/2026-12-09"
)


@pytest.fixture
def audit(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("audit_external_scope")


def _text(rows):
    stream = StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


@pytest.fixture
def rows(audit):
    token = "<opaque-test-token>"
    template = dict.fromkeys(audit.EXPOSURE, "fixed") | {
        "cohort": "retrospective_external_measurement",
        "source_id": "test-source",
        "study_group": "test-study",
        "construct": "test-material",
        "sequence": token,
        "sequence_sha256": sha256(token.encode()).hexdigest(),
        "length_aa": str(len(token)),
        "domain": "functional",
        "endpoint": "Residual enzyme activity",
        "model_task": audit.ENZYME,
        "unit": "%",
        "reading_unit": "%",
        "assay": "test assay",
        "denominator": "test baseline",
        "value": "10",
        "reading_min": "9",
        "reading_max": "11",
    }
    return [
        dict(template, observation_id=f"id{i}", condition_group=f"group{i}", duration_h=str(i))
        for i in range(7)
    ]


def test_archive_integrity(audit, tmp_path, monkeypatch):
    checksums = []
    for name in ("README_zh.md", audit.MAIN, audit.FROZEN):
        (tmp_path / name).write_bytes(name.encode())
        checksums.append(f"{sha256(name.encode()).hexdigest()}  {name}")
    manifest = "\n".join(checksums).encode()
    (tmp_path / "checksums.sha256").write_bytes(manifest)
    with pytest.raises(ValueError, match="manifest"):
        audit._read_inputs(tmp_path)
    monkeypatch.setattr(audit, "MANIFEST_SHA256", sha256(manifest).hexdigest())
    assert len(audit._read_inputs(tmp_path)) == 3
    (tmp_path / audit.FROZEN).write_bytes(b"changed")
    with pytest.raises(ValueError, match="Checksum"):
        audit._read_inputs(tmp_path)


def test_identity_and_subset(audit, rows):
    with pytest.raises(ValueError, match="duplicate observation"):
        audit._table(_text(rows * 2))
    with pytest.raises(ValueError, match="Chain identity"):
        audit._table(_text([dict(rows[0], sequence_sha256="unrelated")]))
    main = audit._table(_text(rows))
    for subset in (rows[1:], [dict(rows[0], value="9"), *rows[1:]]):
        with pytest.raises(ValueError, match="complete matching subset"):
            audit._frozen_summary(main, audit._table(_text(subset)))


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"formulation": "different"}, "vary"),
        ({"denominator": "other"}, "vary"),
        ({"unit": "fold"}, "units"),
        ({"duration_h": "1.0"}, "distinct"),
        ({"reading_max": "8"}, "interval"),
        ({"value": "nan"}, "interval"),
        ({"reading_min": "-inf"}, "interval"),
    ],
)
def test_fixed_input_assumptions(audit, rows, change, message):
    rows[0].update(change)
    main = audit._table(_text(rows))
    with pytest.raises(ValueError, match=message):
        audit._frozen_summary(main, main)


def test_interval_floor_uses_all_endpoints(audit):
    assert audit._constant_floor([(0, 100), (0, 2), (70, 90)]) == (36, 68 / 3, [2, 70])
    # The median of individual interval midpoints (40) is outside the optimal range.
    assert audit._constant_floor([(0, 100), (1, 2), (0, 80)]) == (1.5, 0, [1, 2])
    assert audit._constant_floor([(3, 3), (4, 4), (10, 10)]) == (4, 7 / 3, [4, 4])


def test_coverage_respects_duration_and_assay(audit, rows, monkeypatch):
    other = [
        dict(
            rows[0],
            observation_id=f"other{i}",
            domain="physical",
            model_task="other",
            endpoint="other",
            duration_h="20",
            condition_group="same",
        )
        for i in range(57)
    ]
    other[0].update(domain="chemical")
    other[1].update(domain="functional", duration_h="21", assay="BLI binding response")
    other[2].update(domain="functional", study_group="another", assay="capacity")
    inputs = {audit.MAIN: _text(rows + other), audit.FROZEN: _text(rows)}
    monkeypatch.setattr(audit, "_read_inputs", lambda _: inputs)
    result = audit.run_audit(ARCHIVE)
    assert result["matched_groups"] == 10
    assert result["physical_chemical_groups"] == result["bli_rows"] == 1
    assert result["all_three_domain_groups"] == result["physical_functional_groups"] == 0
    assert "<opaque-test-token>" not in json.dumps(result)
    assert "test-material" not in json.dumps(result)
    inputs[audit.MAIN] = _text(rows + other[:-1])
    with pytest.raises(ValueError, match="coverage"):
        audit.run_audit(ARCHIVE)


@pytest.mark.skipif(not ARCHIVE.is_dir(), reason="Local external archive unavailable")
def test_local_snapshot(audit):
    result = audit.run_audit(ARCHIVE)
    assert (result["rows"], result["studies"], result["sequences"]) == (64, 10, 7)
    assert result["domain_rows"] == {"physical": 18, "chemical": 33, "functional": 13}
    assert result["matched_groups"] == 53
    assert result["physical_chemical_groups"] == 5
    assert result["physical_functional_groups"] == result["chemical_functional_groups"] == 0
    assert (
        result["all_three_domain_groups"] == result["prospective_rows"] == result["bli_rows"] == 0
    )
    frozen = result["frozen_enzyme"]
    assert frozen["rows"] == frozen["distinct_times"] == 7
    assert frozen["studies"] == frozen["sequences"] == 1
    assert frozen["point_constant_pct"] == 57
    assert frozen["interval_optima_pct"] == [55, 59]
    assert frozen["point_mae_floor_pp"] == pytest.approx(123 / 7)
    assert frozen["interval_mae_floor_pp"] == pytest.approx(111 / 7)
