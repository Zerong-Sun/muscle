import csv
from pathlib import Path

import pytest
from score_audit import MODULES, NATIVE, audit, validate_panels


def fixture(model):
    return {
        "record_id": "fixture",
        "assay_context_id": "demo",
        "score_version": "example",
        "model": model,
        "model_version": "example",
        "condition_source": "unknown",
        "model_metrics": dict.fromkeys(NATIVE[model]),
        "chemistry": {k: dict(value=None, coverage=None) for k in MODULES},
    }


@pytest.mark.parametrize("model", NATIVE)
def test_annotation(model):
    r = fixture(model)
    assert audit(r)["missing_modules"] == list(MODULES)
    r["chemistry"] = {k: dict(value=0.0, coverage=0.4) for k in MODULES}
    reviewed = audit(r)
    assert not reviewed["missing_modules"]
    assert reviewed["calibrated_total"] is reviewed["alkali_retention_prediction"] is None
    assert not reviewed["verified_function"]


@pytest.mark.parametrize("val,cov", [(2, 0), (1, -0.1), (0, 1.1), (float("nan"), 0.2), (True, 0.5)])
def test_zero_coverage_or_invalid(val, cov):
    r = fixture("ProteinMPNN")
    r["chemistry"]["M1"] = dict(value=val, coverage=cov)
    with pytest.raises(ValueError):
        audit(r)


@pytest.mark.parametrize(
    "field,x",
    [
        ("model_metrics", {"score": 3}),
        ("model_version", ""),
        ("control", {}),
        ("condition_source", "fiction"),
    ],
)
def test_incompatible_fields(field, x):
    r = fixture("MaskRGNN")
    r[field] = x
    with pytest.raises(ValueError):
        audit(r)


def test_counts():
    with (Path(__file__).parents[1] / "evidence/score_comparison.csv").open() as f:
        rows = list(csv.DictReader(f))
    validate_panels(rows)
    with pytest.raises(ValueError):
        validate_panels(rows[1:])
    rows[0]["half_credit"] = "0"
    with pytest.raises(ValueError):
        validate_panels(rows)
