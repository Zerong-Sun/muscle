"""Read-only evidence checks. No model calls, sequence fields or sampling controls."""

import json
import math
from pathlib import Path

MODULES = ("M1", "M2", "M3", "M4")
NATIVE = {"ProteinMPNN": {"score", "global_score"}, "MaskRGNN": {"ppl"}}


def _number(x):
    return type(x) in (int, float) and math.isfinite(x)


def audit(record):
    """Validate one archival record. Only coverage/status are derived."""
    if not isinstance(record, dict) or set(record) != {
        "record_id",
        "assay_context_id",
        "model",
        "model_version",
        "score_version",
        "model_metrics",
        "chemistry",
        "condition_source",
    }:
        raise ValueError("Invalid report fields")
    for key in ("record_id", "assay_context_id", "model_version", "score_version"):
        if not isinstance(record[key], str) or not record[key].strip():
            raise ValueError("Missing provenance " + key)
    model = record["model"]
    if model not in NATIVE or record["condition_source"] not in ("measured", "nominal", "unknown"):
        raise ValueError("Unknown model or condition source")
    native = record["model_metrics"]
    if not isinstance(native, dict) or set(native) != NATIVE[model]:
        raise ValueError("Model-specific readouts required")
    if not all(v is None or (_number(v) and v >= 0) for v in native.values()):
        raise ValueError("Nonfinite or negative model readout")
    chemistry = record["chemistry"]
    if not isinstance(chemistry, dict) or set(chemistry) != set(MODULES):
        raise ValueError("Missing chemical records must be explicit")
    missing = []
    for name in MODULES:
        item = chemistry[name]
        if not isinstance(item, dict) or set(item) != {"value", "coverage"}:
            raise ValueError("Invalid module record")
        val, cov = item["value"], item["coverage"]
        if cov is not None and (not _number(cov) or not 0 <= cov <= 1):
            raise ValueError("Invalid coverage")
        if val is None:
            missing.append(name)
        elif not _number(val) or not cov:
            raise ValueError("Invalid or unsupported value")
    return {
        "record": record,
        "missing_modules": missing,
        "role": "retrospective_annotation",
        "alkali_retention_prediction": None,
        "calibrated_total": None,
        "verified_function": False,
    }


def validate_panels(rows):
    expected = {
        (p, scenario, method)
        for p in ("synthetic_tpr_ch1_affinity", "synthetic_three_helix_haptoglobin_affinity")
        for scenario in ("as_recorded", "nominal_ph_sensitivity")
        for method in ("max", "equal", "other_panel", "percentile", "simple_count")
    }
    for r in rows:
        key = r["panel"], r["scenario"], r["method"]
        if key not in expected:
            raise ValueError("Duplicate or unexpected panel")
        expected.remove(key)
        if not 0 <= int(r["complete"]) <= min(int(r[x]) for x in MODULES) <= int(r["n"]):
            raise ValueError("Invalid coverage counts")
        fields = ["correct", "wrong", "tied", "total", "half_credit"]
        if not r["total"]:
            if any(r[k] for k in fields) or int(r["complete"]) == int(r["n"]):
                raise ValueError("Incomplete comparison")
            continue
        c, w, t, n = (int(r[k]) for k in fields[:4])
        if (
            min(c, w, t) < 0
            or n <= 0
            or c + w + t != n
            or not math.isclose((c + 0.5 * t) / n, float(r["half_credit"]), abs_tol=1e-12)
        ):
            raise ValueError("Inconsistent concordance")
    if expected:
        raise ValueError("Missing panel")


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("record", type=Path)
    result = audit(json.loads(p.parse_args().record.read_text()))
    print(json.dumps(result, ensure_ascii=False, allow_nan=False, indent=2))
