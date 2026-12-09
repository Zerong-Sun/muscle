"""Shared request parsing for model-free and frozen-model AlkaliProtein queries."""

import math
from pathlib import Path

from build_dataset import EXPOSURE_FIELDS
from verify_dataset import require

WORK = Path(__file__).resolve().parents[2] / "outputs/alkali-mac-training"
MODELS = WORK / "ephod-training/endpoint-round-2/frozen_endpoint_models.json"
DEFAULT_BUFFER_OVERLAY = (
    WORK / "optimization-v2/threshold-audit/native-buffer-metadata/native_buffer_overlay.tsv"
)
TASK_FIELDS = ("task_id", "domain", "unit")


def text_field(case, field):
    value = case.get(field)
    require(isinstance(value, str) and value.strip(), f"{field} must be a nonempty string")
    return value


def optional_object(case, field):
    value = case.get(field)
    require(value is None or isinstance(value, dict), f"{field} must be an object")
    return value or {}


def finite_number(value, field):
    require(not isinstance(value, bool), f"{field} must be numeric")
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{field} must be numeric") from exc
    require(math.isfinite(number), f"{field} must be finite")
    return number


def optional_bound(value, unbounded):
    """Return one side of a censored interval. Numeric zero is a real bound."""
    if value is None or value == "":
        return unbounded
    return float(value)


def label_interval(row):
    kind = row["label_kind"]
    if kind == "point":
        lower = upper = float(row["value"])
    else:
        lower = optional_bound(row["lower"], -math.inf)
        upper = optional_bound(row["upper"], math.inf)
    require(
        kind in {"point", "interval", "left_censored", "right_censored"} and lower <= upper,
        f"Invalid bound for {row['observation_id']}",
    )
    return lower, upper


def parse_exposure(case):
    exposure = optional_object(case, "exposure")
    details = optional_object(case, "exposure_metadata")
    scalars = {}
    for field in EXPOSURE_FIELDS:
        explicit = case.get(f"exposure_{field}")
        nested = exposure.get(field)
        require(
            explicit is None or nested is None or explicit == nested,
            f"Conflicting exposure values for {field}",
        )
        if explicit is not None or nested is not None:
            scalars[f"exposure_{field}"] = explicit if explicit is not None else nested
    nested_details = {key: value for key, value in exposure.items() if key not in EXPOSURE_FIELDS}
    require(
        all(key not in details or details[key] == value for key, value in nested_details.items()),
        "Conflicting exposure metadata",
    )
    return scalars, {**nested_details, **details}
