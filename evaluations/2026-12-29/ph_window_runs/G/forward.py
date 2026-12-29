"""One-step time diagnostics, same source/material/condition only."""

import argparse
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

from window import HERE, read, write


def run(registry, out):
    groups = defaultdict(list)
    for r in read(registry):
        if r["eligibility"] == "within_time_diagnostic" and r["evaluable"] == "1":
            assert r["unit"] == "mg/mL"
            groups[r["series_id"]].append(r)
    assert len(groups) == 4
    predictions = []
    for series, rows in sorted(groups.items()):
        rows.sort(key=lambda r: Decimal(r["hours"]))
        assert (
            len(
                {
                    tuple(
                        r[k]
                        for k in (
                            "study",
                            "material",
                            "ph",
                            "temperature_c",
                            "method",
                            "stage",
                            "endpoint",
                            "denominator",
                        )
                    )
                    for r in rows
                }
            )
            == 1
        )
        assert len(rows) == 3
        for last, test in zip(rows[:-1], rows[1:], strict=True):
            assert Decimal(last["hours"]) < Decimal(test["hours"])
            y = Decimal(test["value"])
            est = Decimal(last["value"])
            predictions.append(
                dict(
                    study=test["study"],
                    material=test["material"],
                    series_id=series,
                    train_id=last["record_id"],
                    test_id=test["record_id"],
                    ph=test["ph"],
                    prior_h=last["hours"],
                    test_h=test["hours"],
                    unit=test["unit"],
                    predicted=est,
                    observed=y,
                    abs_error=abs(y - est),
                )
            )
    write(out / "time_forward.csv", predictions)
    for material in ("PT", "Y59F", "all"):
        v = [r["abs_error"] for r in predictions if material == "all" or r["material"] == material]
        print(material, len(v), sum(v) / len(v), min(v), max(v))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--registry", type=Path, default=HERE.parent / "A/registry.csv")
    p.add_argument("--out", type=Path, default=HERE)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    run(args.registry, args.out)
