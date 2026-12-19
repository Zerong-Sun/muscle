"""Small retrospective transfer check on the two co-reported SPR panels. No wet design."""

import csv
import json
from pathlib import Path

import numpy as np

from properties.multienvironment import auxiliary, ridge

SRC = Path("properties/sources")
CLOCK = ["7 d", "1 M", "2 M"]


def data():
    panels = csv.DictReader((SRC / "v6_chemistry/panels.tsv").open(), delimiter="\t")
    sec = {
        (r["material"], r["arm"]): r
        for r in csv.DictReader((SRC / "v6_literature/sec.csv").open())
        if r["pmcid"] == "PMC3260267"
    }
    rows = []
    for r in panels:
        if r["pmcid"] != "PMC3260267" or r["role"] != "treated":
            continue
        assert r["quality"] == "reported" and r["ph"] == "6"
        material, arm = r["material"], r["arm"]
        assay = sec[material, arm]
        assert assay["sec_relation"] == "="
        chemical = json.loads(r["chemistry_json"])
        # Do not sum sites. Keep assay-specific chemical fractions in their own denominator.
        assert all(c["unit"] == "%" and c["relation"] == "=" for c in chemical)
        clock = CLOCK.index(arm.split("/")[0])
        rows.append(
            (
                material,
                arm,
                [float(r["temperature_c"]), int(clock == 1), int(clock == 2)],
                float(assay["binding_pct"]),
                max(c["magnitude"] for c in chemical),
                float(assay["sec_monomer_pct"]),
            )
        )
    rows.sort()
    assert len(rows) == 10 and [r[1] for r in rows[:5]] == [r[1] for r in rows[5:]]
    return rows


def predict(x, y, chemistry, sec, train, test):
    blocks = np.arange(len(y))
    targets = np.column_stack((chemistry, sec, y))
    return {
        "copy_matched_condition": y[train],
        "mean": np.repeat(y[train].mean(), test.sum()),
        "conditions": ridge(x[train], y[train], x[test]),
        "aux_chemistry": auxiliary(x, targets, train, test, blocks, [0]),
        "aux_sec": auxiliary(x, targets, train, test, blocks, [1]),
        "aux_both": auxiliary(x, targets, train, test, blocks, [0, 1]),
        "aux_binding_control": auxiliary(x, targets, train, test, blocks, [2]),
    }


def run():
    rows = data()
    material, arms, x, y, chemistry, sec = map(np.array, zip(*rows, strict=True))
    out = []
    for group in sorted(set(material)):
        test = material == group
        train = ~test
        assert train.sum() == test.sum() == 5 and (arms[test] == arms[train]).all()
        estimates = predict(x, y, chemistry, sec, train, test)
        # Sentinel test: replacing every held-out laboratory reading leaves predictions unchanged.
        shifted = predict(x, *[np.where(test, -9999, a) for a in (y, chemistry, sec)], train, test)
        for model, values in estimates.items():
            np.testing.assert_allclose(values, shifted[model], rtol=0, atol=0)
            for arm, actual, pred in zip(arms[test], y[test], values, strict=True):
                out.append(
                    dict(
                        pmcid="PMC3260267",
                        heldout_material=str(group),
                        arm=str(arm),
                        model=model,
                        target_pct=actual,
                        prediction_pct=round(pred, 8),
                        error_pp=round(abs(actual - pred), 8),
                    )
                )
    return out


if __name__ == "__main__":
    records = run()
    with Path(__file__).with_name("transfer.csv").open("w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    for m in sorted({r["model"] for r in records}):
        print(
            m,
            *(
                round(
                    np.mean(
                        [
                            r["error_pp"]
                            for r in records
                            if r["model"] == m and (not group or r["heldout_material"] == group)
                        ]
                    ),
                    3,
                )
                for group in ("HER2", "Mab1", "")
            ),
        )
