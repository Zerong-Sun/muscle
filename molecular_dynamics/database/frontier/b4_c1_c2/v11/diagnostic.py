"""Post hoc whole-contact score sensitivity and thermal history. No changes to gates."""

# ruff: noqa: E402
from time import perf_counter

START = perf_counter()

import numpy as np
import report as r

v = r.v
model = r.model


def diagnose():
    summary = v.read(r.RESULT / "summary.json")
    held = np.load(model.REF)["refs"][2:]
    pairs = model.contacts()
    holdout_scores = []
    qualified = []
    records = []
    files = [model.OUT / f"generate-{b}.npz" for b in range(4)]
    paths = np.stack([np.load(f)["paths"] for f in files]).astype(float)
    temps = np.stack([np.load(f)["thermo"] for f in files])[..., 1]
    opened = model.states(paths) == 1
    slots = [row for row in r.ev.read_rows(r.RESULT / "slots.csv") if row["arm"] == "generate"]
    for i in range(3):
        axis = r.learn_axis(np.delete(held, i, axis=0), pairs)
        state = model.states(held[i])
        scores = r.score(held[i], pairs, axis)
        holdout_scores.append([float(scores[state == k].mean()) for k in (-1, 1)])
        test = r.score(paths, pairs, axis).reshape(16, 2, -1)
        qualified.append(
            sum(r.gate(row["final3"] == "True", sc) for row, sc in zip(slots, test, strict=True))
        )
    for k in range(4):
        selected = [row for row in slots if int(row["slot"]) == k]
        records.append(
            dict(
                scale=model.SCALES[k],
                paired_local=sum(s["final3"] == "True" for s in selected),
                paired_overall=sum(s["pass_1185"] == "True" for s in selected),
                paired_excluding_guides=sum(s["pass_1155"] == "True" for s in selected),
                start_open=int(opened[:, k, :, 0].sum()),
                end_open=int(opened[:, k, :, -1].sum()),
                initial_mean_K=float(temps[:, k, :, 0].mean()),
                terminal_mean_K=float(temps[:, k, :, -1].mean()),
            )
        )
    assert (
        sum(item["paired_overall"] for item in records)
        == summary["generate"]["overall"]["qualified"]
    )
    return dict(
        leave_one_out_closed_open=holdout_scores, overall_by_omission=qualified, by_scale=records
    )


if __name__ == "__main__":
    result = diagnose()
    result["diagnostic_s"] = perf_counter() - START
    v.save(model.HERE / "diagnostic.json", result)
