"""Offline readout with the held-replica axis defined by V11."""

import csv
import json
import sys
from pathlib import Path

import numpy as np
import pulse23 as p

sys.path.insert(0, str(p.HERE.parent / "v11"))
import collective as model  # noqa: E402
import report as scorer  # noqa: E402
from backbone18 import Chain  # noqa: E402


def axis():
    guided = {(e["i"], e["j"]) for e in json.loads((model.OUT / "edges.json").read_text())}
    pairs = np.array([pair for pair in model.contacts() if tuple(pair) not in guided])
    assert len(pairs) == 1155
    with np.load(model.REF) as f:
        train = scorer.learn_axis(f["refs"][2:], pairs)
    return pairs, train


def table(out):
    rows = list(csv.DictReader((out / "paths.csv").read_text().splitlines()))
    with np.load(out / "states.npz") as z:
        ca, starts, ends, profiles = [z[k] for k in ("ca", "starts", "ends", "profiles")]
    refs, learned = axis()
    initial = scorer.score(starts[:, ca], refs, learned)
    final = scorer.score(ends[:, ca], refs, learned)
    readout = []
    chain = Chain()
    for i, r in enumerate(rows):
        t = int(r["frame"])
        a, b = int(r["source"]), int(r["target"])
        switch = a * b == -1
        x0 = initial[t]
        x1 = final[i]
        consistent = bool((x0 >= 0.5) == (a == 1) and (x1 >= 0.5) == (b == 1))
        leg = bool(switch and (x1 >= 0.5) == (b == 1))
        valid = bool(float(r["back_nm"]) < 1e-4)
        ok = bool(chain.check(ends[i])["ok"])
        accepted = int(r["accepted"])
        prob = float(np.exp(float(r["log_alpha"])))
        readout.append(
            dict(
                frame=t,
                arm=int(r["arm"]),
                label_change=int(switch),
                score_start=x0,
                score_end=x1,
                endpoint_ok=int(leg),
                both_ok=int(consistent and switch),
                geometry_ok=int(ok),
                inverse_ok=int(valid),
                accepted=accepted,
                expected=prob,
                accepted_jump=accepted * int(switch),
                qualified=accepted * int(valid and consistent and switch and ok),
                accepted_shift_nm=accepted * np.linalg.norm(profiles[i, 0] - profiles[i, -1]),
            )
        )
    summary = []
    for arm in range(3):
        idx = [i for i, r in enumerate(readout) if r["arm"] == arm]
        vals = lambda key, idx=idx: np.array([float(rows[i][key]) for i in idx])  # noqa: E731
        data = lambda key, idx=idx: np.array([readout[i][key] for i in idx])  # noqa: E731
        summary.append(
            dict(
                arm=arm,
                n=len(idx),
                median_change=float(np.median(vals("delta_H"))),
                median_work=float(np.median(vals("switch_work"))),
                median_abs_shadow=float(np.median(abs(vals("integration_error")))),
                max_back_nm=max(vals("back_nm")),
                accepted=int(sum(data("accepted"))),
                expected=float(sum(data("expected"))),
                rms_move_nm=float(np.sqrt(np.mean(data("accepted_shift_nm") ** 2))),
                jump=int(sum(data("label_change"))),
                jump_taken=int(sum(data("accepted_jump"))),
                endpoint_ok=int(sum(data("endpoint_ok"))),
                both_ok=int(sum(data("both_ok"))),
                qualified=int(sum(data("qualified"))),
                inverse_ok=int(sum(data("inverse_ok"))),
                geometry_ok=int(sum(data("geometry_ok"))),
                forward_s=sum(vals("forward_s")),
                audit_s=sum(vals("reverse_s")),
            )
        )
    return readout, summary


def save(out):
    rows, stats = table(out)
    for filename, items in [("labels.csv", rows), ("summary.csv", stats)]:
        with (out / filename).open("x") as f:
            writer = csv.DictWriter(f, items[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(items)
    print(stats)


if __name__ == "__main__":
    save(Path(sys.argv[1]))
