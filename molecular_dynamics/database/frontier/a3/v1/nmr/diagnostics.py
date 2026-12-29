"""Post-score sensitivity and falsification checks. Never alter the frozen predictions."""

import csv
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

from . import freeze, score


def corners(area, free, guided, radius):
    """Exact worst choices among the 2^5 sign patterns per reporter, not an error model."""
    patterns = np.array(list(itertools.product([-radius, radius], repeat=5)))
    shifted = area[None, :, :] + patterns[:, :, None]
    observed = shifted / shifted.mean(axis=1, keepdims=True)

    def mae(pred):
        return np.abs(observed - score.profile(pred)[None, :, None]).mean(axis=1)

    difference = mae(guided) - mae(free)
    return [
        dict(
            pixel_radius=radius,
            reporter=label,
            min_corner_change=round(float(difference[:, j].min()), 12),
            max_corner_change=round(float(difference[:, j].max()), 12),
            max_change_offsets=" ".join(map(str, patterns[difference[:, j].argmax()])),
        )
        for j, label in enumerate(score.LABELS)
    ]


def witness(area, lo, hi):
    # (area_i - r) / (area_k + r) <= hi_i / lo_k for every temperature pair.
    ratio = hi[:, None, None] / lo[None, :, None]
    minimum = (area[:, None, :] - ratio * area[None, :, :]) / (1 + ratio)
    i, k, j = np.unravel_index(minimum.argmax(), minimum.shape)
    return dict(
        high_K=freeze.TEMPS[i],
        low_K=freeze.TEMPS[k],
        reporter=score.LABELS[j],
        high_px=float(area[i, j]),
        low_px=float(area[k, j]),
        ratio_cap=round(float(ratio[i, k, 0]), 12),
        necessary_radius=round(max(float(minimum.max()), 0.0), 10),
    )


def diagnose(path):
    threshold = score.verify(path)
    lock = json.loads((path / "lock.json").read_text())
    chosen = lock["largest_predicted_separation_K"]
    saved = freeze.read(path / "predictions.csv")
    area = np.array(
        [[263 - float(r[j + "_y"]) for j in score.LABELS] for r in freeze.read(score.PEAKS)]
    )
    free, guided = (np.array([float(r[a]) for r in saved]) for a in ("free", "guided"))
    stress = [r for radius in (1, 2) for r in corners(area, free, guided, radius)]
    # Keep the published spread unchanged for scoring. Alternative widths are diagnostics.
    train = freeze.read(freeze.HSQC)
    dg = np.array([float(r["dG_kcal_per_mol"]) for r in train])
    spread = np.array([float(r["spread_kcal_per_mol"]) for r in train])
    intervals, tests = [], []
    for factor in (0.5, 1, 2):
        lo, hi = (
            1 / (1 + np.exp(-(dg + s * factor * spread) / (freeze.R * np.array(freeze.TEMPS))))
            for s in (-1, 1)
        )
        w = witness(area, lo, hi)
        _, exact = score.diagnostic(lo, hi, area)
        tests.append(
            dict(
                spread_factor=factor,
                **w,
                joint_required_px=round(float(exact), 10),
                free_in_band=int(((free >= lo) & (free <= hi)).sum()),
            )
        )
        if factor == 1 and abs(exact - threshold) > 1e-9:
            raise ValueError("Reconstructed bands disagree")
        # Find the next whole-pixel feasible setting only as a counterfactual relaxation.
        relaxed = int(np.ceil(exact))
        low, high = score.compatible(lo, hi, area, relaxed)
        for k, temp in enumerate(freeze.TEMPS):
            intervals.append(
                dict(
                    spread_factor=factor,
                    K=temp,
                    hsqc_unfolded_min=round(float(1 - hi[k]), 12),
                    hsqc_unfolded_max=round(float(1 - lo[k]), 12),
                    relaxed_px=relaxed,
                    relaxed_unfolded_min=round(float(1 - high[k]), 12),
                    relaxed_unfolded_max=round(float(1 - low[k]), 12),
                )
            )
    with (path / "summary.csv").open() as handle:
        nominal = {r["arm"]: r for r in csv.DictReader(handle) if r["scale"] == "constant"}

    def delta(key):
        return round(float(nominal["guided"][key]) - float(nominal["free"][key]), 12)

    adverse = delta("hsqc_mae") < 0 and delta("at_chosen_K_mae") > 0
    corner = sum(r["max_corner_change"] for r in stress if r["pixel_radius"] == 1) / 4
    decision = dict(
        chosen_K=chosen,
        guided_minus_free_at_chosen_K=delta("at_chosen_K_mae"),
        chosen_worse_despite_fit_gain=adverse,
        worst_1px_corner_change=round(corner, 12),
        incompatible_at_2px=threshold > 2,
        decision="stop" if adverse or corner > 0 or threshold > 2 else "review",
        valid_population=False,
        valid_time=False,
    )
    return {"corners.csv": stress, "witness.csv": tests, "intervals.csv": intervals}, decision


def run(path, verify=False):
    start, cpu = time.perf_counter(), time.process_time()
    files, result = diagnose(path)
    report = path / "decision.json"
    for name, records in files.items():
        if verify:
            with (path / name).open() as handle:
                for saved, row in zip(csv.DictReader(handle), records, strict=True):
                    if saved != {k: str(v) for k, v in row.items()}:
                        raise ValueError("Changed diagnostics")
        else:
            freeze.write(path / name, records)
    result.update(
        code=freeze.digest(Path(__file__)),
        audit=freeze.digest(path / "audit.json"),
        outputs={name: freeze.digest(path / name) for name in files},
    )
    if verify:
        saved = json.loads(report.read_text())
        for k in ("wall_seconds", "cpu_seconds"):
            saved.pop(k)
        if saved != result:
            raise ValueError("Changed decision")
    else:
        result.update(
            wall_seconds=time.perf_counter() - start, cpu_seconds=time.process_time() - cpu
        )
        freeze.dump(report, result)
    return result["decision"]


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in {"run", "verify"}:
        raise SystemExit("Use run DIRECTORY or verify DIRECTORY")
    print(run(Path(sys.argv[2]), verify=sys.argv[1] == "verify"))
