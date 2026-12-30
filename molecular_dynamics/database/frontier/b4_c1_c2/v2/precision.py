"""Post hoc finite-population variance diagnostics. No new simulation or gate changes."""

from itertools import combinations

import numpy as np
from design import RAW, read, rows, select
from score import RADIUS, RESULT, ca_index, json_fmt, load_arm, verify_raw


def alternatives(hit, keep):
    """Conditional variance over every possible lottery, independently in each bath."""
    if not ((hit == 0) | (hit == 1)).all() or not np.all(keep.sum(-1) == 1):
        raise ValueError("expected binary outcomes and one protected path per group")
    count = hit.sum(-1)
    remaining_fraction = (count - hit[keep].reshape(count.shape)) / 3
    # The protected draw is fixed. The randomly retained draw contributes 3/4.
    proposed = (3 / 4) ** 2 * remaining_fraction * (1 - remaining_fraction)
    simple = np.stack([hit[..., ij].mean(-1) for ij in combinations(range(4), 2)])
    np.testing.assert_allclose(simple.mean(0), hit.mean(-1))
    # An infeasible oracle protects the minority outcome, if any. A 2:2 group
    # necessarily leaves 1:2 or 2:1 among the three unprotected paths.
    oracle = (count == 2) / 8
    return dict(screen=proposed, uniform_pair=simple.var(0), oracle=oracle)


def diagnostics():
    z = np.load(RAW / "start.npz")["explicit"][ca_index()]
    wall = verify_raw()
    direct = load_arm("direct", z, wall)
    screen = load_arm("screen", z, wall)
    vdiff = np.argwhere(direct["vhash"] != screen["vhash"])
    mismatched = []
    for b, w, j in vdiff:
        xx = direct["x"][b, w, j]
        yy = screen["x"][b, w, j]
        mismatched.append(
            dict(
                block=int(b) + 24,
                water=int(w),
                draw=int(j),
                weight=int(screen["w"][b, w, j]),
                max_ca_nm=float(np.nanmax(np.abs(xx - yy))),
            )
        )
    direct_hit = direct["vals"][..., 9]
    screen_hit = screen["vals"][..., 9]
    keep = np.zeros_like(direct_hit, dtype=bool)
    for b, w in np.ndindex(48, 2):
        keep[b, w] = select(direct["progress"][b, w], b + 24, w) == 1
    out = dict(
        note="Post hoc conditional variance for hits at 200 fs, not measured speed.",
        velocity_mismatches=mismatched,
        selection_disagreements=int((keep != (screen["w"] == 1)).any(2).sum()),
        direct_mid_crossed=int((direct["progress"].max(-1) >= RADIUS * 0.65).sum()),
        screen_mid_crossed=int((screen["progress"].max(-1) >= RADIUS * 0.65).sum()),
        screen_kept_hits=int(screen_hit.sum()),
        direct_top_hits=int(direct_hit[keep].sum()),
        direct_remaining_hits=int(direct_hit[~keep].sum()),
        quartet_counts=np.bincount(direct_hit.sum(-1).ravel().astype(int), minlength=5).tolist(),
    )
    speed = read(RESULT / "costs.json")["ratio"]
    # Water pairs are independent sampling blocks. Conditional on a block,
    # lotteries are independent between the two baths.
    variance = direct_hit.mean((1, 2)).var(ddof=1)
    out["direct_pair_variance"] = float(variance)
    out["direct_se"] = float(np.sqrt(variance / 48))
    cases = alternatives(direct_hit, keep)
    for label, lottery in cases.items():
        extra = lottery.sum(1).mean() / 4
        out[label] = dict(
            lottery_pair_variance=float(extra),
            projected_se=float(np.sqrt((variance + extra) / 48)),
            fixed_precision_ratio=float(speed * variance / (variance + extra)),
        )
    np.testing.assert_allclose(
        cases["screen"].ravel(),
        [float(r["conditional_variance"]) for r in rows(RESULT / "diagnostic.csv")],
    )
    return out


if __name__ == "__main__":
    print(json_fmt(diagnostics()))
