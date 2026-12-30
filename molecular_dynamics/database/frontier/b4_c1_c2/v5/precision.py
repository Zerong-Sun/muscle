"""Post hoc sampling variance of the 200 fs hit, for the fixed direct quartets."""

import json
from itertools import combinations

import audit
import numpy as np


def diagnose():
    exp = audit.exp
    v2 = audit.metrics(exp.OUT)
    ref = np.load(exp.RAW / "start.npz")["explicit"][v2.ca_index()]
    d = v2.load_arm("direct", ref, exp.rows(exp.OUT / "wall.csv"))
    h = d["vals"][..., 9]
    assert not d["vals"][..., 3].any()
    order = np.argsort(-d["progress"][..., 3], axis=-1, kind="stable")
    ranked = np.take_along_axis(h, order, axis=-1)
    picks = np.stack([ranked[..., [i, j]].mean(-1) for i in (0, 1) for j in (2, 3)])
    uniform = np.stack([h[..., ij].mean(-1) for ij in combinations(range(4), 2)])
    np.testing.assert_allclose(picks.mean(0), h.mean(-1))
    speed = exp.read(audit.RESULT / "costs.json")["ratio"]
    variance = h.mean((1, 2)).var(ddof=1)
    info = dict(
        top_hits=int(ranked[..., :2].sum()),
        other_hits=int(ranked[..., 2:].sum()),
        pair_variance=float(variance),
        direct_se=float(np.sqrt(variance / 48)),
    )
    for name, values in (("screen", picks), ("uniform", uniform)):
        extra = values.var(0).sum(1).mean() / 4
        info[name] = dict(
            extra_pair_variance=float(extra),
            se=float(np.sqrt((variance + extra) / 48)),
            projected_fixed_precision_ratio=float(speed * variance / (variance + extra)),
        )
    return info


if __name__ == "__main__":
    print(json.dumps(diagnose(), indent=2))
