"""Post-release diagnostics only. Follow proposal rank and matched-radius frame attrition."""

from audit import (
    BLIND,
    HERE,
    RESULT,
    B,
    Geometry,
    metrics,
    squared_errors,
    table,
    write,
    change,
    decode,
)
from pathlib import Path
import sys
import numpy as np
from policy import select
from clasp.generator import proposals


def ranks():
    a = np.load(B / "v10/exam/public/z07.npy")
    b = np.load(B / "v10/exam/sealed/z07.npy")
    g = Geometry(a)
    path = RESULT / "transfer-clasp/clasp"
    job = [r for r in table(path / "rounds.csv") if r["run"] == "z07_31901_direct"]
    _, _, _, stored, chosen, _ = decode(path, B / "v10/exam/public", job)
    x = proposals(g, np.random.default_rng([31901, 0]))
    assert np.array_equal(x.astype("f4"), stored)
    picked, features = select(g, x)
    assert picked == chosen.tolist()
    hit = metrics(a, b, x)[0]
    valid = np.flatnonzero(
        (features[:, 0] > 0) & (features[:, 1] >= 0.70) & (features[:, 3] <= 0.60)
    )
    flat = x[valid, 3:-3].reshape(len(valid), -1)
    gram = flat @ flat.T
    d = np.diag(gram)[:, None] + np.diag(gram) - 2 * gram
    best = np.full(len(valid), np.inf)
    which = []
    for i, c in enumerate(picked):
        score = -np.minimum(best, d).mean(axis=1) if i < 6 else best.copy()
        score[which] = -np.inf
        idx = score.argmax()
        assert valid[idx] == c
        for id in np.flatnonzero(hit[valid]):
            yield dict(
                case="z07",
                seed=31901,
                slot=i + 1,
                mode="representative" if i < 6 else "farthest",
                valid=len(valid),
                chosen=c,
                hit=valid[id],
                rank=1 + int((score > score[id]).sum()),
                gap=score[idx] - score[id],
            )
        which.append(idx)
        best = np.minimum(best, d[idx])


def nearby():
    path = BLIND / "clasp"
    panel = HERE / "exam"
    rounds = table(path / "rounds.csv")
    for t in table(path / "scores/discoveries.csv"):
        if t["kind"] != "positive":
            continue
        case = t["case"]
        b = np.load(panel / "sealed" / (case + ".npy"))
        a, frames, nodes, pool, _, _ = decode(
            path, panel / "public", [r for r in rounds if r["run"] == t["run"]]
        )
        order = np.flatnonzero(np.arange(32) % 8 < 4)
        x = frames[order].reshape(-1, *a.shape)
        hit, rb, ra = metrics(a, b, x)
        near = np.flatnonzero(rb <= 0.14)
        if not len(near):
            continue
        g = Geometry(a)
        active = squared_errors(a[None], b)[0] >= 0.15**2
        local = np.sqrt(
            squared_errors(x[near], b)[:, active].mean(1)
            / squared_errors(a[None], b)[0, active].mean()
        )
        common = change(g, x[near]) & change(g, b)
        for i, j in enumerate(near):
            k = order[j // 5]
            yield dict(
                case=case,
                run=t["run"],
                node=k,
                frame=j % 5 + 1,
                gate=nodes[k]["gate"],
                A=ra[j],
                B=rb[j],
                closer=int(rb[j] < ra[j]),
                local_ratio=local[i],
                target=common[i].sum(),
                match=int(hit[j]),
            )


if __name__ == "__main__":
    out = Path(sys.argv[1])
    write(out / "ranks.csv", list(ranks()))
    write(out / "nearby.csv", list(nearby()))
