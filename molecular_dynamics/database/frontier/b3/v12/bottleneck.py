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
from run import staged, build
from audit import DEV
import json
import tempfile
from runpy import run_path


def ratios(a, b, x):
    errors = squared_errors(a[None], b)[0]
    active = errors >= 0.15**2
    return np.sqrt(squared_errors(x, b)[:, active].mean(1) / errors[active].mean())


def ranks(method):
    proposals = run_path(str(B / "v4" / staged(method) / "generator.py"))["proposals"]
    a = np.load(B / "v10/exam/public/z07.npy")
    b = np.load(B / "v10/exam/sealed/z07.npy")
    g = Geometry(a)
    path = RESULT / ("dev-" + method) / method
    job = [r for r in table(path / "rounds.csv") if r["run"] == "z07_31901_direct"]
    _, _, _, stored, chosen, _ = decode(path, B / "v10/exam/public", job)
    x = proposals(g, np.random.default_rng([31901, 0]))
    assert np.array_equal(x.astype("f4"), stored)
    picked, features = select(g, x)
    assert picked == chosen.tolist()
    hit, rb, ra = metrics(a, b, x)
    local = ratios(a, b, x)
    target = (change(g, x) & change(g, b)).sum(1)
    valid = np.flatnonzero(
        (features[:, 0] > 0) & (features[:, 1] >= 0.70) & (features[:, 3] <= 0.60)
    )
    flat = x[valid, 3:-3].reshape(len(valid), -1)
    gram = flat @ flat.T
    d = np.diag(gram)[:, None] + np.diag(gram) - 2 * gram
    best = np.full(len(valid), np.inf)
    which = []
    for i, c in enumerate(picked):
        if c < 0:
            break
        score = -np.minimum(best, d).mean(axis=1) if i < 6 else best.copy()
        score[which] = -np.inf
        idx = score.argmax()
        assert valid[idx] == c
        for j in (42, 43):
            remaining = j in valid and list(valid).index(j) not in which
            q = score[list(valid).index(j)] if remaining else None
            yield dict(
                method=method,
                case="z07",
                seed=31901,
                slot=i + 1,
                mode="representative" if i < 6 else "farthest",
                valid=len(valid),
                chosen=c,
                index=j,
                eligible=int(j in valid),
                match=int(hit[j]),
                target=target[j],
                A=ra[j],
                B=rb[j],
                local_ratio=local[j],
                rank=1 + int((score > q).sum()) if remaining else "",
                gap=score[idx] - q if remaining else "",
            )
        which.append(idx)
        best = np.minimum(best, d[idx])


def nearby(part, method, path, panel):
    rounds = table(path / "rounds.csv")
    for t in table(path / "scores/discoveries.csv"):
        if t["kind"] != "positive":
            continue
        case = t["case"]
        b = np.load(panel / "sealed" / (case + ".npy"))
        a, frames, nodes, _, _, _ = decode(
            path, panel / "public", [r for r in rounds if r["run"] == t["run"]]
        )
        order = np.flatnonzero(np.arange(32) % 8 < 4)
        x = frames[order].reshape(-1, *a.shape)
        hit, rb, ra = metrics(a, b, x)
        near = np.flatnonzero(rb <= 0.14)
        if not len(near):
            continue
        g = Geometry(a)
        local = ratios(a, b, x[near])
        common = change(g, x[near]) & change(g, b)
        for i, j in enumerate(near):
            k = order[j // 5]
            yield dict(
                panel=part,
                method=method,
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
    write(out / "ranks.csv", [r for m in DEV for r in ranks(m)])
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for part in ["dev", "transfer", "blind"]:
            panel = HERE / "exam" if part == "blind" else Path(tmp) / part
            if part != "blind":
                build(panel, part == "transfer")
            for m in (
                DEV
                if part == "dev"
                else json.loads((HERE / "protocol.json").read_text())["methods"]
            ):
                path = BLIND if part == "blind" else RESULT / (part + "-" + m)
                rows.extend(nearby(part, m, path / m, panel))
    write(out / "nearby.csv", rows)
