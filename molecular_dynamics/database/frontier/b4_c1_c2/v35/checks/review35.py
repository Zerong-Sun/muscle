# ruff: noqa: E402
"""Rebuild V31 endpoint tests for the V35 closed arm with its paired direct control."""

from time import perf_counter

START = perf_counter()
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "v31"))
import analyze31
import numpy as np
import score31 as s
from physical35 import HERE, POOL, PREV, V31, D, lock, r


def replay(root):
    plan = lock()
    assert r.read(root / "plan.json") == plan
    log = r.read(root / "deep.json")
    mini = r.read(root / "minimized.json")
    assert mini["sha256"] == log["minimized"] == r.digest(root / "minimized.npz")
    assert log["trajectories"] == r.digest(root / "deep.npz")
    assert mini["plan"] == log["plan"] == r.digest(root / "plan.json")
    direct = r.read(PREV / "direct.json")
    assert log["system_sha256"] == mini["system_sha256"] == direct["system_sha256"]
    assert log["props"] == direct["props"]
    g = s.Geometry(D)
    pairs = np.asarray(r.read(r.task(D))["pairs"]) - 1
    contacts = s.contact_pairs(len(g.ca), pairs)
    assert len(contacts) == 955
    models = [s.axis(y, pairs, contacts)[1] for y in s.load_held(D)]
    assert all(m is not None for m in models)
    previous = {a["id"]: a for a in s.score(PREV, "direct")["rows"]}
    with (
        np.load(root / "deep.npz") as z,
        np.load(root / "minimized.npz") as m,
        np.load(POOL / "pool.npz") as p,
    ):
        assert z["ids"].tolist() == m["ids"].tolist() == plan["v31_ids"]
        assert (z["target"] == -1).all()
        paths, ends = z["paths"], z["ends"]
        starts, inputs = m["starts"], p["starts"]
        assert paths.shape == (2 * len(starts), 6, len(g.ca), 3) and np.isfinite(paths).all()
        assert np.isfinite(z["thermo"]).all()
        np.testing.assert_array_equal(paths[:, -1], ends[:, g.ca])
    rows = []
    assert len(log["shots"]) == len(paths)
    for k, i in enumerate(plan["v31_ids"]):
        t = slice(k * 2, k * 2 + 2)
        x = paths[t]
        assert s.states(inputs[i - 4][g.ca], pairs) == -1
        np.testing.assert_allclose(
            x[:, 0], np.broadcast_to(starts[k][g.ca], x[:, 0].shape), atol=1e-5, rtol=0
        )
        for a, b in zip(log["shots"][t], direct["shots"][i * 2 : i * 2 + 2], strict=True):
            assert all(a[key] == b[key] for key in ("id", "phase", "velocity", "noise"))
        initial = g.gate(starts[k])
        end = all(g.gate(y) for y in ends[t])
        backbone, native = g.backbone(x)
        flags = s.states(x, pairs)
        local = bool(initial and end and backbone and (flags[:, -3:] == -1).all())
        scores = [s.project(x[:, -3:], contacts, model, -1) for model in models]
        rows.append(
            dict(
                slot=i - 4,
                id=i,
                initial_ok=initial,
                end_ok=end,
                backbone_ok=backbone,
                native=native,
                start=int(s.states(starts[k][g.ca], pairs)),
                traces=["".join({-1: "C", 0: "I", 1: "O"}[v] for v in row) for row in flags],
                local=local,
                projection=scores,
                strict=bool(local and min(scores) >= 0.5),
                direct_local=previous[i]["local"],
                direct_strict=previous[i]["strict"],
            )
        )
    pool_s = r.read(POOL / "pool.json")["total_s"]
    physical_s = r.read(root / "clock.json")["elapsed_s"]
    prior = r.read(V31 / "results/costs.json")["stages"][D]["direct"]
    control = prior["charged_full_s"] - sum(
        a["elapsed_s"] for a in direct["shots"] if a["id"] not in plan["v31_ids"]
    )
    return dict(
        rows=rows,
        counts={
            field: sum(row[field] for row in rows)
            for field in ("local", "strict", "direct_local", "direct_strict")
        },
        generation_s=pool_s,
        physical_s=physical_s,
        paired_control_replay_s=control,
        minimize_s=sum(a["elapsed_s"] for a in mini["records"]),
        propagation_s=sum(a["elapsed_s"] for a in log["shots"]),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, default=HERE / "results")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    record = replay(args.root)
    path = args.root / "assessment.json"
    if args.check:
        old = r.read(path)
        analyze31.same(record, old["assessment"])
        np.testing.assert_allclose(
            old["total_s"], record["generation_s"] + record["physical_s"] + old["score_s"]
        )
    else:
        t = perf_counter() - START
        r.save(
            path,
            dict(
                assessment=record,
                score_s=t,
                total_s=record["generation_s"] + record["physical_s"] + t,
            ),
        )
    print(record["counts"])
