"""Reconcile paired arms, unique pools, costs, representation and post-search losses."""

import json
import sys
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np

from run import B, V6, HERE, RESULT, build, sha
from catalog import table, write

sys.path.insert(0, str(B / "v8/exam"))
from judge import squared_errors

sys.path.insert(0, str(B / "v1"))
from model import Geometry, align, distances
from readback import decode

DEV = ["compact", "cross", "bundle", "latch", "brace", "clasp"]
BLIND = RESULT / "blind"


def change(g, y):
    d = distances(y, g.core)
    return (g.native & (d >= 0.83)) | ((g.d0 >= 0.83) & (d <= 0.77))


def retention(g, pool, nodes, x, target):
    # Compare the exact changed pair identities, not only their counts.
    for j, node in enumerate(nodes):
        index = node["proposal"]
        if j % 8 >= 4 or index < 0 or node["parent"] >= 0:
            continue
        initial = change(g, pool[index])
        tail = change(g, x[j, -3:])
        common = tail.all(axis=0)
        yield dict(
            launches=1,
            open_target=int((target & common & initial & g.native).sum()),
            close_target=int((target & common & initial & ~g.native).sum()),
            open_all=int((common & initial & g.native).sum()),
            close_all=int((common & initial & ~g.native).sum()),
            start3=int(initial.sum() >= 3),
            tail3=int(tail.sum(1).min() >= 3),
            shared3=int(common.sum() >= 3),
            kept3=int((common & initial).sum() >= 3),
            gate=int(node["gate"] == "pass"),
            initial_pairs=int(initial.sum()),
            kept_pairs=int((common & initial).sum()),
            target_initial=int((target & initial).sum()),
            target_kept=int((target & common & initial).sum()),
            target_kept3=int((target & common & initial).sum() >= 3),
        )


def examine(out, panel, dev_only=False):
    out.mkdir(exist_ok=False)
    summary, shape, details, grid, contacts = [], [], [], [], []
    panels = [("dev", panel)]
    if not dev_only:
        q = panel.parent / "transfer"
        build(q, True)
        panels.extend([("transfer", q), ("blind", HERE / "exam")])
    for part, panel in panels:
        for p in sorted((panel / "public").glob("*.npy")):
            key = p.stem
            a = np.load(p)
            b = np.load(panel / "sealed" / p.name)
            g = Geometry(a)
            methods = {m: RESULT / ("dev-" + m) / m for m in DEV}
            if part != "dev":
                methods = {
                    m: (BLIND / m if part == "blind" else RESULT / ("transfer-" + m) / m)
                    for m in json.loads((HERE / "protocol.json").read_text())["methods"]
                }
            shared = {}
            for method, root in methods.items():
                tag = dict(panel=part, case=key, method=method)
                source_key = key
                inputs = panel / "public"
                stats = Counter()

                def rows(name):
                    return [r for r in table(root / name) if r["case"] == source_key]

                lock = json.loads((root / "freeze.json").read_text())
                assert lock["inputs"][source_key + ".npy"] == sha(p)
                for name, digest in lock["tables"].items():
                    assert sha(root / name) == digest
                scores = root / "scores"
                audit = json.loads((scores / "audit.json").read_text())
                assert audit["receipt"] == sha(root / "freeze.json")
                for name, digest in audit["tables"].items():
                    assert sha(scores / name) == digest
                trials = rows("scores/discoveries.csv")
                rounds = rows("rounds.csv")
                assert len(trials) == 30 and len(rounds) == 120
                pools, choices, explored = {}, {}, []
                for r in trials:
                    job = [h for h in rounds if h["run"] == r["run"]]
                    assert len(job) == 4 and int(job[-1]["steps"]) == 5120
                    for h in job:
                        assert sha(root / "predictions" / h["path"]) == h["sha256"]
                    _, x, nodes, pool, chosen, feats = decode(root, inputs, job)
                    if len(pool):
                        for counts in retention(g, pool, nodes, x, change(g, b)):
                            stats.update(counts)
                        assert len(pool) == 64 and len(chosen) == 8
                        assert np.array_equal(pools.setdefault(r["seed"], pool), pool)
                        assert np.array_equal(choices.setdefault(r["seed"], chosen), chosen)
                    else:
                        assert np.array_equal(shared.setdefault((r["arm"], r["seed"]), x), x)
                    if r["kind"] != "positive":
                        continue
                    for j in range(32):
                        if j % 8 >= 4:
                            continue
                        explored.extend(x[j])
                        if int(r["geometric_frames"]) == 0:
                            continue
                        mask, dist, _ = metrics(a, b, x[j])
                        if mask.any():
                            legal, keep, changes, ra = g.features(x[j, -3:])
                            details.append(
                                dict(
                                    **tag,
                                    run=r["run"],
                                    node=j,
                                    root=nodes[j]["root"],
                                    proposal=nodes[nodes[j]["root"]]["proposal"],
                                    hit_frames=mask.sum(),
                                    last3=mask[-3:].sum(),
                                    last3_contact_counts=" ".join(map(str, changes)),
                                    gate=nodes[j]["gate"],
                                    best_nm=dist.min(),
                                )
                            )
                assert len(shared) == 18 and len(pools) == 6
                kind = trials[0]["kind"]

                contacts.append(dict(**tag, kind=kind, **stats))

                def total(k):
                    return sum(int(r[k] or 0) for r in trials)

                sums = {
                    k: total(k)
                    for k in (
                        "geometric_frames",
                        "geometric_tails",
                        "nominated",
                        "nominated_match",
                        "both_pass",
                        "rejected",
                        "unassigned",
                        "confirmed",
                        "alert",
                        "censored",
                    )
                }
                val = rows("scores/validation.csv")
                gates = Counter(r[k] for r in val for k in ["gate1", "gate2"])
                assert len(val) == sums["nominated"] == sums["rejected"] + sums["both_pass"]
                summary.append(
                    dict(
                        **tag,
                        kind=kind,
                        runs=30,
                        steps=total("exposure_steps"),
                        cpu_s=sum(float(r["cpu_s"]) for r in trials),
                        no_nomination=sum(int(r["nominated"]) == 0 for r in trials),
                        **sums,
                        checks=" ".join(f"{k}={gates[k]}" for k in sorted(gates)),
                    )
                )
                for field in ("confirmed", "alert"):
                    assert total(field) == sum(
                        int(r["count"]) for r in rows("scores/summary.csv") if r["metric"] == field
                    )
                limits = rows("scores/budget.csv")
                for basis, limit in sorted({(r["basis"], float(r["limit"])) for r in limits}):
                    sub = [r for r in limits if r["basis"] == basis and float(r["limit"]) == limit]
                    assert len(sub) == 30
                    grid.append(
                        dict(
                            **tag,
                            basis=basis,
                            limit=limit,
                            **{
                                k: sum(int(r[k] or 0) for r in sub)
                                for k in (
                                    "rounds",
                                    "nominations",
                                    "both_pass",
                                    "confirmed",
                                    "alert",
                                )
                            },
                        )
                    )
                if kind == "positive":
                    for scope, data in [
                        ("raw", np.concatenate(list(pools.values()))),
                        (
                            "selected",
                            np.concatenate(
                                [pool[choices[k][choices[k] >= 0]] for k, pool in pools.items()]
                            ),
                        ),
                        ("exploration", np.stack(explored)),
                    ]:
                        data = data.astype(float)
                        hit, dist, ra = metrics(a, b, data)
                        if scope == "exploration":
                            assert hit.sum() == total("geometric_frames")
                        else:
                            field = "raw_match" if scope == "raw" else "selected_match"
                            assert hit.sum() * 2 == total(field)
                        shape.append(
                            dict(
                                **tag,
                                scope=scope,
                                n=len(hit),
                                radius=(dist <= 0.14).sum(),
                                closer=((dist <= 0.14) & (dist < ra)).sum(),
                                match=hit.sum(),
                                valid_match=total("valid_raw_match") // 2 if scope == "raw" else "",
                                best_nm=dist.min(),
                            )
                        )
            if kind == "positive":
                yield span(part, key, a, b)
    for name, data in [
        ("cases", summary),
        ("contacts", contacts),
        ("coverage", shape),
        ("loss", details),
        ("budget", grid),
    ]:
        write(out / (name + ".csv"), data)


def metrics(a, b, x):
    d = squared_errors(a[None], b)[0]
    active = d >= 0.15**2
    err = squared_errors(x, b)
    rb = np.sqrt(err.mean(1))
    ra = np.sqrt(squared_errors(x, a).mean(1))
    hit = (rb <= 0.14) & (rb < ra) & (err[:, active].mean(1) <= 0.60**2 * d[active].mean())
    return hit, rb, ra


def span(part, key, a, b):
    # Post hoc linear fit only. Include infinitesimal rotations and translations
    # before measuring how much additional variance the scalar modes explain.
    idx = np.arange(len(a))
    gap = abs(idx[:, None] - idx)
    dist = np.linalg.norm(a[:, None] - a, axis=2)
    w = (gap == 1) * 1.0 + 0.4 * (gap == 2) + 0.25 * ((gap >= 3) & (dist < 0.92))
    vals, modes = np.linalg.eigh(np.diag(w.sum(1)) - w)
    delta = (align(b, a) - a)[3:-3].ravel()
    rigid = np.cross(np.eye(3)[:, None, :], a[3:-3] - a[3:-3].mean(0)).reshape(3, -1).T
    row = dict(panel=part, case=key, rms_nm=np.sqrt((delta**2).sum() / (len(a) - 6)))
    for k in (2, 8, 16):
        basis = np.column_stack([rigid, np.kron(modes[3:-3, : k + 1], np.eye(3))])
        fit = basis @ np.linalg.lstsq(basis, delta, rcond=None)[0]
        row["fraction_" + str(k)] = (fit @ fit) / (delta @ delta)
    return row


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        panel = Path(tmp) / "regression"
        build(panel)
        out = Path(sys.argv[1])
        spans = list(examine(out, panel, sys.argv[2:] == ["dev"]))
        write(out / "span.csv", spans)
