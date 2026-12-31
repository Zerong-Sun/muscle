"""Run each timed stage in a fresh process and freeze decisions before deeper MD."""

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from time import perf_counter as now

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT / v) for v in ("v17", "v16", "v11", "v15")]


def read(path):
    return json.loads(path.read_text())


def save(path, obj):
    with path.open("x") as f:
        json.dump(obj, f, indent=2, allow_nan=False)
        f.write("\n")


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def geometry(root):
    import backbone18 as b
    import collective as m
    import numpy as np
    import semimarkov as sm

    dev = sm.load_refs()[:2]
    edges = m.fit(dev)
    for u, v in zip(edges, read(b.EDGES), strict=True):
        for k in u:
            np.testing.assert_allclose(u[k], v[k], atol=1e-10)
    model = sm.fit_reference()
    save(
        root / "development.json",
        dict(
            edges_hash=digest(b.EDGES),
            train_sha=hashlib.sha256(dev.tobytes()).hexdigest(),
            model=model,
        ),
    )
    b.generate(root)


def screen(root):
    import numpy as np
    from backbone18 import Chain

    c = Chain()
    with np.load(root / "corrected.npz") as z:
        checks = [dict(id=int(i), **c.check(x)) for i, x in zip(z["ids"], z["starts"], strict=True)]
    return dict(
        records=checks,
        selected=[r["id"] for r in checks if r["ok"]],
        source=digest(root / "corrected.npz"),
    )


def decide(root):
    from itertools import combinations

    import numpy as np
    import semimarkov as sm
    import trial16 as scheduler

    model = read(root / "development.json")["model"]
    with np.load(root / "pilot.npz") as z:
        ids = z["ids"]
        fields = scheduler.utilities(z["paths"], z["thermo"])
        forecasts = [sm.predict_ca(model, x[-1], confirmed=False) for x in z["paths"]]
    selected = []
    proposals = []
    blocks = []
    for block in range(4):
        idx = np.flatnonzero(ids // 4 == block)
        if not len(idx):
            continue
        group = ids[idx]
        options = list(combinations(range(len(group)), min(2, len(group))))
        mask = np.array([np.isin(np.arange(len(group)), pair) for pair in options], float)
        score = mask @ fields["pilot_utility"][idx]
        weight = np.exp(score - score.max())
        probs = 0.25 / len(options) + 0.75 * weight / weight.sum()
        marginal = probs @ mask
        seed = 2026123118 + 200 + block
        draw = int(np.random.default_rng(seed).choice(len(probs), p=probs))
        chosen = group[mask[draw] > 0].tolist()
        selected.extend(chosen)
        blocks.append(
            dict(
                block=block,
                seed=seed,
                groups=[group[list(t)].tolist() for t in options],
                probability=probs.tolist(),
                draw=draw,
            )
        )
        for k, j in enumerate(idx):
            assert not forecasts[j]["supported"]
            proposals.append(
                dict(
                    id=int(ids[j]),
                    included=int(ids[j]) in chosen,
                    p=float(marginal[k]),
                    forecast=forecasts[j],
                    **{name: float(a[j]) for name, a in fields.items()},
                )
            )
    return dict(
        selected=selected,
        blocks=blocks,
        records=proposals,
        pilot=digest(root / "pilot.npz"),
        development=digest(root / "development.json"),
    )


def score(root, arm):
    import collective as model
    import numpy as np
    import report as rep
    from backbone18 import EDGES, Chain

    c = Chain()
    d = read(root / "allocation.json")
    with np.load(root / f"{arm}.npz") as z:
        ids = z["ids"].tolist()
        paths = z["paths"]
        ends = z["ends"]
    assert ids == d["selected"]
    assert read(root / f"{arm}.json")["decision"] == digest(root / "allocation.json")
    if not ids:
        return [], dict(selected=0)
    with np.load(model.REF) as f:
        held = f["refs"][2:]
    full = model.contacts()
    guided = {(e["i"], e["j"]) for e in read(EDGES)}
    subset = np.array([pair for pair in full if tuple(pair) not in guided])
    assert (len(full), len(subset)) == (1185, 1155)
    axes = {len(p): rep.score(paths, p, rep.learn_axis(held, p)) for p in (full, subset)}
    own = c.x[c.ca]
    i, j = np.triu_indices(56, 3)
    native = (j - i >= 4) & (np.linalg.norm(own[i] - own[j], axis=-1) < 0.77)
    other = np.linalg.norm(paths[:, :, i] - paths[:, :, j], axis=-1)
    retained = (other[:, -1, native] <= 0.95).mean(-1)
    adj = np.linalg.norm(np.diff(paths, axis=-2), axis=-1)
    phys = (
        (adj.min((1, 2)) >= 0.28)
        & (adj.max((1, 2)) <= 0.44)
        & (other.min((1, 2)) >= 0.25)
        & (retained >= 0.70)
    )
    states = model.states(paths)
    table = []
    for k, id_ in enumerate(ids):
        s = slice(k * 2, k * 2 + 2)
        geom = all(c.check(x)["ok"] for x in ends[s])
        local = bool(geom and phys[s].all() and (states[s, -3:] == 1).all())
        p = next(r["p"] for r in d["records"] if r["id"] == id_)
        r = dict(
            id=id_,
            arm=arm,
            p=p,
            heavy_ok=int(geom),
            backbone_ok=int(phys[s].all()),
            min_native=float(retained[s].min()),
            local=int(local),
        )
        for n, data in axes.items():
            value = float(data[s, -3:].min())
            r[f"min_{n}"] = value
            r[f"pass_{n}"] = int(local and value >= 0.5)
        table.append(r)
    sums = dict(selected=len(ids))
    for field in ("local", "pass_1185", "pass_1155"):
        sums[field] = sum(r[field] for r in table)
        if arm == "deep":
            sums["ht_" + field] = sum(r[field] / r["p"] for r in table) / 16
    return table, sums


def stage(root, task):
    if task == "geometry":
        geometry(root)
    elif task == "screen":
        save(root / "screen.json", screen(root))
    elif task == "decide":
        save(root / "allocation.json", decide(root))
    elif task.startswith("score-"):
        arm = task[6:]
        table, sums = score(root, arm)
        if table:
            with (root / (task + ".csv")).open("x") as f:
                w = csv.DictWriter(f, table[0], lineterminator="\n")
                w.writeheader()
                w.writerows(table)
        save(root / (task + ".json"), sums)
    else:
        raise ValueError(task)


def launch(root, engine):
    start = now()
    root.mkdir(parents=True, exist_ok=False)
    save(
        root / "freeze.json",
        {
            p.name: digest(p)
            for p in [
                HERE / "PROTOCOL.md",
                HERE / "backbone18.py",
                HERE / "physical18.py",
                Path(__file__),
                ROOT / "v15/kernel15.py",
                ROOT / "v16/trial16.py",
                ROOT / "v17/semimarkov.py",
            ]
        },
    )
    costs = {}
    for task in (
        "geometry",
        "correct",
        "screen",
        "pilot",
        "decide",
        "deep",
        "score-deep",
        "direct",
        "score-direct",
    ):
        t = now()
        tool = (
            [engine, str(HERE / "physical18.py")]
            if task in ("correct", "pilot", "deep", "direct")
            else [sys.executable, str(HERE / "study18.py")]
        )
        subprocess.run([*tool, str(root), task], check=True)
        costs[task] = now() - t
        print(task, costs[task], flush=True)
        if task == "score-deep":
            costs["joint_s"] = now() - start
        if task == "screen" and not read(root / "screen.json")["selected"]:
            raise RuntimeError("no valid proposals")
    costs["direct_s"] = costs["direct"] + costs["score-direct"]
    costs["total_s"] = now() - start
    save(root / "costs.json", costs)


if __name__ == "__main__":
    root = Path(sys.argv[1]).resolve()
    if sys.argv[2] == "run":
        launch(root, sys.argv[3])
    else:
        stage(root, sys.argv[2])
