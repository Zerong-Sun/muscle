"""All five v1 development systems, without access to evaluation inputs or trajectories."""

from pathlib import Path
from itertools import combinations
import json
import sys
import numpy as np
from time import perf_counter, process_time
from ...v1 import model, panel, train
from ..correlated import OLD


def plans(names, cost):
    first = sum(cost[d, "plain"] for d in names)
    cap = first + sum(min(cost[d, "plain_b"], cost[d, "fixed_b"]) for d in names)
    yield "G0", "G0", (), 0.0, 0.0, cap
    yield "G1-first", "G1", (), first, 0.0, cap
    for arm in panel.ARMS[1:]:
        op = "plain_b" if arm == "G1" else "fixed_b"

        def charge(s):
            return first + sum(cost[d, op] for d in s)

        subsets = dict(panel.schedules(names, cost, arm))
        yield arm, arm, tuple(names), charge(names), subsets.pop(tuple(names), 0.0), cap
        for i, (subset, prob) in enumerate(subsets.items()):
            yield f"{arm}-p{i}", arm, subset, charge(subset), prob, cap
        eligible = (
            s
            for n in range(len(names) + 1)
            for s in combinations(names, n)
            if charge(s) <= cap + 1.0e-10
        )
        # Maximally many batches subject to an identical hard cap. No information from scores.
        pick = min(eligible, key=lambda s: (-len(s), -charge(s), s))
        yield arm + "-cap", arm, pick, charge(pick), 0.0, cap


def fit(dest):
    freeze = json.loads((OLD / "freeze.json").read_text())
    panel.check(
        OLD, {k: freeze["files"][k] for k in ("panel.npz", "acquisition.csv", "lineage.csv")}
    )
    dest.mkdir(parents=True)
    with np.load(OLD / "panel.npz") as f:
        data = dict(f)
    names = sorted(k[:-4] for k in data if k.endswith("_seq"))
    cost = {(r["domain"], r["op"]): float(r["wall_s"]) for r in panel.read(OLD / "acquisition.csv")}
    ledger, losses, weights = [], [], {}
    for label, arm, extra, charged, p, cap in plans(names, cost):
        for seed in panel.SEEDS:
            t, c = perf_counter(), process_time()
            key = f"{label}__{seed}"
            samples = list(train.examples(data, names, arm, extra))
            w, curve = model.fit(samples, seed)
            weights[key] = w
            losses.extend(dict(job=key, step=k, mse=m) for k, m in curve)
            ledger.append(
                dict(
                    job=key,
                    label=label,
                    arm=arm,
                    seed=seed,
                    train="|".join(names),
                    second="|".join(extra),
                    slots=sum(len(y) for _, y in samples),
                    unique=5 if arm == "G0" else 4 * (5 + len(extra)),
                    parameters=w.size,
                    updates=model.STEPS,
                    generated=model.N,
                    prep_s=sum(cost[d, "prep"] for d in names),
                    acquisition_s=charged,
                    probability=p,
                    cap_s=cap,
                    wall_s=perf_counter() - t,
                    cpu_s=process_time() - c,
                )
            )
    panel.table(dest / "jobs.csv", ledger)
    panel.table(dest / "loss.csv", losses)
    np.savez_compressed(dest / "weights.npz", **weights)
    panel.dump(
        dest / "freeze.json",
        dict(
            code=panel.sha(Path(__file__)),
            root=panel.sha(OLD / "freeze.json"),
            files={p.name: panel.sha(p) for p in sorted(dest.iterdir())},
        ),
    )


if __name__ == "__main__":
    fit(Path(sys.argv[1]))
