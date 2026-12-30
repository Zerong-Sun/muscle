from collections import defaultdict
from pathlib import Path
from time import perf_counter

import numpy as np
from study import bootstrap, read, write

H = Path(__file__).parent


def arm(r):
    return r["method"] + "/" + r["arm"]


def key(r):
    return r["case"], r["action"], int(r["seed"])


def predict(out):
    train = defaultdict(list)
    for r in read(H / "dev.csv"):
        train[arm(r)].append(int(r["confirmed"] or 0) - int(r["alert"] or 0))
    prior = {k: float(np.mean(v)) for k, v in train.items()}
    actions = sorted(prior, key=lambda a: (-prior[a], a))
    write(out / "values.csv", [dict(action=k, n=len(train[k]), net=prior[k]) for k in actions])
    env = defaultdict(dict)
    for r in read(H / "replay.csv"):
        assert int(r["exposure_steps"]) == 5120
        env[r["case"]][arm(r), int(r["seed"])] = r
    rows = []
    for case, pool in env.items():
        assert len(pool) == 60
        seeds = sorted({i for a, i in pool})
        for rot in range(6):
            for method in ["fixed", "uniform", "adaptive", "bayes"]:
                rng = np.random.default_rng([281, rot, ord(case[0]), int(case[1:])])
                stats = {a: [1, 1] for a in actions}
                for step in range(12):
                    t = perf_counter()
                    valid = [a for a, (x, y) in stats.items() if x + y < 8]

                    def utility(a, stats=stats, method=method):
                        x, y = stats[a]
                        if method == "bayes":
                            return x * y / ((x + y) ** 2 * (x + y + 1) ** 2)
                        return prior[a] + 0.01 * (x / (x + y) - 0.5)

                    explore = 0
                    if method == "fixed":
                        a = ["shear/direct", "selective/direct"][step // 6]
                    elif method == "uniform":
                        a = sorted(actions)[(step + rot) % 10]
                    elif method == "adaptive" and rng.random() < 0.2:
                        a = rng.choice(valid)
                        explore = 1
                    else:
                        a = max(valid, key=utility)
                    x, y = stats[a]
                    seed = seeds[(rot + x + y - 2) % 6]
                    r = pool[a, seed]
                    rows.append(
                        dict(
                            panel=r["panel"],
                            case=case,
                            rotation=rot,
                            policy=method,
                            slot=step + 1,
                            action=a,
                            seed=seed,
                            explore=explore,
                            net_prior=prior[a],
                            pass_prior=x / (x + y),
                            both_pass=r["both_pass"],
                            steps=5120,
                            cpu_s=r["cpu_s"],
                            wall_s=r["wall_s"],
                            decision_s=perf_counter() - t,
                        )
                    )
                    stats[a][int(int(r["both_pass"]) == 0)] += 1
    write(out / "allocation.csv", rows)
    return [H / "dev.csv", H / "replay.csv", H / "extract.py"]


def score(out):
    judge = {(r["case"], arm(r), int(r["seed"])): r for r in read(H / "judge.csv")}
    groups = defaultdict(list)
    for r in read(out / "allocation.csv"):
        groups[r["panel"], r["case"], r["rotation"], r["policy"]].append(r)
    detail = []
    for (panel, c, rot, policy), runs in groups.items():
        assert len(set(map(key, runs))) == len(runs) == 12
        for n in [1, 3, 6, 12]:
            vals = [judge[key(r)] for r in runs[:n]]
            detail.append(
                dict(
                    panel=panel,
                    case=c,
                    rotation=rot,
                    policy=policy,
                    steps=n * 5120,
                    kind=vals[0]["kind"],
                    found=max(int(v["confirmed"]) for v in vals)
                    if vals[0]["kind"] == "positive"
                    else "",
                    alert=max(int(v["alert"]) for v in vals)
                    if vals[0]["kind"] == "control"
                    else "",
                    wall_s=sum(float(r["wall_s"]) for r in runs[:n]),
                )
            )
    write(out / "cases.csv", detail)
    summary = []
    for field, kind in [("found", "positive"), ("alert", "control"), ("wall_s", "all")]:
        by = defaultdict(lambda: defaultdict(list))
        for r in detail:
            if kind == "all" or r["kind"] == kind:
                by[r["panel"], r["policy"], r["steps"]][r["case"]].append(r[field])
        for (panel, policy, steps), values in by.items():
            means = [np.mean(v) for v in values.values()]
            summary.append(
                dict(
                    panel=panel,
                    policy=policy,
                    steps=steps,
                    metric=field,
                    cases=len(means),
                    **bootstrap(means),
                )
            )
    write(out / "budget.csv", summary)
    return [H / "judge.csv"]
