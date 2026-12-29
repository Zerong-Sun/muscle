"""Preliminary look at fully saved development jobs. Scores are verified at batch end."""

# ruff: noqa: E402
import importlib
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(root),
    str(root.parent / "v1"),
    str(root.parent / "v3"),
    str(root.parent / "v2"),
]
from evaluate import evaluate
from model import rms
from policy import SEEDS
from readback import decode
from stage import PANELS


def overview(panel, method, key):
    judge = importlib.import_module(PANELS[panel].name + ".judge").judge
    d = root / "results/2026-12-30/development" / f"{panel}-{method}"
    for seed in SEEDS:
        for arm in ["direct", "hybrid"]:
            run = f"{key}_{seed}_{arm}"
            if not (d / "predictions" / f"{run}_4.npz").exists():
                continue
            rounds = [
                dict(
                    path=f"{run}_{i}.npz",
                    case=key,
                    arm=arm,
                    seed=str(seed),
                    steps=i * 1280,
                    cpu_s=0,
                    wall_s=0,
                )
                for i in range(1, 5)
            ]
            pack = decode(d, PANELS[panel] / "public", rounds)
            _, _, _, pool, idx, _ = pack
            near = min(rms(pool[idx[j + 1 :]], pool[k]).min() for j, k in enumerate(idx[:-1]))
            summary, details, _ = evaluate(run, rounds, pack, judge)
            print(
                method,
                run,
                round(near, 3),
                *[
                    summary.get(k)
                    for k in (
                        "raw_match selected_match geometric_tails nominated_match "
                        "both_pass independent_repeat confirmed alert"
                    ).split()
                ],
                *[
                    (v["node"], v["gate1"], v["gate2"], v["matched_after_launch"], v["other_nodes"])
                    for v in details
                    if v["tail_match"]
                ],
            )


if __name__ == "__main__":
    overview(*sys.argv[1:])
