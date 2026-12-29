"""Retrospective coverage test, no GPU. Condition on the previous rounds' support.
The long-target pair list supplies indices only. No reference occupancies are used
until after selection. This is not a blind benchmark or a new MD trajectory.
"""
import csv
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "internal" / "results"
sys.path.insert(0, str(RESULTS.parent))
from assess import PRIMARY, evaluate  # noqa: E402


def contacts(x, ij):
    i, j = ij
    return np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1) < 0.8


def greedy(change, eligible, size):
    """Cover as many previously invariant contacts as possible. Ties by input order."""
    assert eligible.sum() >= size
    available = eligible.copy()
    covered = np.zeros(change.shape[1], dtype=bool)
    picked = []
    for _ in range(size):
        gains = (change & ~covered).sum(axis=1)
        best = np.argmax(np.where(available, gains, -1))
        picked.append(int(best))
        available[best] = False
        covered |= change[best]
    return picked


def run():
    with (RESULTS / "transfer.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["target"] == "long"]
    with np.load(RESULTS / "pools.npz") as pools, np.load(RESULTS / "conformations.npz") as xyz:
        for name in sorted({r["domain"] for r in rows}):
            group = [r for r in rows if r["domain"] == name]
            ij = np.array([(int(r["i"])-1, int(r["j"])-1) for r in group]).T
            side = contacts(xyz[name + "_initial"], ij)
            masks = {k: np.zeros(len(group), dtype=bool) for k in
                     ("pool", "eligible", "raw", "placed", "pilot", "xyz", "greedy")}
            picks = {}
            for seed, suffix in [(22001, ""), (22002, "_b")]:
                key = f"{name}_cross_{seed}"
                eligible = pools[key + "_eligible"]
                change = contacts(pools[key], ij) != side
                masks["pool"] |= change.any(0)
                masks["eligible"] |= change[eligible].any(0)
                pick = greedy(change, eligible, 8)
                picks[f"ids_{seed}_zero_based"] = " ".join(map(str, pick))
                masks["greedy"] |= change[pick].any(0)
                for stage in ("raw", "placed", "pilot", "xyz"):
                    stage_xyz = xyz[name + "_cross" + suffix + "_" + stage]
                    masks[stage] |= (contacts(stage_xyz, ij) != side).any(0)
            for k in masks.keys() - {"greedy"}:
                np.testing.assert_array_equal(masks[k], [int(r[k]) for r in group])
            assert not (masks["greedy"] & ~masks["eligible"]).any()
            yield dict(domain=name, tracked=len(group), **{k: int(v.sum()) for k, v in masks.items()},
                       raw_and_xyz=int((masks["raw"] & masks["xyz"]).sum()), **picks)


def evaluate_frozen(rows):
    """Score both methods before physical correction, using identical uniform weights."""
    with (RESULTS / "scores.csv").open() as stream:
        old = {(r["domain"], r["op"]): r for r in csv.DictReader(stream)
               if r["target"] == "long" and r["stage"] == "raw"}
    with np.load(RESULTS / "pools.npz") as pools, np.load(RESULTS / "conformations.npz") as xyz:
        for row in rows:
            name = row["domain"]
            with np.load(RESULTS.parent / "data" / f"{name}.npz") as target:
                base, refs = target["initial"], target["refs"]
            for seed, suffix in [(22001, ""), (22002, "_b")]:
                ids = [int(x) for x in row[f"ids_{seed}_zero_based"].split()]
                control = xyz[name + "_cross" + suffix + "_raw"]
                proposal = pools[f"{name}_cross_{seed}"][ids]
                for method, frames in (("original", control), ("greedy", proposal)):
                    assert frames.shape == (8, len(base), 3)
                    stats, _, _ = evaluate(base, frames, np.ones(8), refs)
                    if method == "original":
                        previous = old[name, "cross" + suffix]
                        for k in PRIMARY:
                            np.testing.assert_allclose(stats[k], float(previous[k]), atol=1e-10)
                    yield dict(domain=name, seed=seed, method=method,
                               **{k: stats[k] for k in PRIMARY})


def write(name, rows):
    with (HERE / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    rows = list(run())
    scores = list(evaluate_frozen(rows))
    write("coverage.csv", rows)
    write("pre_md.csv", scores)
    print({k: sum(r[k] for r in rows) for k in rows[0] if isinstance(rows[0][k], int)})
    for method in ("original", "greedy"):
        print(method, {k: float(np.mean([r[k] for r in scores if r["method"] == method]))
                       for k in PRIMARY})
