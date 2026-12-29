"""Score frozen synthetic predictions with separate keys. No fitting or feature I/O."""

import argparse
import csv
import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def score(run, answers):
    started, cpu = time.perf_counter(), time.process_time()
    freeze = json.loads((run / "freeze.json").read_text())
    for name in ("states.json", "projections.npz", "variants.csv"):
        if digest(run / name) != freeze["files"][name]:
            raise ValueError("unfrozen predictions")
    states = json.loads((run / "states.json").read_text())["cases"]
    keys = json.loads((answers / "key.json").read_text())
    if set(keys) != {s["case"] for s in states} or len(keys) != len(states):
        raise ValueError("wrong control set")
    scores = []
    with np.load(run / "projections.npz") as frozen, np.load(answers / "truth.npz") as truth:
        for state in states:
            name = state["case"]
            k = keys[name]
            predicted = state["decision"] == "two_state"
            record = dict(
                case=name,
                kind=k["kind"],
                seed=k["seed"],
                positive=k["positive"],
                detected=predicted,
                correct=k["positive"] == predicted,
                frame_accuracy=None,
                worst_replica=None,
                best_replica=None,
                true_median_0=None,
                estimated_0=None,
                interval_covers_0=None,
                true_median_1=None,
                estimated_1=None,
                interval_covers_1=None,
            )
            if k["positive"]:
                y, target = frozen[name + "_labels"], truth[name]
                if y.shape != target.shape or not np.isin(y, [-1, 0, 1]).all():
                    raise ValueError("bad prediction layout")
                # Assign orientation just once per panel. Unresolved frames count as misses.
                acc = np.stack([(y == (target ^ flip)).mean(axis=1) for flip in (0, 1)])
                flip = int(acc.mean(axis=1).argmax())
                record.update(
                    frame_accuracy=acc[flip].mean(),
                    worst_replica=acc[flip].min(),
                    best_replica=acc[flip].max(),
                )
                for j, p in enumerate(k["exit_probabilities"]):
                    ref = math.ceil(math.log(0.5) / math.log1p(-p))
                    life = state["lifetimes"][j ^ flip]
                    record[f"true_median_{j}"] = ref
                    record[f"estimated_{j}"] = life["dwell"]
                    if life["dwell_low"] is not None:
                        record[f"interval_covers_{j}"] = (
                            life["dwell_low"] <= ref <= life["dwell_high"]
                        )
            scores.append(record)
    with (run / "scores.csv").open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(scores[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(scores)
    log = dict(
        predictions=digest(run / "freeze.json"),
        code=digest(Path(__file__)),
        key=digest(answers / "key.json"),
        truth=digest(answers / "truth.npz"),
        scores=digest(run / "scores.csv"),
        wall_s=time.perf_counter() - started,
        cpu_s=time.process_time() - cpu,
    )
    (run / "scoring.json").write_text(json.dumps(log, indent=2) + "\n")
    print("decisions correct", sum(v["correct"] for v in scores), "/", len(scores))


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("predictions", type=Path)
    cli.add_argument("answers", type=Path)
    args = cli.parse_args()
    score(args.predictions, args.answers)
