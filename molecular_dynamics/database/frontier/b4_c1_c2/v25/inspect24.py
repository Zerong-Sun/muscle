"""Independent V24 endpoint diagnostic. Never feed these results into model fitting."""

import argparse
import hashlib
import json
from pathlib import Path
from time import perf_counter

import numpy as np

if __package__:
    from . import events25 as e
    from .run25 import dump, save
else:
    import events25 as e
    from run25 import dump, save


def inspect(pool, model):
    kernel = e.Kernel(model)
    plan = json.loads((pool / "plan.json").read_text())
    selected = plan["draws"]["balanced"]["selected"]
    hashes = {}
    records = []
    summaries = []
    for arm in ("direct", "deep"):
        for part in ("chosen", "extra"):
            folder = pool / f"{part}-{arm}"
            path = folder / f"{arm}.npz"
            sha = hashlib.sha256(path.read_bytes()).hexdigest()
            info = json.loads((folder / f"{arm}.json").read_text())
            if sha != info["trajectories"]:
                raise ValueError("V24 trajectory digest mismatch")
            hashes[str(path.relative_to(pool))] = sha
            attempts = [i for i in range(16) if (i in selected) == (part == "chosen")]
            with np.load(path) as raw:
                ids = raw["ids"].tolist()
                x = raw["paths"]
            if x.shape != (2 * len(ids), 11, 56, 3) or not np.isfinite(x).all():
                raise ValueError("invalid V24 trajectory shape")
            if len(set(ids)) != len(ids) or not set(ids) <= set(attempts):
                raise ValueError("mismatched V24 candidate IDs")
            if len(info["shots"]) != len(x):
                raise ValueError("unpaired simulation records")
            for k, path_ca in enumerate(x):
                i = ids[k // 2]
                phase = k % 2 + 1
                shot = info["shots"][k]
                if (i, phase) != (shot["id"], shot["phase"]):
                    raise ValueError("trajectory order mismatch")
                result = e.predict_ca(kernel, path_ca[-1])
                markers = result.pop("channel_prob") or [None] * 4
                records.append(
                    dict(
                        arm=arm,
                        part=part,
                        candidate=i,
                        phase=phase,
                        **result,
                        **{f"mark{k}": v for k, v in enumerate(markers)},
                    )
                )
            current = [r for r in records if r["arm"] == arm and r["part"] == part]
            summaries.append(
                dict(
                    arm=arm,
                    part=part,
                    attempts=len(attempts),
                    ran=len(ids),
                    missed_ids="|".join(str(i) for i in attempts if i not in ids),
                    shots=len(current),
                    opened=sum(r["state"] == "open" for r in current),
                    closed=sum(r["state"] == "closed" for r in current),
                    middle=sum(r["state"] == "middle" for r in current),
                    no_match=sum(r["status"] == "no_matching_history" for r in current),
                    authorized=sum(r["supported"] for r in current),
                )
            )
    return records, summaries, hashes


def run(pool, folder, out):
    t = perf_counter()
    rows, summary, hashes = inspect(pool, e.load_model(folder=folder))
    out.mkdir(parents=True, exist_ok=False)
    save(out / "scenarios.csv", rows)
    save(out / "coverage.csv", summary)
    dump(
        out / "audit.json",
        dict(
            inputs=hashes,
            model=hashlib.sha256((folder / f"{e.DOMAIN}.json").read_bytes()).hexdigest(),
            physical_time_authorized=False,
            elapsed_s=perf_counter() - t,
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pool", type=Path, default=e.HERE.parent / "v24/results")
    p.add_argument("--models", type=Path, default=e.HERE / "results")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    run(args.pool, args.models, args.out)
