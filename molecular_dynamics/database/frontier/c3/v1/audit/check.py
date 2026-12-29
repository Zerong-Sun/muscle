"""Post-release diagnostics. Read immutable inputs, never refit the C3 kernels."""

import argparse
import csv
import hashlib
import json
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RUN = HERE.parent / "results/2026-12-29/c3-001"
B1 = ROOT / "b1/v1/results/2026-12-29/03-md"
B3 = ROOT / "b3/v1/synthetic/results/2026-12-29/r01/scores/discoveries.csv"


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def handoff():
    """Inspect the evidence type and censoring, without interpreting discovery cost as time."""
    visits = read(B1 / "events.csv")
    states = read(B1 / "summary.csv")
    search = read(B3)
    assert len({r["case"] for r in states}) == len(states)
    assert {v["case"] for v in visits} <= {r["case"] for r in states}
    assert len({(r["case"], r["arm"], r["seed"]) for r in search}) == len(search)
    for s in states:
        group = [v for v in visits if v["case"] == s["case"]]
        assert all(v["unit"] == s["unit"] for v in group)
        assert s["decision"] == "continuous_only", "new B1 evidence requires review"
        yield dict(
            source="B1",
            case=s["case"],
            unit=s["unit"],
            records=len(group),
            left=sum(v["left_censored"] == "True" for v in group),
            right=sum(v["right_censored"] == "True" for v in group),
            release_time=False,
            reason=s["decision"],
        )
    for key in sorted({(r["case"], r["arm"]) for r in search}):
        group = [r for r in search if (r["case"], r["arm"]) == key]
        assert all(int(r["observed_forces"]) > 0 for r in group)
        # Single-well negatives have no target. Missing is different from uncensored.
        assert all((r["censored"] == "") == (int(r["n_hidden"]) == 0) for r in group)
        assert len({r["n_hidden"] for r in group}) == 1
        yield dict(
            source="B3",
            case="/".join(key),
            unit="force_calls",
            records=len(group),
            left="",
            right=sum(int(v["censored"]) for v in group) if int(group[0]["n_hidden"]) else "",
            release_time=False,
            reason="discovery_cost_only",
        )


def intervals(case, waits, cells, times):
    """Wilson limits by individual entrance and time from the independent launches."""
    z = 1.959963984540054
    n = len(waits)
    for t in times:
        alive = (waits > t).sum(0)
        p = alive / n
        center = (alive + z * z / 2) / (n + z * z)
        radius = z * np.sqrt(alive * (1 - p) + z * z / 4) / (n + z * z)
        for k, count in enumerate(alive):
            assert abs(p[k] - cells[case, k, t]) < 1e-9
            yield dict(
                system=case,
                entry=k,
                time=t,
                n=n,
                survived=count,
                heldout=p[k],
                low=0 if count == 0 else center[k] - radius[k],
                high=1 if count == n else center[k] + radius[k],
            )


def audit():
    config = json.loads((RUN / "protocol.json").read_text())
    cells = {
        (r["system"], int(r["entry"]), float(r["time"])): float(r["heldout"])
        for r in read(RUN / "survival.csv")
    }
    curves, stride, sources = (
        [],
        [],
        [B1 / "events.csv", B1 / "summary.csv", B3, RUN / "protocol.json", RUN / "survival.csv"],
    )
    for case, ctx in config["contexts"].items():
        source = RUN / f"{case}_heldout.npz"
        sources.append(source)
        with np.load(source) as raw:
            wait = raw["wait"].reshape(config["repeats"], len(ctx), -1)
            waits = wait.transpose(0, 2, 1).reshape(-1, len(ctx))
            curves.extend(intervals(case, waits, cells, config["curve"]))
            dest = raw["dest"]
            # Compare observations on nested time grids of the very same paths.
            x = raw["snapshots"]
            s = np.repeat(np.array(ctx)[:, 0], config["test"])
            for col, t in enumerate(config["lags"]):
                first = raw["wait"] <= t
                assert (x[:, :, col][~first] == np.broadcast_to(s, first.shape)[~first]).all()
                assert (dest != s).all()
                changed = x[:, :, col] != s
                missed = first & ~changed
                stride.append(
                    dict(
                        system=case,
                        interval=t,
                        paths=first.size,
                        first_exits=first.sum(),
                        endpoint_changed=changed.sum(),
                        returned=missed.sum(),
                        missed_fraction=missed.sum() / first.sum(),
                    )
                )
    inputs = [
        dict(file=str(p.relative_to(ROOT)), sha256=hashlib.sha256(p.read_bytes()).hexdigest())
        for p in sources
    ]
    return dict(sources=inputs, evidence=list(handoff()), survival_wilson=curves, frames=stride)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    target = args.out or HERE / "2026-12-29"
    start, cpu = time.perf_counter(), time.process_time()
    if args.out:
        target.mkdir(exist_ok=False, parents=True)
    for name, data in audit().items():
        path = target / f"{name}.csv"
        if args.out:
            with path.open("x", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=data[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(data)
        else:
            assert read(path) == [{k: str(v) for k, v in r.items()} for r in data], path
        print(name, len(data))
    if args.out:
        (target / "cost.json").write_text(
            json.dumps(
                dict(
                    wall_seconds=time.perf_counter() - start,
                    process_s=time.process_time() - cpu,
                    gpu_hours=0,
                ),
                indent=2,
            )
            + "\n"
        )


if __name__ == "__main__":
    main()
