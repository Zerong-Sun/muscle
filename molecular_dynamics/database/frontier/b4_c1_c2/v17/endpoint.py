"""Post-hoc 100 ns diagnostic: the state at the horizon can include returns."""

import argparse
from pathlib import Path

import numpy as np

if __package__:
    from . import semimarkov as sm
    from .run import csv_out, metric
else:
    import semimarkov as sm
    from run import csv_out, metric


def replay(rows, h=100):
    table = []
    summary = []
    for split in ("fixed", "leave_one_out"):
        for rep in (2, 3, 4) if split == "fixed" else range(5):
            train = [
                r
                for r in rows
                if (r["replica"] in (0, 1) if split == "fixed" else r["replica"] != rep)
            ]
            obs = [r for r in rows if not r["unknown"] and r["replica"] == rep]
            models = {"renewal": sm.fit(train), "constant": sm.fit(train, (2,)), "hold": None}
            for r in obs:
                if r["start"] + h > 399:
                    continue
                for method, model in models.items():
                    p = (
                        sm.endpoint_forecast(model, r["state"], horizon_ns=h)
                        if model
                        else dict(
                            p_open=float(r["state"] == "open"), p_return=0.0, expected_events=0.0
                        )
                    )
                    # These future observations are only used for scoring.
                    event_count = sum(
                        row["event"] and r["start"] < row["stop"] <= r["start"] + h for row in obs
                    )
                    is_open = (r["state"] == "open") ^ (event_count % 2 == 1)
                    table.append(
                        dict(
                            split=split,
                            replica=rep,
                            method=method,
                            start=r["start"],
                            state=r["state"],
                            horizon_ns=h,
                            **p,
                            events=event_count,
                            open_at_end=is_open,
                            state_brier=(p["p_open"] - is_open) ** 2,
                            return_brier=(p["p_return"] - (event_count >= 2)) ** 2,
                            count_loss=(p["expected_events"] - event_count) ** 2,
                        )
                    )
        for method in models:
            group = [r for r in table if r["split"] == split and r["method"] == method]
            summary.append(
                dict(
                    split=split,
                    method=method,
                    horizon_ns=h,
                    starts=len(group),
                    returns=int(np.sum([r["events"] >= 2 for r in group])),
                    state_brier=metric(group, "state_brier"),
                    return_brier=metric(group, "return_brier"),
                    count_mse=metric(group, "count_loss"),
                )
            )
    return table, summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    directory = parser.parse_args().out
    directory.mkdir(exist_ok=True, parents=True)
    if any((directory / name).exists() for name in ("endpoints.csv", "endpoint_scores.csv")):
        raise FileExistsError("endpoint files already exist")
    data = [r for i, ref in enumerate(sm.load_refs()) for r in sm.episodes(sm.distances(ref), i)]
    details, report = replay(data)
    csv_out(directory, "endpoints.csv", details)
    csv_out(directory, "endpoint_scores.csv", report)
