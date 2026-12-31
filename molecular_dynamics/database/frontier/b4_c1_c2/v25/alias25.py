"""Post-hoc finite-sample bounds when simultaneous arrivals cannot be ordered."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

if __package__:
    from . import events25 as e
    from .run25 import save
else:
    import events25 as e
    from run25 import save


def resolve(folder):
    with (folder / "episodes.csv").open() as f:
        episodes = list(csv.DictReader(f))
    events = []
    bounds = []
    for source, _ in e.sources():
        domain = source.stem
        pairs = e.load_model(domain, folder)["pairs"]
        trajectories = e.distances(e.load_refs(domain), pairs)
        for row in episodes:
            if row["domain"] != domain or row["event"] != "True":
                continue
            replica, origin, t = map(int, (row["replica"], row["state"], row["stop"]))
            # Look back from the second confirmation through each individual
            # contact's uninterrupted streak. Never use these to build inputs.
            segment = trajectories[replica, int(row["start"]) : t + 1]
            unmet = segment < 0.83 if origin == -1 else segment >= 0.77
            last = [int(np.where(col)[0][-1]) for col in unmet.T]
            tied = [k for k, v in enumerate(last) if v == max(last)]
            assert int(row["mark"]) == (tied[0] if len(tied) == 1 else 3)
            split = "train" if replica < 2 else "test"
            events.append(
                dict(
                    domain=domain,
                    split=split,
                    replica=replica,
                    origin=origin,
                    stop_ns=t,
                    eligible=json.dumps(tied),
                    ties=len(tied),
                )
            )
        for split in ("train", "test"):
            for origin in (-1, 1):
                sets = [
                    json.loads(r["eligible"])
                    for r in events
                    if r["domain"] == domain and r["origin"] == origin and r["split"] == split
                ]
                for i, pair in enumerate(pairs):
                    minimum = sum(s == [i] for s in sets)
                    maximum = sum(i in s for s in sets)
                    bounds.append(
                        dict(
                            domain=domain,
                            split=split,
                            origin=origin,
                            pair="-".join(map(str, pair)),
                            n=len(sets),
                            minimum=minimum,
                            maximum=maximum,
                            lower=minimum / len(sets) if sets else None,
                            upper=maximum / len(sets) if sets else None,
                        )
                    )
    return events, bounds


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    folder = p.parse_args().folder
    events, bounds = resolve(folder)
    save(folder / "ambiguous.csv", events)
    save(folder / "bounds.csv", bounds)
