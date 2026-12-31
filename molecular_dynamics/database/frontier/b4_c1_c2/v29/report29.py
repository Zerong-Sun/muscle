"""Recompute V29 development-only projections and costs. No external assessment labels."""

import csv
import json
import sys
from pathlib import Path
from time import perf_counter

import generate29 as gen
import numpy as np


def diagnostic(domain, c):
    dev, sha = gen.development(domain, len(c.ca))
    local = c.base.local
    states = gen.events25.labels(gen.events25.distances(dev, local + 1))
    pairs = np.array(list(zip(*np.triu_indices(len(c.ca), 4), strict=True)))
    pairs = np.array([p for p in pairs if not np.any(np.all(np.sort(local, axis=1) == p, axis=1))])

    def smooth(x):
        dist = gen.events25.distances(x, pairs + 1)
        return 1 / (1 + (dist / 0.8) ** 6)

    values = smooth(dev)
    means = np.array(
        [[a[z == side].mean(0) for a, z in zip(values, states, strict=True)] for side in (-1, 1)]
    )
    delta = means[1] - means[0]

    def score(x):
        z = smooth(x)[:, None, :] - means[0]
        return (z * delta).sum(-1) / (delta**2).sum(-1)

    return score, len(pairs), sha


def table(path, rows):
    with path.open("x") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read(path):
    return json.loads(path.read_text())


def report(root, out):
    begin = perf_counter()
    out.mkdir(exist_ok=False)
    records = []
    summary = []
    for domain in gen.DOMAINS:
        c = gen.chain(domain)
        score, n_pairs, sha = diagnostic(domain, c)
        for arm in ("main", "control"):
            path = (root if arm == "main" else root / arm) / domain
            data = read(path / "geometry.json")
            meta = read(path / "pool.json")
            assert sha == data["source"]
            for name, key in [
                ("pool.npz", "sha256"),
                ("geometry.json", "geometry_sha"),
                ("paths.npz", "paths_sha"),
            ]:
                assert gen.digest(path / name) == meta[key]
            with np.load(path / "pool.npz") as p:
                projections = score(p["starts"][:, c.ca])
            nodes = []
            for row, proj in zip(data["rows"], projections, strict=True):
                nodes.extend(row["nodes"])
                target = row["target"]
                correct = bool((proj >= 0.5).all()) if target == 1 else bool((proj < 0.5).all())
                endpoint = row["nodes"][-1]
                records.append(
                    dict(
                        domain=domain,
                        arm=arm,
                        id=row["id"],
                        target=target,
                        valid=int(row["valid"]),
                        local=int(row["local"]),
                        hit=int(row["valid"] and row["local"] and correct),
                        proj0=proj[0],
                        proj1=proj[1],
                        both=int(correct),
                        min_nm=endpoint["min_nm"],
                        max_nm=endpoint["max_nm"],
                        native=row["native"],
                        converged=int(row["success"]),
                    )
                )
            cases = records[-8:]
            summary.append(
                dict(
                    domain=domain,
                    arm=arm,
                    contrast_cosine=data["contrast_cosine"],
                    contacts=n_pairs,
                    valid=sum(x["valid"] for x in cases),
                    local=sum(x["local"] for x in cases),
                    both=sum(x["both"] for x in cases),
                    joint_open=sum(x["hit"] for x in cases[:4]),
                    joint_closed=sum(x["hit"] for x in cases[4:]),
                    min_native=min(x["native"] for x in cases),
                    ss_nm=max(t["ss_error_nm"] for t in nodes),
                    ss_deg=max(t["ss_angle_deg"] for t in nodes),
                    bond_nm=max(t["bond_error_nm"] for t in nodes),
                    **{
                        k: meta[k]
                        for k in [
                            "prepare_s",
                            "generation_s",
                            "screen_s",
                            "archive_other_s",
                            "total_s",
                        ]
                    },
                )
            )
    table(out / "cases.csv", records)
    table(out / "summary.csv", summary)
    gen.record(
        out / "time.json",
        dict(
            program=gen.digest(Path(__file__)),
            elapsed_s=perf_counter() - begin,
            main_s=sum(x["total_s"] for x in summary[::2]),
            control_s=sum(x["total_s"] for x in summary[1::2]),
        ),
    )


if __name__ == "__main__":
    report(Path(sys.argv[1]), Path(sys.argv[2]))
