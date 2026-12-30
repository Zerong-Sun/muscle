"""Offline evidence for B-matching nominations: contacts, response from both roots, and misses."""

import csv
import importlib
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from report import PANELS, batches, decode, group, read, rms


def analyze(meta, folder, run, rounds, records):
    from model import Geometry, distances

    panel = PANELS[meta["panel"]]
    judge = importlib.import_module(panel.name + ".judge")
    case = rounds[0]["case"]
    b = np.load(panel / "sealed" / f"{case}.npy")
    a, x, n, p, _, _ = decode(folder, panel / "public", rounds)
    g = Geometry(a)
    delta = judge.squared_errors(a[None], b)[0]
    moving = delta >= 0.15**2

    def changed(t):
        d = distances(t, g.core)
        return (g.native & (d >= 0.83)) | ((g.d0 >= 0.83) & (d <= 0.77))

    ref = changed(b)

    def start(j):
        proposal = n[n[j]["root"]]["proposal"]
        return p[proposal].astype(float) if proposal >= 0 else a

    for row in records:
        k = int(row["node"])
        center = x[k, -1]
        ids = [("nominee", k), ("check1", int(row["launch1"])), ("check2", int(row["launch2"]))]
        ids += [("other", int(z)) for z in row["other_nodes"].split()]
        common = dict(**meta, case=case, run=run, status=row["status"], node=k)
        for role, j in ids:
            tail = x[j, -3:]
            seed = start(j)
            _, match, err = judge.judge(case, tail)
            mobile = np.sqrt(
                judge.squared_errors(tail, b)[:, moving].mean(1) / delta[moving].mean()
            )
            c = changed(tail)
            r = rms(tail, a)
            dist = rms(tail, center)
            assert g.gate(tail, center if role.startswith("check") else tail[-1]) == n[j]["gate"]
            detail = dict(**common, role=role, id=j, root=n[j]["root"], gate=n[j]["gate"])
            yield (
                "segments",
                dict(
                    **detail,
                    all_match=int(match.all()),
                    target_contacts=ref.sum(),
                    same_all3=c.all(0).sum(),
                    same_B_all3=(c.all(0) & ref).sum(),
                    min_changed=c.sum(1).min(),
                    min_A_nm=r.min(),
                    max_B_nm=err.max(),
                    max_mobile_ratio=mobile.max(),
                    max_center_nm=dist.max(),
                    rms_initial_to_center_nm=rms(seed, center),
                    root_separation_nm=rms(seed, start(k)),
                    root_matches_B=int(judge.judge(case, seed[None])[1][0]),
                ),
            )
            for t in range(3):
                yield (
                    "frames",
                    dict(
                        **detail,
                        step=96 + t * 32,
                        rms_A_nm=r[t],
                        rms_B_nm=err[t],
                        rms_center_nm=dist[t],
                        mobile_ratio=mobile[t],
                        near=int(err[t] <= 0.14),
                        closer=int(err[t] < r[t]),
                        local=int(mobile[t] <= 0.6),
                        match=int(match[t]),
                        changed=c[t].sum(),
                        lost=(c[t] & g.native).sum(),
                        gained=(c[t] & ~g.native).sum(),
                        overlap=(c[t] & ref).sum(),
                    ),
                )
        if k == 1 and run == "c02_31905_hybrid" and meta["method"] == "shear":
            # Preserve the failure as a review example, distinct from confirmed models.
            for role, j in ids:
                for t in range(3):
                    yield (
                        "c02",
                        dict(
                            **common,
                            role=role,
                            id=j,
                            step=96 + 32 * t,
                            file=f"predictions/{run}_{1 + j // 8}.npz",
                            trace_index=j % 8,
                            frame_index=t + 2,
                        ),
                    )


def review(dest):
    dest.mkdir(parents=True)
    tables = defaultdict(list)
    for split, panel, method, folder in batches():
        if not (folder / "scores/audit.json").is_file():
            continue
        meta = dict(split=split, panel=panel, method=method)
        rows = [r for r in read(folder / "scores/validation.csv") if r["tail_match"] == "1"]
        rounds = group(read(folder / "rounds.csv"), "run")
        for (run,), records in group(rows, "run").items():
            for name, row in analyze(meta, folder, run, rounds[(run,)], records):
                tables[name].append(row)
    for name, rows in tables.items():
        with (dest / (name + ".csv")).open("x", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    review(Path(sys.argv[1]))
