"""Read archived coordinates only. Usage: /usr/bin/python3 -B replay.py r01"""

import csv
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
B3 = HERE.parents[1]
PANEL = B3 / "v3/domains"
EXT = B3 / "v3/results/2026-12-29/extension"
sys.path[:0] = [str(B3 / "v1"), str(PANEL)]
from judge import judge, squared_errors  # noqa: E402
from model import align, norm, rms  # noqa: E402
from readback import decode, read  # noqa: E402

METHODS = ("base", "selective", "adaptive")
WIDTH = 0.10


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def data(method):
    folder = EXT / ("domains-" + method)
    receipt = json.loads((EXT / "receipts.json").read_text())
    assert digest(PANEL / "seal.sha256") == receipt["panels"]["domains"]
    for line in (PANEL / "seal.sha256").read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        if name == "judge.py" or name.endswith(("h02.npy", "h04.npy")):
            assert digest(PANEL / name) == expected
    assert digest(folder / "freeze.json") == receipt["search"][folder.name]
    lock = json.loads((folder / "freeze.json").read_text())
    assert digest(folder / "rounds.csv") == lock["tables"]["rounds.csv"]
    groups = {}
    for row in read(folder / "rounds.csv"):
        groups.setdefault(row["run"], []).append(row)

    def fetch(run):
        rows = groups[run]
        assert [int(r["round"]) for r in rows] == [1, 2, 3, 4]
        for row in rows:
            assert digest(folder / "predictions" / row["path"]) == row["sha256"]
        return decode(folder, PANEL / "public", rows)

    return fetch


def scalar(x):
    return round(float(x), 7)


def h02(fetch):
    a, x, n, p, chosen, feats = fetch("h02_31903_hybrid")
    b = np.load(PANEL / "sealed/h02.npy")
    _, xd, nd, pd, cd, _ = fetch("h02_31903_direct")
    k = 16
    q = n[k]["proposal"]
    assert q in chosen and q >= 0 and n[k]["gate"] == "pass"
    assert (chosen == cd).all() and (p == pd).all() and (x[k] == xd[k]).all()
    checks = [r["id"] for r in n if r["parent"] == k and r["source"] == "challenge"]
    cont = [r["id"] for r in nd if r["parent"] == k and r["source"] == "continue"]
    assert len(checks) == 2 and len(cont) == 1
    groups = {k: x[k], **{r: x[r] for r in checks}, cont[0]: xd[cont[0]]}
    labels = ["A", "B", f"p{q}"] + [f"n{i}_s{step}" for i in groups for step in range(32, 161, 32)]
    xyz = np.concatenate([np.stack((a, b, p[q])), *groups.values()])
    center = labels.index(f"n{k}_s160")
    i, j = np.array(np.triu_indices(len(a) - 6, k=4)) + 3
    dist = np.stack([norm(frame[i] - frame[j]) for frame in xyz])
    new = (dist[0] >= 0.83) & (dist <= 0.77)
    lost = (dist[0] <= 0.77) & (dist >= 0.83)
    changed = new | lost
    ref = changed[1]
    assert changed[2].sum() == feats[q, 2]
    for r in groups:
        rec = (nd if r in cont else n)[r]
        assert rec["contacts"] == changed[labels.index(f"n{r}_s160")].sum()
    # Post-hoc region identified by inspecting pairs at the nominated center.
    # h02 residue numbers are 3..416, unlike the zero-based array indices.
    patch = changed[center] & (i + 3 >= 285) & (i + 3 <= 290) & (j + 3 >= 308) & (j + 3 <= 313)
    assert patch.any() and ref.any()
    moving = squared_errors(a[None], b)[0] >= 0.15**2
    local = np.sqrt(squared_errors(xyz, b)[:, moving].mean(axis=1))
    kind, match, db = judge("h02", xyz)
    assert kind == "positive"
    da = rms(xyz, a)
    dc = rms(xyz, xyz[center])
    frames = []
    for t, tag in enumerate(labels):
        switched = changed[t]
        frames.append(
            dict(
                frame=tag,
                rms_A_nm=scalar(da[t]),
                rms_B_nm=scalar(db[t]),
                rms_center_nm=scalar(dc[t]),
                moving_B_nm=scalar(local[t]),
                match=int(match[t]),
                new=new[t].sum(),
                lost=lost[t].sum(),
                total=switched.sum(),
                shared_proposal=(switched & changed[2]).sum(),
                shared_center=(switched & changed[center]).sum(),
                shared_reference=(switched & ref).sum(),
                reference_pair_mae_nm=scalar(np.abs(dist[t, ref] - dist[1, ref]).mean()),
                patch_changes=(switched & patch).sum(),
                patch_mean_nm=scalar(dist[t, patch].mean()),
                patch_max_nm=scalar(dist[t, patch].max()),
                patch_min_nm=scalar(dist[t, patch].min()),
                retained=scalar((dist[t, dist[0] <= 0.77] <= 0.95).mean()),
            )
        )
    pairs = []
    for idx in np.flatnonzero(changed.any(0)):
        pairs.append(
            dict(
                i0=i[idx],
                j0=j[idx],
                residue_i=i[idx] + 3,
                residue_j=j[idx] + 3,
                direction="new" if new[:, idx].any() else "lost",
                in_B=int(ref[idx]),
                in_center=int(changed[center, idx]),
                in_patch=int(patch[idx]),
                A_edge=int(dist[0, idx] < 0.90),
                **{tag + "_nm": scalar(dist[t, idx]) for t, tag in enumerate(labels)},
            )
        )
    tails = []
    for r in groups:
        t = labels.index(f"n{r}_s160")
        window = changed[t - 2 : t + 1]
        stable = window.all(0)
        tails.append(
            dict(
                node=r,
                arm="direct" if r in cont else "hybrid",
                gate=(nd if r in cont else n)[r]["gate"],
                total96=window[0].sum(),
                total128=window[1].sum(),
                total160=window[2].sum(),
                any_change=window.any(0).sum(),
                same_all_three=stable.sum(),
                stable_center=(stable & changed[center]).sum(),
                stable_reference=(stable & ref).sum(),
                stable_patch=(stable & patch).sum(),
                matches=match[t - 2 : t + 1].sum(),
            )
        )
    near = []
    for r in n:
        if r["id"] % 8 >= 4 or r["root"] == n[k]["root"]:
            continue
        z = x[r["id"], -3:]
        dr = rms(z, xyz[center])
        near.append(
            dict(
                node=r["id"],
                root=r["root"],
                gate=r["gate"],
                tail_max_center_nm=scalar(dr.max()),
                near=int(dr.max() <= WIDTH),
                tail_match=int(judge("h02", z)[1].all()),
            )
        )
    return dict(h02_frames=frames, h02_pairs=pairs, h02_tails=tails, h02_others=near)


def concentration(a, pool):
    d = np.stack([rms(pool, ref) for ref in pool])
    assert np.allclose(d, d.T, atol=1e-8)
    np.fill_diagonal(d, np.inf)
    nn = d.min(axis=1)
    z = (align(pool, a) - a)[:, 3:-3].reshape(len(pool), -1)
    z /= np.linalg.norm(z, axis=1)[:, None]
    eigen = np.linalg.eigvalsh(z @ z.T) / len(pool)
    return dict(
        n=len(pool),
        close_points=(nn <= WIDTH).sum(),
        pairs=len(pool) * (len(pool) - 1) // 2,
        close_pairs=(d <= WIDTH).sum() // 2,
        median_nn_nm=scalar(np.median(nn)),
        principal_fraction=scalar(eigen[-1]),
        effective_directions=scalar(1 / (eigen @ eigen)),
    )


def h04(loaders):
    stats = []
    alarms = []
    logs = []
    for method, fetch in loaders.items():
        folder = EXT / ("domains-" + method)
        scores = {r["run"]: r for r in read(folder / "scores/discoveries.csv")}
        for seed in range(31901, 31907):
            for arm in ("direct", "hybrid"):
                run = f"h04_{seed}_{arm}"
                a, x, n, pool, chosen, feats = fetch(run)
                assert len(chosen) == 8 and np.min(chosen) >= 0 and len(pool) == 64
                pool = pool.astype(float)
                if arm == "direct":
                    previous = pool, chosen
                    for stage, p in [("raw", pool), ("selected", pool[chosen])]:
                        stats.append(
                            dict(method=method, seed=seed, stage=stage, **concentration(a, p))
                        )
                else:
                    assert np.array_equal(pool, previous[0]) and np.array_equal(chosen, previous[1])
                candidates = [r["id"] for r in n if r["id"] % 8 < 4 and r["gate"] == "pass"]
                pairs = []
                for k in candidates:
                    children = [r for r in n if r["parent"] == k and r["source"] == "challenge"]
                    if not children or any(r["gate"] != "pass" for r in children):
                        continue
                    assert len(children) == 2
                    center = x[k, -1]
                    for j in candidates:
                        roots = [n[o]["root"] for o in (k, j)]
                        if roots[0] == roots[1] or rms(x[j, -3:], center).max() > WIDTH:
                            continue
                        ids = [n[s]["proposal"] for s in roots]
                        u, v = [pool[pid] if pid >= 0 else a for pid in ids]
                        assert all(n[s]["parent"] == -1 for s in roots)
                        uv, uc, vc = rms(u, v), rms(u, center), rms(v, center)
                        pairs.append(
                            dict(
                                method=method,
                                seed=seed,
                                arm=arm,
                                node=k,
                                other=j,
                                root1=roots[0],
                                root2=roots[1],
                                p1=ids[0],
                                p2=ids[1],
                                start_nm=scalar(uv),
                                start1_center_nm=scalar(uc),
                                start2_center_nm=scalar(vc),
                                close=int(uv <= WIDTH),
                                both_inside=int(max(uc, vc) <= WIDTH),
                                other_outside=int(vc > WIDTH),
                                both_outside=int(min(uc, vc) > WIDTH),
                            )
                        )
                assert int(bool(pairs)) == int(scores[run]["alert"])
                alarms.extend(pairs)
                logs.append(
                    dict(
                        method=method,
                        seed=seed,
                        arm=arm,
                        alert=int(bool(pairs)),
                        nominees=len({r["node"] for r in pairs}),
                        pairs=len(pairs),
                        any_far_pair=int(any(not r["close"] for r in pairs)),
                        any_other_outside=int(any(r["other_outside"] for r in pairs)),
                        any_both_outside=int(any(r["both_outside"] for r in pairs)),
                    )
                )
    summary = []
    for m in METHODS:
        alert = [r for r in alarms if r["method"] == m]
        rows = [r for r in logs if r["method"] == m]
        for stage in ("raw", "selected"):
            group = [r for r in stats if r["method"] == m and r["stage"] == stage]
            summary.append(
                dict(
                    method=m,
                    stage=stage,
                    **{
                        key: sum(r[key] for r in group)
                        for key in ["n", "close_points", "pairs", "close_pairs"]
                    },
                    **{
                        "mean_" + key: scalar(np.mean([r[key] for r in group]))
                        for key in ["median_nn_nm", "principal_fraction", "effective_directions"]
                    },
                    **{
                        k: sum(r[k] for r in rows)
                        for k in [
                            "alert",
                            "nominees",
                            "any_far_pair",
                            "any_other_outside",
                            "any_both_outside",
                        ]
                    },
                    witness_pairs=len(alert),
                    unique_seed_starts=len(
                        {(r["seed"], *sorted([r["p1"], r["p2"]])) for r in alert}
                    ),
                    **{
                        k: sum(r[k] for r in alert)
                        for k in ["close", "both_inside", "other_outside", "both_outside"]
                    },
                )
            )
    return dict(h04_summary=summary, h04_seed=stats, h04_witnesses=alarms, h04_runs=logs)


def main(tag):
    if not __debug__ or not re.fullmatch("r[0-9]+", tag):
        raise ValueError("Run with assertions enabled and a fresh rNN identifier.")
    loaders = {m: data(m) for m in METHODS}
    tables = {**h02(loaders["selective"]), **h04(loaders)}
    root = HERE / "results/2026-12-30" / tag
    root.mkdir(parents=True, exist_ok=False)
    for name, rows in tables.items():
        with (root / (name + ".csv")).open("x", newline="") as fp:
            writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    print(len(tables), "tables written to", root)


if __name__ == "__main__":
    main(sys.argv[1])
