"""Join frozen ledgers after scoring. No propagation or additional launches."""

import csv
import importlib
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from stage import HERE, OLD, PANELS, sha

sys.path.insert(0, str(OLD))
sys.path.append(str(HERE.parent / "v2"))
from model import align, rms  # noqa: E402
from readback import decode, read  # noqa: E402

sys.path.append(str(HERE.parent / "v3"))
sys.path.append(str(HERE / "crystal"))
D = HERE / "results/2026-12-30"
V3 = HERE.parent / "v3/results/2026-12-29"
ARCHIVE = {
    "domains": V3 / "extension/domains-selective",
    "heldout": V3 / "development/last-selective",
    "experimental": V3 / "blind/experimental-selective",
    "trajectory": V3 / "blind/trajectory-selective",
}


def batches(blind=True):
    for p, d in ARCHIVE.items():
        if any((D / "development").glob(p + "-*/freeze.json")):
            yield "development", p, "selective", d
    for split in ["development"] + (["blind", "extension"] if blind else []):
        for name in sorted((D / split).glob("*-*/scores/audit.json")):
            folder = name.parent.parent
            p, m = folder.name.split("-")
            yield split, p, m, folder


def group(rows, *keys):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[k] for k in keys)].append(row)
    return groups


def totals(rows, keys):
    return {key: sum(int(row[key] or 0) for row in rows) for key in keys.split()}


def snapshots(out, meta, run, record, frames, nodes, pool, a, key, judge):
    k = int(record["node"])
    others = [
        int(x) for x in record["other_nodes"].split() if judge(key, frames[int(x), -3:])[1].all()
    ]
    j = min(others)
    r, s = nodes[k]["root"], nodes[j]["root"]

    def start(i):
        return pool[nodes[i]["proposal"]].astype(float) if nodes[i]["proposal"] >= 0 else a

    u, v = start(r), start(s)
    center = frames[k, -1]
    path = out / f"{meta['panel']}-{meta['method']}-{run}-{k}.pdb"
    snaps = [("input_A", None, 0, a), ("root1", r, 0, u), ("root2", s, 0, v)]
    for role, i in [
        ("nominee", k),
        ("check1", int(record["launch1"])),
        ("check2", int(record["launch2"])),
        ("independent", j),
    ]:
        snaps.extend((role, i, 32 * step, xyz) for step, xyz in enumerate(frames[i, -3:], 3))
    rows = []
    with path.open("x") as f:
        f.write("REMARK 900 SEPARATE CA SNAPSHOTS ONLY. INDICES START AT 1. UNITS ANGSTROM.\n")
        for n, (role, i, step, x) in enumerate(snaps, 1):
            _, match, err = judge(key, x[None])
            if n > 3:
                assert match[0] and nodes[i]["gate"] == "pass"
            rows.append(
                dict(
                    **meta,
                    run=run,
                    file=path.name,
                    model=n,
                    role=role,
                    node=i,
                    local_step=step,
                    rms_A_nm=rms(x, a),
                    rms_B_nm=err[0],
                    match_B=int(match[0]),
                    rms_center_nm=rms(x, center),
                    roots_nm=rms(u, v),
                )
            )
            f.write(f"MODEL     {n:4d}\n")
            for z, (xx, yy, zz) in enumerate(10 * x, 1):
                f.write(
                    f"ATOM  {z:5d}  CA  UNK A{z:4d}    "
                    f"{xx:8.3f}{yy:8.3f}{zz:8.3f}  1.00  0.00           C  \n"
                )
            f.write("ENDMDL\n")
        f.write("END\n")
    return rows


def matched(folder, meta, records, out, tables):
    panel = PANELS[meta["panel"]]
    judge = importlib.import_module(panel.name + ".judge").judge
    rounds = group(read(folder / "rounds.csv"), "run")
    for (run,), items in group([x for x in records if x["tail_match"] == "1"], "run").items():
        a, frames, nodes, pool, _, _ = decode(folder, panel / "public", rounds[(run,)])
        for x in items:
            launches = [int(x["launch1"]), int(x["launch2"])]
            check = {}
            for i, j in enumerate(launches, 1):
                tail = frames[j, -3:]
                check[f"check{i}_min_A_nm"] = rms(tail, a).min()
                check[f"check{i}_match_B"] = int(judge(x["case"], tail)[1].all())
            tables["matched"].append(dict(**meta, **x, **check))
            if x["status"] == "confirmed":
                tables["models"].extend(
                    snapshots(out, meta, run, x, frames, nodes, pool, a, x["case"], judge)
                )


def pools(folder, panel, meta, tables):
    refs = read(folder / "scores/reference_gate.csv")
    location = PANELS[panel]
    judge = importlib.import_module(location.name + ".judge")
    jobs = group(read(folder / "scores/discoveries.csv"), "case", "arm")
    for case in refs:
        key = case["case"]
        a = np.load(location / "public" / (key + ".npy"))
        b = np.load(location / "sealed" / (key + ".npy"))
        raw, idx = [], []
        for row in jobs[(key, "direct")]:
            name = row["run"] + "_1.npz"
            with np.load(folder / "predictions" / name) as data:
                pick = data["selected"]
                selected = data["pool"][pick[pick >= 0]].astype(float)
                q = len(selected)
                distances = np.stack([rms(selected, x) for x in selected]) + np.eye(q) * 10
                change = (align(selected, a) - a)[:, 3:-3].reshape(q, -1)
                change /= np.linalg.norm(change, axis=1)[:, None]
                tables["diversity"].append(
                    dict(
                        **meta,
                        case=key,
                        kind=case["kind"],
                        seed=row["seed"],
                        selected=q,
                        nearest_nm=distances.min(),
                        near_points=(distances.min(axis=1) <= 0.1).sum(),
                        near_pairs=(distances <= 0.1).sum() // 2,
                        main_axis_fraction=np.linalg.eigvalsh(change @ change.T)[-1] / q,
                    )
                )
                start = len(raw)
                raw.extend(data["pool"])
                idx.extend(start + j for j in data["selected"] if j >= 0)
                with np.load(folder / "predictions" / name.replace("_direct", "_hybrid")) as same:
                    for field in ("pool", "selected"):
                        assert np.array_equal(data[field], same[field])
        x = np.asarray(raw, dtype=float)
        assert len(x) == 384
        label, match, err = judge.judge(key, x)
        assert label == case["kind"]
        if label != "positive":
            continue
        assert sum(int(r["raw_match"]) for r in jobs[(key, "direct")]) == match.sum()
        delta = judge.squared_errors(a[None], b)[0]
        mobile = delta >= 0.15**2
        local = np.sqrt(judge.squared_errors(x, b)[:, mobile].mean(axis=1) / delta[mobile].mean())
        closer = err**2 < judge.squared_errors(x, a).mean(axis=1)
        near = err <= 0.14
        assert np.array_equal(match, near & closer & (local <= 0.60))
        change = (align(x, a) - a)[:, 3:-3].reshape(len(x), -1)
        goal = (align(b, a) - a)[3:-3].ravel()
        cosine = (change @ goal) / (np.linalg.norm(change, axis=1) * np.linalg.norm(goal))
        yield dict(
            case=key,
            n=len(a),
            rms_AB_nm=case["rmsd_AB_nm"],
            moving=mobile.sum(),
            offered=len(raw),
            selected=len(idx),
            near_B=near.sum(),
            closer_B=closer.sum(),
            mobile_ok=(local <= 0.60).sum(),
            both_distances=(near & closer).sum(),
            matched=match.sum(),
            selected_match=match[idx].sum(),
            min_B_nm=err.min(),
            min_mobile_ratio=local.min(),
            max_cosine=cosine.max(),
            selected_max_cosine=cosine[idx].max(),
        )


def gather(out, blind=True):

    out.mkdir(parents=True)
    tables = defaultdict(list)
    for split, panel, method, folder in batches(blind):
        meta = dict(split=split, panel=panel, method=method)
        info = json.loads((folder / "freeze.json").read_text())
        src = os.path.relpath(folder, HERE)
        scores = folder / "scores"
        rows = read(scores / "discoveries.csv")
        assert len(rows) == 30 * len(info["inputs"]) and all(
            int(x["exposure_steps"]) == 5120 for x in rows
        )
        for file in ["summary", "discoveries", "reference_gate"]:
            tables["intervals" if file == "summary" else file].extend(
                dict(**meta, source=src, **x) for x in read(scores / (file + ".csv"))
            )
        tables["coverage"].extend(dict(**meta, **r) for r in pools(folder, panel, meta, tables))
        trace = folder / "diagnostic/geometric.csv"
        tails = [x for x in read(trace) if x["hit_last3"] == "1"] if trace.exists() else []
        assert len(tails) == totals(rows, "geometric_tails")["geometric_tails"]
        tables["tails"].extend(dict(**meta, **x) for x in tails)
        matched(folder, meta, read(scores / "validation.csv"), out, tables)
        for (basis, limit, arm, kind), items in group(
            read(scores / "budget.csv"), "basis", "limit", "arm", "kind"
        ).items():
            tables["budget"].append(
                dict(
                    **meta,
                    basis=basis,
                    limit=limit,
                    arm=arm,
                    kind=kind,
                    runs=len(items),
                    complete=sum(x["rounds"] == "4" for x in items),
                    **totals(items, "rounds nominations both_pass confirmed alert"),
                )
            )
        for (kind, arm), items in group(rows, "kind", "arm").items():
            tables["by_arm"].append(
                dict(
                    **meta,
                    kind=kind,
                    arm=arm,
                    runs=len(items),
                    **totals(
                        items,
                        "raw_n raw_match valid_raw_match selected_match "
                        "geometric_frames geometric_tails eligible nominated nominated_match "
                        "passed_launches both_pass rejected independent_repeat "
                        "unassigned confirmed alert censored",
                    ),
                    cpu_s=sum(float(x["cpu_s"]) for x in items),
                    wall_s=sum(float(x["wall_s"]) for x in items),
                )
            )
        positives = [x for x in rows if x["kind"] == "positive"]
        controls = [x for x in rows if x["kind"] == "control"]
        raw = [x for x in positives if x["arm"] == "direct"]
        tables["summary"].append(
            dict(
                **meta,
                reused=int(folder in ARCHIVE.values()),
                runs=len(rows),
                positive_cases=len(positives) // 30,
                control_cases=len(controls) // 30,
                **totals(raw, "raw_n raw_match selected_match"),
                **totals(positives, "geometric_tails nominated_match confirmed"),
                cases_found=" ".join(
                    sorted({x["case"] for x in positives if x["confirmed"] == "1"})
                ),
                **totals(controls, "alert"),
                cases_alerted=" ".join(sorted({x["case"] for x in controls if x["alert"] == "1"})),
                **totals(rows, "nominated both_pass independent_repeat exposure_steps"),
                cpu_s=round(sum(float(x["cpu_s"]) for x in rows), 4),
                wall_s=round(info["wall_s"], 4),
                source=src,
                receipt=sha(folder / "freeze.json"),
            )
        )
    for name, rows in tables.items():
        if not rows:
            continue
        with (out / (name + ".csv")).open("x", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print(
        len(tables["discoveries"]),
        "indexed runs,",
        len(tables["models"]) // 15,
        "confirmed nominations",
    )


if __name__ == "__main__":
    gather(Path(sys.argv[1]))
