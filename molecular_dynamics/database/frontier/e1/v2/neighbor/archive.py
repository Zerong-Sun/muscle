"""Pack and independently recalculate the N02 results. NumPy only."""

from collections import defaultdict
from datetime import datetime
import csv
from hashlib import sha256
from io import BytesIO
import json
import math
from pathlib import Path
from statistics import median
import sys
from zipfile import ZipFile, ZIP_DEFLATED

import numpy as np

from run import HERE, jobs, ARMS, CASES, SEEDS, SETTINGS

DEST = HERE / "results/2026-12-29/E1/N02"
LIST = ("findBlockBounds", "sortBoxData", "computeSortKeys", "findBlocksWithInteractions")


def pack(src, path):
    path.mkdir(parents=True)
    seen = {}
    with ZipFile(path / "raw.zip", "x", ZIP_DEFLATED, compresslevel=4) as z:
        for f in sorted(src.rglob("*")):
            if not f.is_file():
                continue
            key = str(f.relative_to(src))
            if f.suffix == ".npy":
                a = np.load(f)
                key = "arrays/" + sha256(a.tobytes()).hexdigest() + ".npy"
                if key in seen:
                    assert seen[key] == sha256(f.read_bytes()).hexdigest()
                    continue
                seen[key] = sha256(f.read_bytes()).hexdigest()
            z.write(f, key)


def read(z, key):
    return json.loads(z.read(key))


def lines(z, key):
    return [json.loads(row) for row in z.read(key).splitlines()]


def payload(z, tag):
    a = np.load(BytesIO(z.read("arrays/" + tag + ".npy")), allow_pickle=False)
    assert a.dtype in (np.dtype("<f8"), np.dtype("<f4")) and np.isfinite(a).all()
    assert sha256(a.tobytes()).hexdigest() == tag
    return a.astype(float)


def collect(path):
    with ZipFile(path / "raw.zip") as z, np.load(path / "reference.npz") as actual:
        plan = read(z, "plan.json")
        assert plan["jobs"] == list(jobs()) and plan["settings"] == SETTINGS
        binaries = {
            file: h
            for h, file in (
                line.split() for line in (HERE / "build.sha256").read_text().splitlines()
            )
        }
        assert binaries == plan["generated"]
        rows = defaultdict(list)
        for file, h in plan["sources"].items():
            assert sha256((HERE.parents[4] / file).read_bytes()).hexdigest() == h, file
        refs = {}
        for row in read(z, "in/inputs.json"):
            key = row["case"], row["seed"]
            raw = z.read("in/" + row["file"])
            assert sha256(raw).hexdigest() == row["sha256"]
            with np.load(BytesIO(raw), allow_pickle=False) as f:
                tag = f"{key[0]}_{key[1]}_"
                obs = {k: actual[tag + k] for k in ("x", "u", "f", "wall_s")}
                assert all(np.isfinite(v).all() for v in obs.values())
                dx = np.max(np.abs(obs["x"] - f["x"]))
                assert dx < 1e-6
                rows["references"].append(
                    dict(
                        case=key[0],
                        seed=key[1],
                        prep_wall_s=row["wall_s"],
                        recheck_wall_s=float(obs["wall_s"]),
                        initial_shift_nm=dx,
                        force_relative_change=np.linalg.norm(obs["f"] - f["f"])
                        / np.linalg.norm(f["f"]),
                        potential_change_kj_mol=obs["u"] - f["u"],
                    )
                )
                refs[key] = dict(x=obs["x"], v=f["v"], f=obs["f"], u=obs["u"], **row)
        assert len(refs) == 6
        clocks = lines(z, "process.jsonl")
        loads = lines(z, "load.jsonl")
        assert loads and len(clocks) == len(plan["jobs"])
        rows["load"].extend(loads)
        blocks = {}
        for idx, (trial, job) in enumerate(zip(clocks, plan["jobs"])):
            assert trial["slot"] == idx and trial["rc"] == 0 and trial["wall_s"] > 0
            key = f"{idx:03d}/"
            meta = read(z, key + "meta.json")
            case, seed, arm = job["case"], job["seed"], job["arm"]
            ref = refs[case, seed]
            assert ref["system"] == meta["system"]
            assert meta["platform"]["DeviceName"] == "Apple M2 Pro"
            assert (
                meta["platform"]["Precision"] == "single"
                and meta["platform"]["UseCpuPme"] == "false"
            )
            assert meta["openmm"] == "8.6.1" and meta["n"] == len(ref["x"])
            h = meta["hashes"]
            x, v, f = (payload(z, h[k]) for k in "xvf")
            assert x.shape == v.shape == f.shape == (1 + job["steps"] // 100, meta["n"], 3)
            assert np.array_equal(x[0], ref["x"]) and np.array_equal(v[0], ref["v"])
            samples = meta["samples"]
            assert [s["step"] for s in samples] == list(range(0, job["steps"] + 1, 100))
            u = np.array([s["potential"] for s in samples])
            e = u + np.array([s["kinetic"] for s in samples])
            assert np.isfinite(e).all() and max(s["max_constraint_nm"] for s in samples) < 1e-5
            # The OpenMM probe emits an opening bracket before its first line.
            log = [r.removeprefix("[ ") for r in z.read(key + "log.txt").decode().splitlines()]
            assert f"N02,{arm},{meta['n']}" in log and f"V17 {meta['n']} 0 64" in log
            assert "V16 2,7,8,9,0,256 0" in log
            times = dict(setup_s=meta["setup_s"], write_s=meta["write_s"])
            for field in ("step_call_s", "sync_read_s"):
                times[field] = sum(s[field] for s in samples)
            tag = dict(slot=idx, **job)
            rows["profile"].append(
                dict(**trial, **job, **times, residual_s=trial["wall_s"] - sum(times.values()))
            )
            if job["kind"] == "audit":
                probe(rows, tag, log, plan["timebase"])
            else:
                blocks[case, seed, arm] = (
                    idx,
                    trial["wall_s"],
                    h,
                    u,
                    max(s["max_constraint_nm"] for s in samples),
                )
        for case in CASES:
            for seed in SEEDS:
                _, btime, bh, bu, _ = blocks[case, seed, "base"]
                ref = refs[case, seed]
                bf = payload(z, bh["f"])
                bx = payload(z, bh["x"])
                for arm in ARMS:
                    idx, wall, h, u, err = blocks[case, seed, arm]
                    f, x = payload(z, h["f"]), payload(z, h["x"])
                    same = (x == bx).all(axis=(1, 2))
                    assert same[0]
                    df = f[same] - bf[same]
                    rows["accuracy"].append(
                        dict(
                            slot=idx,
                            case=case,
                            seed=seed,
                            arm=arm,
                            wall_s=wall,
                            saving_pct=100 * (1 - wall / btime),
                            same_frames=int(same.sum()),
                            same_velocities=int(h["v"] == bh["v"]),
                            same_forces=int(h["f"] == bh["f"]),
                            relative_force_vs_base=np.linalg.norm(df) / np.linalg.norm(bf[same]),
                            max_component_vs_base=np.abs(df).max(),
                            max_dU_vs_base_kj_mol=np.abs((u - bu)[same]).max(),
                            t0_force_vs_ref=np.linalg.norm(f[0] - ref["f"])
                            / np.linalg.norm(ref["f"]),
                            t0_dU_vs_ref_kj_mol=u[0] - float(ref["u"]),
                            peak_constraint_nm=err,
                        )
                    )
    return rows


def probe(rows, tag, log, timebase):
    names = (
        "iteration",
        "tiles",
        "exception_tiles",
        "sentinels",
        "within",
        "hits",
        "misses",
        "duplicate_hits",
        "duplicate_slots",
    )
    kernels = defaultdict(list)
    info = defaultdict(list)
    for line in log:
        k, *fields = line.split(",")
        if k == "K":
            name, a, b = fields
            assert int(b) >= int(a)
            kernels[name].append((int(b) - int(a)) * timebase[0] / timebase[1] / 1000)
        if k in ("Q", "R", "T", "LIST"):
            info[k].append(list(map(int, fields)))
    assert [r[0] for r in info["LIST"]] == [0, 4, 9, 30, 49, 79]
    for entry in info["LIST"]:
        assert entry[-3:] == [0, 0, 0] and len(entry) == len(names)
        rows["coverage"].append(dict(**tag, **dict(zip(names, entry))))
    n = len(info["T"])
    assert n == len(info["Q"]) == len(info["R"]) >= tag["steps"] + 2
    assert all(len(kernels[k]) == n for k in (*LIST, "computeNonbonded"))
    rebuilt, fallback, writes, tiles, retries = 0, 0, 0, [], 0
    for j, (q, r, t) in enumerate(zip(info["Q"], info["R"], info["T"])):
        forced, update = q[0], r[0]
        assert forced <= update and update in (0, 1) and forced in (0, 1)
        if t[0] > t[1]:
            retries += 1
            continue
        rebuilt += update
        fallback += update - forced
        writes += update * t[0]
        tiles.append(t[0])
        rows["updates"].append(
            dict(
                slot=tag["slot"],
                pass_index=j,
                forced=forced,
                rebuilt=update,
                tiles=t[0],
                neighbor_us=sum(kernels[k][j] for k in LIST),
                fill_us=kernels["findBlocksWithInteractions"][j],
                direct_us=kernels["computeNonbonded"][j],
            )
        )
    for r in info["LIST"]:
        expected = 2685 if tag["case"] == "water" else 11469
        assert r[4] - r[5] == expected
    assert n - retries == tag["steps"] + 2 and len(tiles) == n - retries
    count = sum(r[-4] for r in info["LIST"])
    rows["diagnosis"].append(
        dict(
            **tag,
            force_calls=n,
            retries=retries,
            rebuilds=rebuilt,
            movement_rebuilds=fallback,
            mean_tiles=sum(tiles) / len(tiles),
            written_tiles=writes,
            tile_index_bytes=writes * (4 + 32 * 2),
            hits=count,
            neighbor_us_per_step=sum(sum(kernels[k]) for k in LIST) / tag["steps"],
            fill_us_per_step=sum(kernels["findBlocksWithInteractions"]) / tag["steps"],
            direct_us_per_step=sum(kernels["computeNonbonded"]) / tag["steps"],
        )
    )


def report(rows):
    for case in CASES:
        for arm in ARMS:
            batch = [r for r in rows["accuracy"] if r["case"] == case and r["arm"] == arm]
            x = [r["saving_pct"] for r in batch]
            assert len(batch) == 3
            rows["summary"].append(
                dict(
                    case=case,
                    arm=arm,
                    faster=sum(v > 0 for v in x),
                    min_pct=min(x),
                    median_pct=median(x),
                    max_pct=max(x),
                    wall_s=sum(r["wall_s"] for r in batch),
                    same_frames=sum(r["same_frames"] for r in batch),
                    same_f_trials=sum(r["same_forces"] for r in batch),
                    max_relative_force=max(r["relative_force_vs_base"] for r in batch),
                    max_abs_dU=max(r["max_dU_vs_base_kj_mol"] for r in batch),
                    max_t0_force_vs_ref=max(r["t0_force_vs_ref"] for r in batch),
                    max_abs_t0_dU_vs_ref=max(abs(r["t0_dU_vs_ref_kj_mol"]) for r in batch),
                )
            )


def audit_failure():
    failed = DEST.with_name("N02a")
    with ZipFile(failed / "raw.zip") as z:
        plan = read(z, "plan.json")
        assert plan["generated"] == {
            f: h
            for h, f in (
                line.split() for line in (failed / "build.sha256").read_text().splitlines()
            )
        }
        assert (
            sha256((failed / "patch.py").read_bytes()).hexdigest()
            == plan["sources"]["database/frontier/e1/v2/neighbor/patch.py"]
        )
        assert "AssertionError: []" in z.read("failure.log").decode()
        log = z.read("000/log.txt").decode().splitlines()
        assert sum(line.startswith("K,computeNonbonded,") for line in log) == 102
        assert not any(line.startswith(("LIST,", "K,findBlocksWithInteractions,")) for line in log)
        [trial] = lines(z, "process.jsonl")
        assert trial["slot"] == trial["rc"] == 0 and trial["wall_s"] > 0
        print("N02a reproduced missing list records.")


def audit_guard(guard):
    records = [json.loads(s) for s in guard.read_text().splitlines()]
    assert records[0]["phase"] == "before" and records[-1]["phase"] == "end"
    assert not records[-1]["overlap"] and records[-1]["rc"] == 0
    assert all(row["foreign"] == 0 for row in records[:-1])
    assert all(row["phase"] == "run" for row in records[1:-1])
    with ZipFile(DEST / "raw.zip") as z:
        ledger = lines(z, "process.jsonl")
    times = [datetime.fromisoformat(r["time"]) for r in records]
    assert times == sorted(times)
    assert times[0] <= datetime.fromisoformat(ledger[0]["start"])
    assert times[-1] >= datetime.fromisoformat(ledger[-1]["end"])
    assert all(
        any(r["own"] and job["start"] <= r["time"] <= job["end"] for r in records[1:-1])
        for job in ledger
    )
    print("N02 guard:", len(records) - 2, "run samples, no external compute client.")


def verify(path, create):
    rows = collect(path)
    report(rows)
    for name, table in rows.items():
        file = path / (name + ".csv")
        keys = list(dict.fromkeys(k for r in table for k in r))
        if create:
            with file.open("x", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=keys, lineterminator="\n")
                writer.writeheader()
                writer.writerows(table)
        else:
            with file.open() as f:
                reader = csv.DictReader(f)
                saved = list(reader)
                assert reader.fieldnames == keys and len(saved) == len(table)
            for row, target in zip(table, saved):
                for k in keys:
                    x = row.get(k, "")
                    if isinstance(x, (float, np.floating)):
                        assert math.isfinite(x) and math.isclose(
                            x, float(target[k]), abs_tol=1e-12, rel_tol=1e-9
                        )
                    else:
                        assert str(x) == target[k]
        print(name, len(table))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not use -O")
    if len(sys.argv) == 1 or (len(sys.argv) == 3 and sys.argv[1] == "--guard"):
        verify(DEST, False)
        audit_failure()
        guard = (
            Path(sys.argv[2])
            if len(sys.argv) > 1
            else HERE.parent / "results/2026-12-29/E1/exclusive/N02.jsonl"
        )
        if guard.is_file() or len(sys.argv) > 1:
            audit_guard(guard)
        else:
            print("No external guard file. Recomputed arrays and timings only.")
    elif len(sys.argv) == 4 and sys.argv[1] == "--pack":
        root = Path(sys.argv[3])
        from reference import reference

        pack(Path(sys.argv[2]), root)
        reference(Path(sys.argv[2]), root)
        verify(root, True)
    else:
        raise SystemExit("archive.py [--guard FILE | --pack INPUT NEW_DIRECTORY]")
