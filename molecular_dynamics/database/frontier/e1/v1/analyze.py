"""Recompute all schedule tables offline. Only process wall times are additive."""

import csv
import json
import math
import sys
from collections import defaultdict
from datetime import datetime
from hashlib import sha256
from io import BytesIO, StringIO
from pathlib import Path
from statistics import median
from zipfile import ZipFile

import explicit
import extended
import fixed
import mirror
import numpy as np
from aggregate import aggregate
from campaign import HERE, MD, PLAN, digest, schedule
from metrics import PRIMARY, evaluate

ARCH = HERE / "results/2026-12-29/E1"
STAGES = ["S01", "S02", "S03", "S04", "S05", "S06", "S07"]
R = 0.00831446261815324


def read_npz(z, name):
    with np.load(BytesIO(z.read(name)), allow_pickle=False) as f:
        return dict(f)


def lines(z, key):
    return list(map(json.loads, z.read(key).splitlines()))


def profile(z, stage, tables):
    plan = json.loads(z.read("plan.json"))
    assert plan["stage"] == stage
    expected = (
        mirror.jobs()
        if stage == "S07"
        else extended.jobs()
        if stage == "S06"
        else fixed.jobs()
        if stage == "S03"
        else explicit.jobs(stage)
        if stage in ("S04", "S05")
        else schedule(stage)
    )
    assert plan["jobs"] == list(expected)
    if stage == "S06":
        assert plan["config"] == extended.CFG
        for name in PLAN["domains"]:
            assert sha256(z.read(name + ".npz")).hexdigest() == plan["inputs"][name]
    for rel, h in plan["sources"].items():
        assert digest(MD / rel) == h, rel
    if "plugins" in plan:
        for line in (HERE / "build/measured.sha256").read_text().splitlines():
            h, file = line.split()
            assert plan["plugins"][file] == h
        assert plan["plugins"]["rect/green.bin"] in (HERE / "build/generated.sha256").read_text()
    samples = lines(z, "load.jsonl")
    assert samples and all("unavailable" not in r for r in samples)
    tables["load"] += [dict(stage=stage, **r) for r in samples]
    wallrows = lines(z, "process.jsonl")
    assert len(wallrows) == (4 if stage == "S02" else len(plan["jobs"]))
    if stage == "S03":
        frozen = lines(z, "freeze.jsonl")
        assert [r["domain"] for r in frozen] == list(PLAN["domains"])
        for r in frozen:
            assert not r["rc"] and sha256(z.read(r["domain"] + ".npz")).hexdigest() == r["sha"]
            tables["profile"].append(
                dict(
                    stage=stage,
                    domain=r["domain"],
                    mode="freeze",
                    engine="stock",
                    slot=r["domain"],
                    replicas=0,
                    wall_s=r["wall_s"],
                    start=r["start"],
                    end=r["end"],
                    rc=0,
                )
            )
    for slot, w in enumerate(wallrows):
        job = plan["jobs"][slot]
        name, engine, mode = (job[k] for k in ("domain", "engine", "mode"))
        key = f"{slot:03d}"
        assert w["slot"] == slot and w["wall_s"] > 0
        assert (w["rc"] != 0) == (stage == "S02" and slot == 3)
        start = datetime.fromisoformat(w["start"])
        assert abs((datetime.fromisoformat(w["end"]) - start).total_seconds() - w["wall_s"]) < 0.1
        sample = min(
            samples, key=lambda r: abs((datetime.fromisoformat(r["time"]) - start).total_seconds())
        )
        info = dict(
            stage=stage,
            **w,
            domain=name,
            engine=engine,
            mode=mode,
            block=job["block"],
            seeds=" ".join(map(str, job["seeds"])),
            die_max_C=sample["die_max_C"],
            gpu_pct=sample["gpu_pct"],
            other_v17=sample["other_v17"],
        )
        tables["profile"].append(info)
        log = z.read(key + "/log.txt").decode()
        if w["rc"]:
            assert "Writeback experiment does not support checkpoints" in log
            info.update(replicas=0)
            continue
        meta = json.loads(z.read(key + "/meta.json"))
        assert (meta["domain"], meta["mode"], meta["engine"]) == (name, mode, PLAN["openmm"])
        assert meta["platform"]["DeviceName"] == PLAN["device"]
        assert (
            meta["platform"]["Precision"] == "single" and meta["platform"]["UseCpuPme"] == "false"
        )
        if engine == "v16":
            assert "V16 2,7,8,9,0,256 0" in log and "V14 5 42 40 36" in log
        if engine == "loop":
            assert "BCC rect 32 30 24 0.7 " in log
        rows = meta["replicas"]
        info.update(
            n=meta["n"],
            replicas=len(job["seeds"]),
            setup_s=meta["setup_s"],
            prepare_s=meta["prepare_s"],
            drain_s=meta["drain_s"],
        )
        if stage == "S05":
            continue
        assert [r["seed"] for r in rows] == job["seeds"]
        for k in [
            "reset_s",
            "init_s",
            "thermal_s",
            "step_call_s",
            "sync_read_s",
            "check_s",
            "write_s",
        ]:
            info[k] = sum(r[k] for r in rows)
            assert info[k] >= 0
        info["other_s"] = w["wall_s"] - sum(
            v
            for k, v in info.items()
            if k.endswith("_s") and k != "wall_s" and (k != "write_s" or mode in ("cold", "repeat"))
        )
        assert info["other_s"] >= 0


def runs(z, stage, tables, refs):
    groups = defaultdict(list)
    cfg = extended.CFG if stage == "S06" else PLAN["S01" if stage in ("S01", "S03") else "S02"]
    nf = cfg["production_steps"] // cfg["stride"]
    for row in tables["profile"]:
        if row["stage"] != stage or row["rc"] or row["mode"] == "freeze":
            continue
        slot = row["slot"]
        name, mode = row["domain"], row["mode"]
        meta = json.loads(z.read(f"{slot:03d}/meta.json"))
        group = (name, row["engine"], row["block"], mode)
        constraint = read_npz(z, name + "-constraints.npz")
        i, j, r = [constraint[k] for k in ("i", "j", "r")]
        assert row["n"] == PLAN["domains"].get(name, 8867)
        for rep in meta["replicas"]:
            seed = rep["seed"]
            assert rep["rng"] == (None if name == "villin" else seed + 100000)
            if stage in ("S03", "S06"):
                x = read_npz(z, name + ".npz")["xyz"]
                assert sha256(x.astype("<f8").tobytes()).hexdigest() == rep["start"]["x"]
            assert rep["dof"] == 3 * row["n"] - len(i) - 3
            xyz = read_npz(z, rep["xyz_sha"] + ".npz")["xyz"].astype("<f8")
            assert xyz.shape == (nf, row["n"], 3) and np.isfinite(xyz).all()
            assert sha256(xyz.tobytes()).hexdigest() == rep["xyz_sha"]
            obs = np.array(rep["observations"])
            assert obs.shape == (nf, 3) and np.isfinite(obs).all()
            err = np.abs(np.linalg.norm(xyz[:, i] - xyz[:, j], axis=-1) - r).max(1)
            assert max(err) <= PLAN["max_constraint_nm"]
            np.testing.assert_allclose(err, obs[:, 2], atol=1.0e-12, rtol=0)
            kelvin = obs[:, 1] * 2 / (rep["dof"] * R)
            ca = xyz[:, refs[name + "_ca"]]
            groups[group].append((row, rep, ca))
            tables["replicas"].append(
                dict(
                    stage=stage,
                    domain=name,
                    engine=row["engine"],
                    block=row["block"],
                    mode=mode,
                    slot=slot,
                    seed=seed,
                    rng=rep["rng"],
                    frames=nf,
                    pre_steps=cfg["thermal_steps"],
                    production_steps=cfg["production_steps"],
                    stride=cfg["stride"],
                    mean_T_K=kelvin.mean(),
                    sd_T_K=kelvin.std(ddof=1),
                    min_T_K=min(kelvin),
                    max_T_K=max(kelvin),
                    max_constraint_nm=max(err),
                    initial_x=rep["start"]["x"],
                    warm_x=rep["warm"]["x"],
                    xyz_sha=rep["xyz_sha"],
                )
            )
    return groups


def compare(stage, tables, refs, groups):
    prep = {
        r["domain"]: r["wall_s"]
        for r in tables["profile"]
        if r["stage"] == ("S03" if stage == "S06" else stage) and r["mode"] == "freeze"
    }
    for (name, engine, block, mode), items in groups.items():
        if mode == "repeat":
            continue
        assert len(items) == 2
        assert len({rep["start"]["v"] for _, rep, _ in items}) == 2
        assert len({rep["warm"]["x"] for _, rep, _ in items}) == 2
        assert len({rep["xyz_sha"] for _, rep, _ in items}) == 2
        frames = np.concatenate([x for _, _, x in sorted(items, key=lambda v: v[1]["seed"])])
        stats = evaluate(
            refs[name + "_initial"], frames, np.ones(len(frames)), refs[name + "_refs"]
        )[0]
        quality = {prefix + k: stats[prefix + k] for k in PRIMARY for prefix in ("", "ref_")}
        tables["quality"].append(
            dict(
                stage=stage,
                domain=name,
                engine=engine,
                block=block,
                mode=mode,
                frames=len(frames),
                diagnostic_only=int(stage == "S02"),
                **quality,
                pass_all=stats["pass_all"],
            )
        )
        if mode == "cold":
            continue
        cold = groups[name, engine, block, "cold"]
        assert [rep["seed"] for _, rep, _ in items] == [rep["seed"] for _, rep, _ in cold[::-1]]
        matches = []
        for control, other in zip(cold, items[::-1], strict=True):
            for alt in [other] + [
                v
                for v in groups.get((name, engine, block, "repeat"), [])
                if v[1]["seed"] == control[1]["seed"]
            ]:
                _, a, ca = control
                target, b, cb = alt
                facts = {
                    phase + "_" + k: int(a[phase][k] == b[phase][k])
                    for phase in ("start", "warm")
                    for k in ("x", "v", "f")
                }
                same = int(a["xyz_sha"] == b["xyz_sha"])
                assert not same or np.array_equal(ca, cb)
                delta = abs(np.array(a["observations"]) - np.array(b["observations"])).max(axis=0)
                match = int(all(facts.values()) and same)
                tables["isolation"].append(
                    dict(
                        stage=stage,
                        domain=name,
                        engine=engine,
                        block=block,
                        mode=target["mode"],
                        seed=a["seed"],
                        **facts,
                        xyz=same,
                        all_hashes=match,
                        max_dca_nm=np.abs(ca - cb).max(),
                        max_dU_kj_mol=delta[0],
                        max_dK_kj_mol=delta[1],
                    )
                )
                if target["mode"] == mode:
                    matches.append(match)
        a = sum(v[0]["wall_s"] for v in cold)
        b = items[0][0]["wall_s"]
        share = prep.get(name, 0) / (1 if stage == "S06" else PLAN["S01"]["rounds"])
        tables["pairs"].append(
            dict(
                stage=stage,
                domain=name,
                engine=engine,
                block=block,
                mode=mode,
                first="cold" if cold[0][0]["slot"] < items[0][0]["slot"] else mode,
                cold_pair_s=a,
                batch_s=b,
                common_prep_s=share,
                cold_per_job_s=(a + share) / 2,
                batch_per_job_s=(b + share) / 2,
                saving_pct=100 * (a - b) / (a + share),
                after_prep_pct=100 * (1 - b / a),
                matched=sum(matches),
                pass_all=stats["pass_all"],
            )
        )


def trace(z, tables):
    for idx, job in enumerate(explicit.jobs("S05")):
        (seed,) = job["seeds"]
        key = f"{idx:03d}"
        loop = list(csv.DictReader(StringIO(z.read(key + "/trace.csv").decode())))
        vfile = explicit.DIAG / f"v16/ns_{seed}_large_large_{seed}.csv"
        with vfile.open() as f:
            v16 = list(csv.DictReader(f))[: len(loop)]
        assert len(loop) == len(v16) == 2 * explicit.LONG_PS + 1
        assert loop[0]["xv_sha256"] == v16[0]["xv_sha256"]
        ca = read_npz(z, key + "/ca.npz")["xyz"]
        assert ca.shape == (len(loop), 35, 3) and np.isfinite(ca).all()
        for arm, values in [("v16", v16), ("loop", loop)]:
            t = np.array([float(r["ps"]) for r in values])
            np.testing.assert_array_equal(t, np.arange(len(loop)) / 2)
            e = np.array(
                [
                    float(r["total_kJ_mol"])
                    if arm == "v16"
                    else float(r["potential"]) + float(r["kinetic"])
                    for r in values
                ]
            )
            assert np.isfinite(e).all()
            slope, intercept = np.polyfit(t, e, 1)
            peak = max(float(r["max_constraint_nm"]) for r in values)
            assert peak <= PLAN["max_constraint_nm"]
            tables["drift"].append(
                dict(
                    engine=arm,
                    seed=seed,
                    ps=t[-1],
                    points=len(t),
                    delta_E_kj_mol=e[-1] - e[0],
                    slope_kj_mol_ps=slope,
                    residual_rms_kj_mol=np.sqrt(np.mean((e - intercept - slope * t) ** 2)),
                    peak_constraint_nm=peak,
                    xv_start=values[0]["xv_sha256"],
                )
            )


def summarize(tables):
    cases = defaultdict(list)
    for r in tables["pairs"]:
        cases[r["stage"], r["domain"], r["engine"]].append(r)
    for (stage, name, engine), rs in cases.items():
        if stage == "S02":
            continue
        x = [r["saving_pct"] for r in rs]
        temp = [
            r["mean_T_K"]
            for r in tables["replicas"]
            if (r["stage"], r["domain"], r["engine"]) == (stage, name, engine)
            and r["mode"] == rs[0]["mode"]
        ]
        row = dict(
            stage=stage,
            domain=name,
            engine=engine,
            blocks=len(x),
            faster=sum(v > 0 for v in x),
            min_pct=min(x),
            median_pct=median(x),
            max_pct=max(x),
            matched=sum(r["matched"] for r in rs),
            replicas=len(temp),
            mean_T_K=np.mean(temp),
            min_mean_T_K=min(temp),
            max_mean_T_K=max(temp),
            quality_pass=sum(r["pass_all"] for r in rs),
        )
        for key in PRIMARY:
            vals = [
                r[key]
                for r in tables["quality"]
                if r["mode"] == rs[0]["mode"]
                and (r["stage"], r["domain"], r["engine"]) == (stage, name, engine)
            ]
            for fn in [min, max]:
                row[fn.__name__ + "_" + key] = fn(vals)
        tables["systems"].append(row)
    for stage in sorted(set(r["stage"] for r in tables["profile"])):
        rs = [r for r in tables["profile"] if r["stage"] == stage]
        loads = [r for r in tables["load"] if r["stage"] == stage]
        tables["costs"].append(
            dict(
                stage=stage,
                processes=len(rs),
                failed=sum(r["rc"] != 0 for r in rs),
                replicas=sum(r["replicas"] for r in rs),
                wall_s=sum(r["wall_s"] for r in rs),
                samples=len(loads),
                die_min_C=min(r["die_max_C"] for r in loads),
                die_max_C=max(r["die_max_C"] for r in loads),
                median_gpu_pct=median(r["gpu_pct"] for r in loads),
                v17_min=min(r["other_v17"] for r in loads),
                v17_max=max(r["other_v17"] for r in loads),
            )
        )


def collect(root=ARCH, stages=STAGES):
    if not __debug__:
        raise RuntimeError("Run verification without -O")
    out = defaultdict(list)
    with np.load(root / "reference.npz") as refs:
        for stage in stages:
            with ZipFile(root / stage / "raw.zip") as z:
                if stage == "S06":
                    with ZipFile(root / "S03/raw.zip") as source:
                        for name in PLAN["domains"]:
                            assert source.read(name + ".npz") == z.read(name + ".npz")
                profile(z, stage, out)
                if stage == "S05":
                    trace(z, out)
                else:
                    groups = runs(z, stage, out, refs)
                    compare(stage, out, refs, groups)
    summarize(out)
    aggregate(out)
    return out


def save_or_check(tables, dest, write=False):
    for name, rows in tables.items():
        path = dest / (name + ".csv")
        fields = list(dict.fromkeys(k for row in rows for k in row))
        if write:
            with path.open("x", newline="") as f:
                w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
        else:
            with path.open() as f:
                reader = csv.DictReader(f)
                actual = list(reader)
                assert reader.fieldnames == fields and len(rows) == len(actual), name
            for idx, (row, entry) in enumerate(zip(rows, actual, strict=True)):
                for k in fields:
                    v = row.get(k, "")
                    s = entry[k]
                    if isinstance(v, float | np.floating):
                        assert math.isfinite(v) and math.isclose(
                            float(s), float(v), abs_tol=1e-10, rel_tol=1e-9
                        ), (name, idx, k)
                    else:
                        assert s == ("" if v is None else str(v)), (name, idx, k)
        print(path.name, len(rows))


if __name__ == "__main__":
    if len(sys.argv) == 1:
        save_or_check(collect(), ARCH)
    elif len(sys.argv) == 3 and sys.argv[1] == "--create":
        dest = Path(sys.argv[2])
        save_or_check(collect(dest), dest, True)
    else:
        raise SystemExit("analyze.py [--create NEW_ARCHIVE_WITH_PACKED_INPUTS]")
