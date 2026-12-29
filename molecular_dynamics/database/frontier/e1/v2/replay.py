"""Rebuild physical, timing and isolation tables offline."""

from collections import defaultdict
from hashlib import sha256
from io import BytesIO, StringIO
from zipfile import ZipFile
import csv
import json
import sys
import numpy as np
from batch import CONFIG, MD, NAMES, PLAN, ROOT, V1, jobs, digest
from seal import FORMAL, PHYSICS
from stats import cpu
import extended
from metrics import PRIMARY, evaluate
from analyze import read_npz, lines, R as GAS

RAW = ROOT / "results/2026-12-29/E1"
LEGACY = V1 / "results/2026-12-29/E1"
VILLIN = "villin"


def fingerprint(arr):
    return sha256(np.ascontiguousarray(arr, dtype="<f8").tobytes()).hexdigest()


def validate_stage(z, stage):
    plan = json.loads(z.read("plan.json"))
    if stage == "X05":
        extra = json.loads(z.read("extension.json"))
        assert extra == dict(config=CONFIG["X05"], source=digest(ROOT / "x05.py"))
    if stage == "X01":
        assert plan["stage"] == "S06" and plan["jobs"] == list(extended.jobs())
        assert plan["config"] == extended.CFG
        with ZipFile(LEGACY / "S03/raw.zip") as old:
            for n in NAMES:
                file = n + ".npz"
                assert z.read(file) == old.read(file)
                assert sha256(z.read(file)).hexdigest() == plan["inputs"][n]
    elif stage in PHYSICS:
        seed = CONFIG["long"]["seeds"][PHYSICS.index(stage)]
        ext = json.loads(z.read("extension.json"))
        assert ext["stage"] == stage and ext["seed"] == seed and ext["duration_ps"] == 1000
        assert ext["source_sha256"] == digest(ROOT / "long.py")
        assert plan["jobs"][0]["seeds"] == [seed]
    else:
        assert plan["stage"] == stage and plan["jobs"] == list(jobs(stage))
        if stage not in ("F01", "X04"):
            with ZipFile(RAW / "F01/raw.zip") as p:
                assert {n + ".npz": sha256(p.read(n + ".npz")).hexdigest() for n in NAMES} == plan[
                    "inputs"
                ]
    for f, h in plan["sources"].items():
        assert digest(MD / f) == h, f
    if plan.get("plugins"):
        for s in (V1 / "build/measured.sha256").read_text().splitlines():
            h, f = s.split()
            assert plan["plugins"][f] == h
        assert plan["plugins"]["rect/green.bin"] in (V1 / "build/generated.sha256").read_text()
    samples = lines(z, "load.jsonl")
    assert samples and all(0 <= v["gpu_pct"] <= 100 and v["die_max_C"] > 0 for v in samples)
    if stage in FORMAL:
        assert not any(r["other_v17"] for r in samples)
    ledger = lines(z, "process.jsonl")
    assert len(ledger) == len(plan["jobs"])
    for i, item in enumerate(ledger):
        assert item["slot"] == i and item["rc"] == 0 and item["wall_s"] > 0
        if i:
            assert item["start"] >= ledger[i - 1]["end"]
    return plan, ledger, samples


def validate_replica(z, r, n, ref, nf, starting, stage):
    explicit = n == VILLIN
    assert r["rng"] == (None if explicit else r["seed"] + 100000)
    if not explicit:
        assert fingerprint(starting[n]) == r["start"]["x"]
    xyz = read_npz(z, r["xyz_sha"] + ".npz")["xyz"].astype("<f8")
    assert xyz.shape == (nf, PLAN["domains"].get(n, 8867), 3) and np.isfinite(xyz).all()
    assert fingerprint(xyz) == r["xyz_sha"]
    d = read_npz(z, n + "-constraints.npz")
    assert r["dof"] == 3 * xyz.shape[1] - len(d["r"]) - 3
    err = abs(np.linalg.norm(xyz[:, d["i"]] - xyz[:, d["j"]], axis=-1) - d["r"]).max(1)
    obs = np.array(r["observations"])
    assert obs.shape == (nf, 3) and np.isfinite(obs).all()
    np.testing.assert_allclose(err, obs[:, 2], atol=1e-12, rtol=0)
    assert err.max() <= PLAN["max_constraint_nm"]
    ca = xyz[:, ref[n + "_ca"]]
    if stage != "X01":
        contact = np.load(BytesIO(z.read(r["contacts_sha"] + ".contacts.npy")), allow_pickle=False)
        assert fingerprint(contact) == r["contacts_sha"]
        np.testing.assert_array_equal(cpu(ca), contact)
    return ca


def temperature(rep):
    temp = np.array(rep["observations"])[:, 1] * 2 / (rep["dof"] * GAS)
    half = len(temp) // 2
    return dict(
        mean_K=temp.mean(),
        sd_K=temp.std(ddof=1),
        early_K=temp[:half].mean(),
        late_K=temp[-half:].mean(),
        min_K=temp.min(),
        max_K=temp.max(),
        canonical_sd_K=320 * np.sqrt(2 / rep["dof"]) if rep["rng"] is not None else "",
    )


def collect(stage, ref, table, only=None):
    groups = defaultdict(list)
    with ZipFile(RAW / stage / "raw.zip") as z:
        plan, ledger, samples = validate_stage(z, stage)
        cfg = extended.CFG if stage == "X01" else CONFIG.get(stage, {})
        with ZipFile(RAW / ("X01" if stage == "X01" else "F01") / "raw.zip") as p:
            starting = {n: read_npz(p, n + ".npz")["xyz"] for n in NAMES}
        for job, process in zip(plan["jobs"], ledger, strict=True):
            mode = job["mode"]
            if only and mode != only:
                continue
            i = process["slot"]
            f = f"{i:03d}/"
            eng = job["engine"]
            block = job["block"]
            domains = job["group"] if stage != "X01" else [job["domain"]]
            entry = dict(
                stage=stage,
                engine=eng,
                block=block,
                mode=mode,
                domains="+".join(domains),
                **process,
            )
            table["profile"].append(entry)
            if stage == "F01":
                x = starting[domains[0]]
                assert np.isfinite(x).all() and x.shape == (PLAN["domains"][domains[0]], 3)
                continue
            meta = json.loads(z.read(f + "meta.json"))
            platform = meta["platform"]
            assert meta["engine"] == PLAN["openmm"] and platform["DeviceName"] == PLAN["device"]
            assert platform["Precision"] == PLAN["precision"] and platform["UseCpuPme"] == "false"
            log = z.read(f + "log.txt")
            if eng == "v16":
                assert b"V16 2,7,8,9,0,256 0" in log and b"V14 5 42 40 36" in log
            if eng == "loop":
                assert b"BCC rect 32 30 24 0.7 " in log
            reps = meta["replicas"]
            actual = [[r.get("domain", domains[0]), r["seed"]] for r in reps]
            expected = job["tasks"] if stage != "X01" else [[domains[0], s] for s in job["seeds"]]
            assert actual == expected
            entry["replicas"] = len(reps)
            for key in ("setup_s", "stats_init_s", "stats_close_s", "drain_s", "reread_s"):
                entry[key] = meta.get(key, "")
            for key in (
                "reset_s",
                "init_s",
                "thermal_s",
                "step_call_s",
                "sync_read_s",
                "check_s",
                "write_s",
                "stats_s",
            ):
                entry[key] = sum(r[key] for r in reps) if key in reps[0] else ""
            for pos, (r, (n, seed)) in enumerate(zip(reps, actual, strict=True), 1):
                nf = cfg["production_steps"] // cfg["stride"]
                ca = validate_replica(z, r, n, ref, nf, starting, stage)
                groups[eng, block, mode, n].append((r, ca, pos))
                table["replicas"].append(
                    dict(
                        stage=stage,
                        engine=eng,
                        block=block,
                        mode=mode,
                        slot=i,
                        position=pos,
                        domain=n,
                        seed=seed,
                        rng=r["rng"],
                        frames=nf,
                        steps=cfg["production_steps"],
                        stride=cfg["stride"],
                        **temperature(r),
                        max_constraint_nm=max(q[2] for q in r["observations"]),
                        xyz_sha=r["xyz_sha"],
                    )
                )
                if mode == "gpu":
                    table["device"].append(
                        dict(block=block, slot=i, domain=n, seed=seed, **r["device_stats"])
                    )
    return groups


def compare(stage, groups, table):
    for (eng, block, mode, n), trials in groups.items():
        assert len({r["warm"]["x"] for r, _, _ in trials}) == len(trials)
        if mode in ("cold", "reference"):
            continue
        by_seed = {r["seed"]: r for r, _, _ in groups[eng, block, "cold", n]}
        assert sorted(by_seed) == sorted(r["seed"] for r, _, _ in trials)
        for r, _, pos in trials:
            c = by_seed[r["seed"]]
            cols = {
                stage_name + "_" + key: int(c[stage_name][key] == r[stage_name][key])
                for stage_name in ("start", "warm")
                for key in ("x", "v", "f")
            }
            cols["output"] = int(c["xyz_sha"] == r["xyz_sha"])
            good = int(all(cols.values()))
            delta = np.abs(np.array(c["observations"]) - np.array(r["observations"]))
            table["isolation"].append(
                dict(
                    stage=stage,
                    block=block,
                    domain=n,
                    engine=eng,
                    mode=mode,
                    seed=r["seed"],
                    position=pos,
                    **cols,
                    matched=good,
                    start_dU_kJ_mol=abs(c["start"]["u"] - r["start"]["u"]),
                    start_dK_kJ_mol=abs(c["start"]["k"] - r["start"]["k"]),
                    warm_dU_kJ_mol=abs(c["warm"]["u"] - r["warm"]["u"]),
                    warm_dK_kJ_mol=abs(c["warm"]["k"] - r["warm"]["k"]),
                    max_dU_kJ_mol=delta[:, 0].max(),
                    max_dK_kJ_mol=delta[:, 1].max(),
                    max_dconstraint_nm=delta[:, 2].max(),
                )
            )


def score(n, xyz, ref, reference):
    values, _, _ = evaluate(ref[n + "_initial"], xyz, np.ones(len(xyz)), reference)
    keys = [k for k in PRIMARY for k in (k, "ref_" + k, "pass_" + k)]
    keys += ["internal_rmsf_mae_nm", "terminal_rmsf_mae_nm", "rmsf_max_nm", "rg_w1_nm", "pass_all"]
    return {k: values[k] for k in keys}


def judge(stage, groups, ref, matched, table):
    for (engine, block, mode, n), trials in groups.items():
        trials = sorted(trials, key=lambda v: v[0]["seed"])
        xyz = np.concatenate([ca for _, ca, _ in trials])
        refs = {"historical": ref[n + "_refs"]}
        if stage in ("X03", "X05"):
            refs["matched"] = matched[n]
        for label, reference in refs.items():
            anchor = dict(
                stage=stage,
                engine=engine,
                block=block,
                mode=mode,
                domain=n,
                reference=label,
                reference_runs=len(reference),
            )
            info = score(n, xyz, ref, reference)
            table["quality"].append(dict(**anchor, frames=len(xyz), **info))
            if stage in ("X03", "X05"):
                for r, ca, _ in trials:
                    table["single"].append(
                        dict(**anchor, seed=r["seed"], **score(n, ca, ref, reference))
                    )


def read_refs(groups):
    return {n: [ca for _, ca, _ in groups["stock", 1, "reference", n]] for n in NAMES}


def load_refs():
    with np.load(LEGACY / "reference.npz") as f:
        return dict(f)


def drift(t, e):
    x = t - t.mean()
    y = e - e.mean()
    slope = (x * y).sum() / (x * x).sum()
    return dict(
        slope_kJ_mol_ns=1000 * slope,
        absolute_kJ_mol_ns=1000 * abs(slope),
        detrended_rms_kJ_mol=np.mean((y - x * slope) ** 2) ** 0.5,
    )


def long(stage, ref, table):
    seed = CONFIG["long"]["seeds"][PHYSICS.index(stage)]
    with ZipFile(RAW / stage / "raw.zip") as z:
        plan, ledger, samples = validate_stage(z, stage)
        assert b"BCC rect 32 30 24 0.7 " in z.read("000/log.txt")
        loop = list(csv.DictReader(StringIO(z.read("000/trace.csv").decode())))
        xyz = read_npz(z, "000/ca.npz")["xyz"]
        constraints = read_npz(z, "villin-constraints.npz")
        assert xyz.shape == (2001, len(ref["villin_ca"]), 3) and np.isfinite(xyz).all()
        table["profile"].append(
            dict(
                stage=stage,
                mode="trace",
                engine="loop",
                block=1,
                domains=VILLIN,
                replicas=1,
                **ledger[0],
            )
        )
    base = MD / "gpu/diagnosis/results"
    with (base / f"v16/ns_{seed}_large_large_{seed}.csv").open() as f:
        v16 = list(csv.DictReader(f))
    with np.load(base / f"v2/initial_{seed}.npz") as f:
        np.testing.assert_array_equal(xyz[0], f["x"][ref["villin_ca"]])
        assert (
            fingerprint(np.stack([f["x"], f["v"]])) == v16[0]["xv_sha256"] == loop[0]["xv_sha256"]
        )
    with ZipFile(LEGACY / "S05/raw.zip") as z:
        s05 = list(
            csv.DictReader(StringIO(z.read(f"{PHYSICS.index(stage):03d}/trace.csv").decode()))
        )
    assert len(loop) == len(v16) == 2001 and len(s05) == 101
    match = sum(p["xv_sha256"] == q["xv_sha256"] for p, q in zip(loop[:101], s05, strict=True))
    for engine, rows in [("v16", v16), ("loop", loop)]:
        t = np.array([float(r["ps"]) for r in rows])
        assert np.array_equal(t, np.arange(2001) * 0.5)
        peak = max(float(r["max_constraint_nm"]) for r in rows)
        assert peak <= PLAN["max_constraint_nm"]
        energy = np.array(
            [
                float(r["total_kJ_mol"])
                if engine == "v16"
                else float(r["potential"]) + float(r["kinetic"])
                for r in rows
            ]
        )
        assert np.isfinite(energy).all()
        kelvin = (
            ""
            if engine == "v16"
            else np.mean([float(r["kinetic"]) for r in rows])
            * 2
            / ((3 * 8867 - len(constraints["i"]) - 3) * GAS)
        )
        table["drift"].append(
            dict(
                stage=stage,
                engine=engine,
                seed=seed,
                frames=len(t),
                max_constraint_nm=peak,
                **drift(t, energy),
                first_500ps_slope=drift(t[:1001], energy[:1001])["slope_kJ_mol_ns"],
                last_500ps_slope=drift(t[1000:], energy[1000:])["slope_kJ_mol_ns"],
                kinetic_K=kelvin,
                prefix_matches=match if engine == "loop" else "",
            )
        )
    # Sample exactly where the two archived 1 ns reference arrays were saved.
    selected = xyz[100::100]
    assert selected.shape == ref["villin_refs"][0].shape
    table["long_quality"].append(
        dict(
            stage=stage,
            engine="loop",
            seed=seed,
            frames=len(selected),
            **score(VILLIN, selected, ref, ref["villin_refs"]),
        )
    )
    return selected


def acceptance(arm, stage):
    ref = load_refs()
    table = defaultdict(list)
    matched = read_refs(collect("R01", ref, table))
    groups = collect(stage, ref, table, arm)
    judge(stage, groups, ref, matched, table)
    print(json.dumps(table["quality"], sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    acceptance(*sys.argv[1:])
