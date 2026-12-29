"""Replay 50 ps and 1 ns paired controls from K03 and K04. No GPU required."""

import json
import numpy as np

import replay as r
import sustained


def check_kernel(arm, text):
    from sweep.run import ARMS

    if arm == "v16":
        assert b"V16 2,7,8,9,0,256 0" in text and b"V14 5 42 40 36" in text
    else:
        cfg = ARMS[arm]
        label = "BCC rect " + " ".join(map(str, cfg["grid"])) + " " + str(cfg["cutoff_nm"]) + " "
        assert label.encode() in text


def audit(table, refs):
    sweep = r.ROOT / "sweep/results/2026-12-29/E1/K02"
    winner = json.loads((sweep / "selection.json").read_text())["winner"]
    with r.ZipFile(r.RAW / "K03/raw.zip") as z:
        plan = json.loads(z.read("plan.json"))
        assert plan["source"] == r.digest(r.ROOT / "sustained.py")
        assert plan["kernel"] == r.digest(r.ROOT / "sweep/run.py")
        assert plan["setup"] == r.digest(sweep / "setup.json")
        assert plan["winner"] == winner and plan["jobs"] == list(sustained.jobs(winner))
        samples = r.lines(z, "load.jsonl")
        assert samples and not any(s["other_v17"] for s in samples)
        times = r.lines(z, "process.jsonl")
        assert len(times) == 8
        paired = {}
        for slot, (p, job) in enumerate(zip(times, plan["jobs"], strict=True)):
            assert p["slot"] == slot and p["rc"] == 0
            entity = f"{slot:03d}/"
            record = json.loads(z.read(entity + "record.json"))
            arm, seed = job["arm"], job["seed"]
            assert (record["arm"], record["seed"]) == (arm, seed)
            assert record["props"]["DeviceName"] == r.PLAN["device"]
            assert (
                record["props"]["Precision"] == "single" and record["props"]["UseCpuPme"] == "false"
            )
            check_kernel(arm, z.read(entity + "log.txt"))
            assert len(record["xyz_sha"]) == 64
            ca = r.read_npz(z, entity + "ca.npz")
            xyz = ca["xyz"]
            assert xyz.shape == (101, 35, 3) and np.isfinite(xyz).all()
            series = record["series"]
            assert [q["step"] for q in series] == list(range(0, 25001, 250))
            errors = max(q["max_error_nm"] for q in series)
            assert errors <= r.PLAN["max_constraint_nm"]
            energy = np.array([q["potential"] + q["kinetic"] for q in series])
            assert np.isfinite(energy).all()
            common = dict(stage="K03", engine=arm, block=slot // 2 + 1, seed=seed)
            profile = dict(
                **common,
                mode="sustained",
                domains=r.VILLIN,
                **p,
                size_bytes=int(ca["bytes_written"]),
                replicas=1,
                setup_s=record["setup_s"],
                init_s=record["prepare_s"],
                step_call_s=record["step_s"],
                sync_read_s=record["sync_read_s"],
                write_s=record["write_s"],
                check_s=record["check_s"],
            )
            table["profile"].append(profile)
            paired[seed, arm] = (profile, xyz[0], series[0]["kinetic"])
            table["sustained"].append(
                dict(
                    **common,
                    max_constraint_nm=errors,
                    **r.drift(np.arange(101) * 0.5, energy),
                    **r.score(r.VILLIN, xyz[1:], refs, refs["villin_refs"]),
                )
            )
        for seed in sustained.SEEDS:
            a, x, k1 = paired[seed, "v16"]
            b, y, k2 = paired[seed, winner]
            np.testing.assert_array_equal(x, y)

            def loop(p):
                return p["step_call_s"] + p["sync_read_s"]

            table["sustained_pairs"].append(
                dict(
                    seed=seed,
                    winner=winner,
                    initial_dK_kJ_mol=abs(k2 - k1),
                    v16_s=a["wall_s"],
                    challenger_s=b["wall_s"],
                    saving_pct=100 * (1 - b["wall_s"] / a["wall_s"]),
                    loop_v16_s=loop(a),
                    loop_challenger_s=loop(b),
                    loop_saving_pct=100 * (1 - loop(b) / loop(a)),
                )
            )


def nanosecond(table, refs):
    import marathon
    from csv import DictReader
    from io import StringIO

    sweep = r.ROOT / "sweep/results/2026-12-29/E1/K02"
    winner = json.loads((sweep / "selection.json").read_text())["winner"]
    pairs = {}
    ensembles = {winner: [], "v16": []}
    with r.ZipFile(r.RAW / "K04/raw.zip") as z:
        plan = json.loads(z.read("plan.json"))
        assert plan["setup"] == r.digest(sweep / "setup.json")
        assert plan["winner"] == winner and plan["jobs"] == list(marathon.jobs(winner))
        for name, h in plan["sources"].items():
            assert r.digest(r.MD / name) == h
        logs = r.lines(z, "load.jsonl")
        assert logs and all(q["other_v17"] == 0 and q["die_max_C"] > 0 for q in logs)
        for slot, (p, job) in enumerate(
            zip(r.lines(z, "process.jsonl"), plan["jobs"], strict=True)
        ):
            assert p["slot"] == slot and p["rc"] == 0
            entity = f"{slot:03d}/"
            record = json.loads(z.read(entity + "record.json"))
            arm, seed = job["engine"], job["seed"]
            assert (record["engine"], record["seed"]) == (arm, seed)
            assert (
                record["props"]["DeviceName"] == r.PLAN["device"]
                and record["props"]["Precision"] == "single"
            )
            assert record["props"]["UseCpuPme"] == "false"
            check_kernel(arm, z.read(entity + "log.txt"))
            xyz = r.read_npz(z, entity + "ca.npz")["xyz"]
            assert xyz.shape == (2001, 35, 3) and np.isfinite(xyz).all()
            series = list(DictReader(StringIO(z.read(entity + "trace.csv").decode())))
            t = np.array([float(o["ps"]) for o in series])
            assert np.array_equal(t, np.arange(2001) * 0.5)
            err = np.array([float(o["max_constraint_nm"]) for o in series])
            k = np.array([float(o["kinetic"]) for o in series])
            energy = np.array([float(o["potential"]) for o in series]) + k
            assert np.isfinite(energy).all() and err.max() <= r.PLAN["max_constraint_nm"]
            original = r.MD / "gpu/diagnosis/results"
            with np.load(original / f"v2/initial_{seed}.npz") as f:
                assert r.fingerprint(np.stack([f["x"], f["v"]])) == series[0]["xv_sha256"]
                np.testing.assert_array_equal(xyz[0], f["x"][refs["villin_ca"]])
            matches = ""
            if arm == "v16":
                with (original / f"v16/ns_{seed}_large_large_{seed}.csv").open() as f:
                    old = list(DictReader(f))
                np.testing.assert_array_equal(t, [float(row["ps"]) for row in old])
                same = [a["xv_sha256"] == b["xv_sha256"] for a, b in zip(series, old, strict=True)]
                matches = sum(same)
                previous = np.array([float(row["total_kJ_mol"]) for row in old])
                delta = energy - previous
                table["v16_replay"].append(
                    dict(
                        seed=seed,
                        frames=len(t),
                        same_state=matches,
                        first_state_diff_ps=next((t[i] for i, ok in enumerate(same) if not ok), ""),
                        changed_energy=int(np.count_nonzero(delta)),
                        first_energy_diff_ps=next((t[i] for i in np.flatnonzero(delta)), ""),
                        max_abs_dE_kJ_mol=np.abs(delta).max(),
                        delta_slope_kJ_mol_ns=r.drift(t, delta)["slope_kJ_mol_ns"],
                    )
                )
            common = dict(stage="K04", engine=arm, seed=seed)
            table["profile"].append(
                dict(
                    **common,
                    mode="trace",
                    block=slot // 2 + 1,
                    domains=r.VILLIN,
                    **p,
                    replicas=1,
                    setup_s=record["setup_s"],
                    trace_s=record["trace_s"],
                )
            )
            table["drift"].append(
                dict(
                    **common,
                    frames=len(t),
                    max_constraint_nm=err.max(),
                    **r.drift(t, energy),
                    first_500ps_slope=r.drift(t[:1001], energy[:1001])["slope_kJ_mol_ns"],
                    last_500ps_slope=r.drift(t[1000:], energy[1000:])["slope_kJ_mol_ns"],
                    kinetic_K=k.mean() * 2 / ((3 * 8867 - 8576 - 3) * r.GAS),
                    archived_v16_matches=matches,
                )
            )
            ensembles[arm].append(xyz[100::100])
            table["long_quality"].append(
                dict(
                    **common,
                    frames=20,
                    **r.score(r.VILLIN, xyz[100::100], refs, refs["villin_refs"]),
                )
            )
            pairs[seed, arm] = (p["wall_s"], record["trace_s"])
        for arm, data in ensembles.items():
            table["long_quality"].append(
                dict(
                    stage="K04",
                    engine=arm,
                    seed="pooled",
                    frames=40,
                    **r.score(r.VILLIN, np.concatenate(data), refs, refs["villin_refs"]),
                )
            )
        for seed in marathon.SEEDS:
            a, ta = pairs[seed, "v16"]
            b, tb = pairs[seed, winner]
            table["ns_pairs"].append(
                dict(
                    seed=seed,
                    winner=winner,
                    v16_s=a,
                    challenger_s=b,
                    saving_pct=100 * (1 - b / a),
                    trace_v16_s=ta,
                    trace_challenger_s=tb,
                    trace_saving_pct=100 * (1 - tb / ta),
                )
            )
