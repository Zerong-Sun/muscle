"""Replay the longer four-seed K03 validation. No GPU required."""

import json
import numpy as np

import replay as r
import sustained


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
