"""Offline verification of the independent water batch and leave-one-pair diagnostics."""

import argparse
import platform
import tempfile
import time
from datetime import datetime
from pathlib import Path

import numpy as np

from ..physical.common import (
    CFG,
    END,
    HERE,
    STRIDE,
    TOTAL,
    WATER,
    aligned_rmsd,
    ca_index,
    digest,
    dump,
    fingerprint,
    output_digest,
    read,
    seed,
    table,
)
from ..physical.score import RAW, RESULT, B, N, check_inputs, observables, rows, water_shell
from ..physical.statistics_c5 import environment

LOCAL = Path(__file__).resolve().parent
PANEL = LOCAL / "results/2026-12-29/C5-water-002"
REVIEW = LOCAL / "results/2026-12-29/C5-check-002"
BLOCKS = range(B, 3 * B)
ARMS = ("water0", "water1")


def verify():
    primary = check_inputs(RAW)
    seal = read(PANEL / "sealed.json")
    if output_digest(PANEL, seal["sha256"]) != seal["sha256"]:
        raise ValueError("new raw packet changed")
    frozen = read(PANEL / "freeze.json")
    if (
        frozen["blocks"] != list(BLOCKS)
        or frozen["protocol"] != CFG
        or frozen["radius_nm"] != primary["radius_nm"]
        or digest(RAW / "sealed.json") != frozen["first_seal"]
        or read(RAW / "models.json") != read(PANEL / "models.json")
    ):
        raise ValueError("baseline not reproduced")
    for file, expected in frozen["code"].items():
        if digest(HERE / file) != expected:
            history = LOCAL / "history/sample_C5-water-002.py.txt"
            if file != "../replication/sample.py" or digest(history) != expected:
                raise ValueError("worker changed")
            if (
                history.read_text().replace("import B, N, RAW,", "import RAW, B, N,")
                != (HERE / file).read_text()
            ):
                raise ValueError("worker logic changed")
    manifest = read(RESULT / "manifest.json")
    if output_digest(RESULT, manifest["sha256"]) != manifest["sha256"]:
        raise ValueError("first results changed")
    with np.load(RAW / "start.npz") as x, np.load(PANEL / "start.npz") as y:
        for key in x:
            np.testing.assert_array_equal(x[key], y[key])
        return x["explicit"][ca_index()], x["box"], frozen["radius_nm"]


def check_microstates(ref, box):
    baths = rows(PANEL / "environments.csv")
    if len(baths) != len(BLOCKS) * 2:
        raise ValueError("invalid environment count")
    with np.load(PANEL / "baths.npz") as z:
        pos = dict(z)
    for key in ARMS:
        if pos[key].shape != (len(BLOCKS), TOTAL - WATER, 3) or not np.isfinite(pos[key]).all():
            raise ValueError("invalid bath")
    for i, b in enumerate(BLOCKS):
        masks = []
        for j, k in enumerate(ARMS):
            r = baths[2 * i + j]
            if (int(r["block"]), r["arm"], int(r["seed"]), r["hash"]) != (
                b,
                k,
                seed(1, b, j),
                fingerprint(pos[k][i]),
            ) or not np.isfinite(float(r["potential_kj_mol"])):
                raise ValueError("invalid bath identity")
            masks.append(water_shell(pos[k][i], ref, box))
        if not np.any(masks[0] ^ masks[1]):
            raise ValueError("no near-shell membership change")
        yield int((masks[0] ^ masks[1]).sum())


def influence(name, x, y, offset, reproducible):
    for i in range(len(x)):
        row, _ = environment(name, np.delete(x, i, 0), np.delete(y, i, 0), reproducible)
        yield dict(batch=name, excluded=offset + i, **row)


def score(dest):
    ref, box, radius = verify()
    changed = list(check_microstates(ref, box))
    log = rows(PANEL / "costs.csv")
    records = rows(PANEL / "runs.csv")
    key = {(int(r["block"]), int(r["draw"]), r["arm"]): i for i, r in enumerate(records)}
    expected = {(b, j, a) for b in BLOCKS for j in range(N) for a in ARMS} | {
        (b, 0, "repeat") for b in BLOCKS
    }
    if set(key) != expected or len(records) != len(expected):
        raise ValueError("new panel incomplete")

    def identify(r):
        return r["arm"], int(r["block"]), int(r["draw"]), int(r["seed"])

    run_ids = [identify(r) for r in records]
    for i, r in enumerate(records):
        if (
            int(r["id"]) != i
            or not np.isfinite([float(r[k]) for k in ("u0", "k0", "u1", "k1")]).all()
        ):
            raise ValueError("invalid energies or id")
    old_seeds = {int(r["seed"]) for r in rows(RAW / "costs.csv")}
    new_seeds = [
        seed(stage, b, j) for b in BLOCKS for stage, n in ((1, 2), (10, N)) for j in range(n)
    ]
    if old_seeds.intersection(new_seeds) or len(set(new_seeds)) != len(new_seeds):
        raise ValueError("non-independent seed")
    if (
        any(r["status"] != "ok" for r in log)
        or [identify(r) for r in log if r["phase"] == "shoot" and int(r["steps"]) == END] != run_ids
        or [
            identify(r)
            for r in log
            if r["phase"] == "prepare" and int(r["steps"]) == CFG["water_prep_steps"]
        ]
        != [(a, b, -1, seed(1, b, i)) for b in BLOCKS for i, a in enumerate(ARMS)]
    ):
        raise ValueError("ledger mismatch")
    with np.load(PANEL / "frames.npz") as file:
        ca = file["ca"]
    if ca.shape != (len(key), END // STRIDE, len(ref), 3) or not np.isfinite(ca).all():
        raise ValueError("invalid frame array")
    obs = list(observables(records, aligned_rmsd(ca, ref), radius))
    table(dest / "observables.csv", obs)
    pairs = []
    diff = []
    for b in BLOCKS:
        for j in range(N):
            a = key[b, j, "water0"]
            for arm in ["water1", "repeat"] if j == 0 else ["water1"]:
                t = key[b, j, arm]
                if any(records[a][k] != records[t][k] for k in ("x_hash", "v_hash", "seed")) or int(
                    records[a]["seed"]
                ) != seed(10, b, j):
                    raise ValueError("pairing mismatch")
                d = obs[t]["hit"] - obs[a]["hit"]
                if arm == "repeat":
                    diff.append(d)
                pairs.append(
                    dict(
                        contrast="water" if arm == "water1" else arm,
                        block=b,
                        draw=j,
                        seed=seed(10, b, j),
                        control_id=a,
                        variant_id=t,
                        threshold_nm=radius,
                        control_peak_nm=obs[a]["peak_nm"],
                        variant_peak_nm=obs[t]["peak_nm"],
                        control_hit=obs[a]["hit"],
                        variant_hit=obs[t]["hit"],
                        delta=d,
                        valid_state_clock=False,
                    )
                )
    table(dest / "paired.csv", pairs)

    def extract(data):
        return tuple(
            np.array([int(r[k + "_hit"]) for r in data if r["contrast"] == "water"]).reshape(-1, N)
            for k in ["control", "variant"]
        )

    x, y = extract(pairs)
    summary, u = environment("water", x, y, not any(diff))
    table(dest / "environment.csv", [summary])
    table(
        dest / "blocks.csv",
        [
            dict(
                block=b,
                control_hits=int(x[i].sum()),
                variant_hits=int(y[i].sum()),
                disagreements=int(np.sum(x[i] != y[i])),
                U=u[i],
                water_members_changed=changed[i],
                repeat_delta=diff[i],
            )
            for i, b in enumerate(BLOCKS)
        ],
    )
    initial = extract(rows(RESULT / "paired.csv"))
    influence_1 = list(
        influence("initial", *initial, 0, read(RESULT / "quality.json")["repeat_mismatch"] == 0)
    )
    influence_2 = list(influence("repeat_batch", x, y, B, not any(diff)))
    table(dest / "influence.csv", influence_1 + influence_2)
    dump(
        dest / "decision.json",
        dict(
            new_pairs=len(BLOCKS),
            new_trajectories=len(records),
            repeat_mismatch=sum(map(abs, diff)),
            difference=summary["difference"],
            magnitude=summary["magnitude"],
            valid_state_clock=False,
            sensitivity=[
                dict(
                    batch=s[0]["batch"],
                    detected=sum(r["difference"] == "detected" for r in s),
                    exclusions=len(s),
                    rms_min_pp=min(r["rms_pp"] for r in s),
                    rms_max_pp=max(r["rms_pp"] for r in s),
                    max_adjusted_p=max(r["p_bonferroni"] for r in s),
                )
                for s in [influence_1, influence_2]
            ],
        ),
    )
    return output_digest(dest, sorted(f.name for f in dest.iterdir()))


def main(write):
    start, cpu = time.perf_counter(), time.process_time()
    if write and REVIEW.exists():
        raise FileExistsError(REVIEW)
    with tempfile.TemporaryDirectory(dir=REVIEW.parent if write else None) as work:
        dest = Path(work) / "review"
        dest.mkdir()
        hashes = score(dest)
        meta = dict(
            sha256=hashes,
            code=digest(Path(__file__)),
            raw=digest(PANEL / "sealed.json"),
            first=digest(RESULT / "manifest.json"),
            previous_scorer=digest(HERE / "score.py"),
        )
        if write:
            dump(
                dest / "manifest.json",
                dict(
                    **meta,
                    scored=datetime.now().astimezone().isoformat(),
                    python=platform.python_version(),
                    numpy=np.__version__,
                    wall_s=time.perf_counter() - start,
                    cpu_s=time.process_time() - cpu,
                    gpu_count=0,
                    failures=[],
                ),
            )
            dest.rename(REVIEW)
        else:
            manifest = read(REVIEW / "manifest.json")
            if (
                any(manifest[k] != v for k, v in meta.items())
                or output_digest(REVIEW, hashes) != hashes
            ):
                raise ValueError("replication did not match")
    print("verified", REVIEW)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    main(parser.parse_args().write)
