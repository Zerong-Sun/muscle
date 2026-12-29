"""Score sealed C5 observations, with no engine import and no fitting against the test panel."""

import argparse
import csv
import math
import platform
import tempfile
import time
from collections import Counter
from datetime import datetime
from pathlib import Path

import numpy as np

from .common import (
    ARMS,
    CFG,
    DATA,
    END,
    HERE,
    PROTEIN,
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
from .statistics_c5 import bias, environment

RAW = HERE / "results/2026-12-29/C5-physical-001"
RESULT = HERE.parent / "results/2026-12-29/C5-001"
B, N, M = CFG["blocks"], CFG["draws"], CFG["protocol_draws"]
SHORT, LONG = CFG["windows_ps"]
MODELS = tuple(CFG["models"])


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def check_forces(forces):
    expected = {"solvent": {"CustomGBForce"}, "forcefield": {"PeriodicTorsionForce"}}
    for arm, names in expected.items():
        base = forces["base"]
        if set(base) != set(forces[arm]) or {k for k in base if base[k] != forces[arm][k]} != names:
            raise ValueError("factor separation failed")


def check_inputs(raw):
    packet = read(raw / "sealed.json")
    expected_inputs = {
        "inputs.json",
        "models.json",
        "start.npz",
        "freeze.json",
        "costs.csv",
        "baths.npz",
        "frames.npz",
        "runs.csv",
        "environments.csv",
    }
    if set(packet["sha256"]) != expected_inputs:
        raise ValueError("incomplete raw packet")
    if output_digest(raw, packet["sha256"]) != packet["sha256"]:
        raise ValueError("simulation files changed after sealing")
    meta = read(raw / "inputs.json")
    if CFG != meta["protocol"] or digest(DATA / "SHA256SUMS") != meta["input_checksums"]:
        raise ValueError("protocol or input list changed")
    for line in (DATA / "SHA256SUMS").read_text().splitlines():
        expected, name = line.split()
        if digest(DATA / name) != expected:
            raise ValueError("source file changed")
    for name, expected in meta["code"].items():
        if digest(HERE / name) != expected:
            # A recorded worker version may differ by removal of a redundant assignment.
            old = HERE / "history/simulate_C5-physical-001.py.txt"
            if name != "simulate.py" or not old.exists() or digest(old) != expected:
                raise ValueError(f"unrecognized worker source: {name}")
            if (
                old.read_text().replace('    explicit = contexts["explicit"]\n', "")
                != (HERE / name).read_text()
            ):
                raise ValueError("worker logic changed")
    frozen = read(raw / "freeze.json")
    for key, f in [("inputs", "inputs.json"), ("models", "models.json"), ("starts", "start.npz")]:
        if frozen[key] != digest(raw / f):
            raise ValueError("development inputs changed")
    check_forces(read(raw / "models.json")["force_hashes"])
    return frozen


def expected_runs():
    for j in range(CFG["n_dev"]):
        yield ("dev", 0, j)
    for b in range(B):
        for j in range(N):
            for key in ARMS:
                yield key, b, j
            if j == 0:
                yield "repeat", b, j
            if j < M:
                for key in ("explicit", *MODELS):
                    yield key, b, j


def parse_runs(raw):
    records = rows(raw / "runs.csv")
    by_key = {}
    for i, r in enumerate(records):
        arm, b, j = r["arm"], int(r["block"]), int(r["draw"])
        key = arm, b, j
        if (
            int(r["id"]) != i
            or key in by_key
            or int(r["seed"]) != seed(0 if arm == "dev" else 10, b, j)
        ):
            raise ValueError("misaligned or duplicate launch")
        if (
            not np.isfinite([float(r[k]) for k in ("u0", "k0", "u1", "k1")]).all()
            or not 0 <= float(r["dx_nm"]) <= 2e-6
            or not 0 <= float(r["dv_nm_ps"]) <= 1e-5
        ):
            raise ValueError("invalid trajectory or altered initial state")
        by_key[key] = i
    if set(expected_runs()) != set(by_key):
        raise ValueError("incomplete panel")
    costs = rows(raw / "costs.csv")
    if any(r["status"] != "ok" for r in costs):
        raise ValueError("failed simulations must be resolved first")
    ledger = [
        (r["arm"], r["block"], r["draw"], r["seed"])
        for r in costs
        if r["phase"] in {"dev", "shoot"} and int(r["steps"]) == END
    ]
    if ledger != [(r["arm"], r["block"], r["draw"], r["seed"]) for r in records]:
        raise ValueError("ledger mismatch")
    return records, by_key


def minimum_image(x, box):
    return x - box * np.rint(x / box)


def water_shell(pos, ref, box):
    delta = minimum_image(pos[::3, None, :] - ref[None, :, :], box)
    return (np.square(delta).sum(axis=2) <= CFG["shell_nm"] ** 2).any(axis=1)


def inspect_baths(raw, ref, box):
    env = rows(raw / "environments.csv")
    if [(int(r["block"]), r["arm"]) for r in env] != [(b, a) for b in range(B) for a in ARMS]:
        raise ValueError("incomplete environment panel")
    with np.load(raw / "baths.npz", allow_pickle=False) as z:
        bath = dict(z)
    for key in ARMS:
        expected = TOTAL - WATER if key.startswith("water") else WATER - PROTEIN
        if bath[key].shape != (B, expected, 3) or not np.isfinite(bath[key]).all():
            raise ValueError("invalid bath coordinates")
    for r in env:
        b, key = int(r["block"]), r["arm"]
        if (
            not np.isfinite(float(r["potential_kj_mol"]))
            or int(r["seed"]) != seed(1, b, ARMS.index(key))
            or fingerprint(bath[key][b]) != r["hash"]
        ):
            raise ValueError("bath identity or seed mismatch")
    for b in range(B):
        w0, w1 = (water_shell(bath[a][b], ref, box) for a in ARMS[:2])
        ion_delta = minimum_image(bath["ion1"][b].astype(float) - bath["ion0"][b], box)
        ion = np.linalg.norm(ion_delta, axis=1)
        if not np.any(w0 ^ w1) or np.any(ion <= 0):
            raise ValueError("intended microstate contrast absent")
        yield dict(
            block=b,
            water0_near=int(w0.sum()),
            water1_near=int(w1.sum()),
            water_members_changed=int((w0 ^ w1).sum()),
            cl0_displacement_nm=ion[0],
            cl1_displacement_nm=ion[1],
        )


def peaks(rmsd, window):
    n = round(window / (STRIDE * CFG["step_ps"]))
    if not 1 <= n <= rmsd.shape[-1]:
        raise ValueError("invalid observation window")
    return rmsd[..., :n].max(axis=-1)


def compare(records, keys, rmsd, radius):
    # The explicit/implicit bundle shares a seed, not an identical projected velocity.
    designs = [
        ("water", "water0", "water1", N, LONG),
        ("ion", "ion0", "ion1", N, LONG),
        ("repeat", "water0", "repeat", 1, LONG),
        ("solvent", "base", "solvent", M, LONG),
        ("forcefield", "base", "forcefield", M, LONG),
        ("window", "explicit", "explicit", M, SHORT),
        ("protocol_bundle", "explicit", "base", M, LONG),
    ]
    pairs = []
    groups = {}
    for group, a0, a1, n, end in designs:
        ids = [np.array([[keys[a, b, j] for j in range(n)] for b in range(B)]) for a in (a0, a1)]
        p0, p1 = peaks(rmsd[ids[0]], LONG), peaks(rmsd[ids[1]], end)
        x, y = (p0 >= radius).astype(int), (p1 >= radius).astype(int)
        if group == "window" and (y > x).any():
            raise ValueError("an early crossing cannot disappear at the longer horizon")
        groups[group] = x, y
        for b, j in np.ndindex(x.shape):
            r, s = (records[a[b, j]] for a in ids)
            same_v = r["v_hash"] == s["v_hash"]
            same_x = r["x_hash"] == s["x_hash"]
            if r["seed"] != s["seed"]:
                raise ValueError("unpaired seed")
            if group != "protocol_bundle" and not (same_x and same_v):
                raise ValueError(f"protein mismatch: {group}, {b}, {j}")
            pairs.append(
                dict(
                    system="villin",
                    contrast=group,
                    block=b,
                    draw=j,
                    seed=r["seed"],
                    control_id=r["id"],
                    variant_id=s["id"],
                    control_arm=a0,
                    variant_arm=a1,
                    control_ps=LONG,
                    variant_ps=end,
                    same_protein_x=same_x,
                    same_protein_v=same_v,
                    control_peak_nm=p0[b, j],
                    variant_peak_nm=p1[b, j],
                    threshold_nm=radius,
                    control_hit=x[b, j],
                    variant_hit=y[b, j],
                    delta=y[b, j] - x[b, j],
                    valid_state_clock=False,
                )
            )
    return pairs, groups


def observables(records, rmsd, radius):
    for r, trace in zip(records, rmsd, strict=True):
        count = PROTEIN if r["arm"] in MODELS else TOTAL
        drift = (float(r["u1"]) + float(r["k1"]) - float(r["u0"]) - float(r["k0"])) / count
        hit = np.flatnonzero(trace >= radius)
        stride_fs = STRIDE * round(1000 * CFG["step_ps"])
        yield dict(
            id=r["id"],
            arm=r["arm"],
            block=r["block"],
            draw=r["draw"],
            **{f"rmsd_{(i + 1) * stride_fs}fs_nm": v for i, v in enumerate(trace)},
            peak_nm=trace.max(),
            signed_margin_nm=trace.max() - radius,
            first_observed_fs=(1 + int(hit[0])) * stride_fs if hit.size else "",
            hit=int(hit.size > 0),
            delta_E_kj_mol_atom=drift,
        )


def summarize_costs(raw):
    costs = rows(raw / "costs.csv")
    out = {}
    for phase in sorted({r["phase"] for r in costs}):
        rec = [r for r in costs if r["phase"] == phase]
        out[phase] = dict(
            count=len(rec),
            steps=sum(int(r["steps"]) for r in rec),
            **{k: math.fsum(float(r[k]) for r in rec) for k in ("wall_s", "cpu_s")},
        )
    expected = {
        (a, b, seed(1, b, i), CFG[a[:-1] + "_prep_steps"])
        for b in range(B)
        for i, a in enumerate(ARMS)
    }
    actual = [
        (r["arm"], int(r["block"]), int(r["seed"]), int(r["steps"]))
        for r in costs
        if r["phase"] == "prepare"
    ]
    if set(actual) != expected or len(actual) != len(expected):
        raise ValueError("preparation ledger mismatch")
    return out


def score(raw, dest):
    frozen = check_inputs(raw)
    records, keys = parse_runs(raw)
    with np.load(raw / "start.npz", allow_pickle=False) as z:
        initial = z["explicit"]
        ref = initial[ca_index()]
        box = z["box"]
        if initial.shape != (TOTAL, 3) or not np.allclose(
            z["implicit"], initial[:PROTEIN], rtol=0, atol=2e-6
        ):
            raise ValueError("solute mismatch")
    with np.load(raw / "frames.npz", allow_pickle=False) as z:
        x = z["ca"]
    if x.shape != (len(records), END // STRIDE, len(ref), 3) or not np.isfinite(x).all():
        raise ValueError("invalid frames")
    rmsd = aligned_rmsd(x, ref)
    dev = peaks(rmsd[[keys["dev", 0, j] for j in range(CFG["n_dev"])]], LONG)
    radius = frozen["radius_nm"]
    np.testing.assert_allclose(dev, frozen["dev_maxima_nm"], atol=1e-7, rtol=0)
    np.testing.assert_allclose(np.median(dev), radius, atol=1e-7, rtol=0)
    micro = list(inspect_baths(raw, ref, box))
    pairs, groups = compare(records, keys, rmsd, radius)
    repeat_bad = int(np.sum(groups["repeat"][0] != groups["repeat"][1]))
    tests = []
    blocks = []
    for group in ("water", "ion"):
        a, b = groups[group]
        summary, u = environment(group, a, b, repeat_bad == 0)
        tests.append(summary)
        for i in range(B):
            blocks.append(
                dict(
                    group=group,
                    block=i,
                    draws=N,
                    control_hits=int(a[i].sum()),
                    variant_hits=int(b[i].sum()),
                    disagreements=int((a[i] != b[i]).sum()),
                    delta_pp=100 * (b[i] - a[i]).mean(),
                    U=u[i],
                )
            )
    comparisons = [
        bias(k, *groups[k]) for k in ("solvent", "forcefield", "window", "protocol_bundle")
    ]
    obs = list(observables(records, rmsd, radius))
    table(dest / "observables.csv", obs)
    table(dest / "paired.csv", pairs)
    table(dest / "environment.csv", tests)
    table(dest / "blocks.csv", blocks)
    table(dest / "microstates.csv", micro)
    table(dest / "protocol_bias.csv", comparisons)
    quality = dict(
        radius_nm=radius,
        arm_counts=dict(Counter(r["arm"] for r in records)),
        trajectories=len(records),
        frames=x.shape[0] * x.shape[1],
        pairs=len(pairs),
        same_start={
            k: {
                f: sum(p[f] for p in pairs if p["contrast"] == k)
                for f in ("same_protein_x", "same_protein_v")
            }
            for k in groups
        },
        repeat_mismatch=repeat_bad,
        repeat_max_delta_nm=max(
            abs(p["variant_peak_nm"] - p["control_peak_nm"])
            for p in pairs
            if p["contrast"] == "repeat"
        ),
        max_dx_nm=max(float(r["dx_nm"]) for r in records),
        max_dv_nm_ps=max(float(r["dv_nm_ps"]) for r in records),
        min_abs_margin_nm=min(abs(r["signed_margin_nm"]) for r in obs),
        max_abs_energy_change_kj_mol_atom={
            a: max(abs(z["delta_E_kj_mol_atom"]) for z in obs if z["arm"] == a)
            for a in sorted({r["arm"] for r in records})
        },
        phases=summarize_costs(raw),
        train=False,
        valid_state_clock=False,
        physical_time_labels=0,
        predictive_weights=False,
        external_validation=False,
    )
    dump(dest / "quality.json", quality)
    return output_digest(dest, sorted(f.name for f in dest.iterdir()))


def run(raw=RAW, out=None):
    start = time.perf_counter(), time.process_time()
    src = output_digest(HERE, ["common.py", "statistics_c5.py", "score.py", "ANALYSIS.md"])
    sealed = digest(raw / "sealed.json")
    if out is not None:
        if out.exists():
            raise FileExistsError(out)
        out.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=out.parent if out is not None else None) as work:
        dest = Path(work) / "scored"
        dest.mkdir()
        hashes = score(raw, dest)
        if out is None:
            manifest = read(RESULT / "manifest.json")
            if src != manifest["source"] or sealed != manifest["sealed"]:
                raise ValueError("inputs differ from the recorded score")
            if hashes != manifest["sha256"] or output_digest(RESULT, hashes) != hashes:
                raise ValueError(
                    "score did not reproduce exactly; check recorded Python and NumPy versions"
                )
            print(f"replayed {len(hashes)} files from {raw.name}, exact match")
        else:
            dump(
                dest / "manifest.json",
                dict(
                    run=out.name,
                    raw=raw.name,
                    sealed=sealed,
                    scored=datetime.now().astimezone().isoformat(),
                    python=platform.python_version(),
                    numpy=np.__version__,
                    source=src,
                    sha256=hashes,
                    wall_s=time.perf_counter() - start[0],
                    cpu_s=time.process_time() - start[1],
                    gpu_count=0,
                    failures=[],
                ),
            )
            dest.rename(out)
            print(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, default=RAW)
    parser.add_argument(
        "--out", type=Path, help="new directory; omit for read-only replay of C5-001"
    )
    args = parser.parse_args()
    run(args.raw, args.out)
