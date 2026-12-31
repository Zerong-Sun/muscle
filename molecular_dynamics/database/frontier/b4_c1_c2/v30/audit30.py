"""Shared offline ledger verification and pooled summaries for versions 30 and 36."""

import argparse
import csv
import importlib
import json
import sys
from time import perf_counter
from unittest.mock import patch

import field30 as f
import numpy as np


def read(p):
    return json.loads(p.read_text())


def rows(path):
    x = np.genfromtxt(path, delimiter=",", names=True)
    assert x.shape == (16,) and all(np.isfinite(x[k]).all() for k in x.dtype.names)
    return x


def freeze(base):
    for root in {f.HERE, base}:
        for line in (root / "protocol.sha256").read_text().splitlines():
            sha, name = line.split()
            assert f.sha(root / name) == sha, name


def coefficient(version, name):
    if version == 30:
        return 1.0
    assert version == 36
    with patch.object(sys, "path", [str(f.ROOT / "v36"), *sys.path]):
        run = importlib.import_module("run36")
        factor = run.scale(name)
    work = []
    for d in f.DOMAINS:
        if d != name:
            x = rows(f.HERE / "results" / d / "shots.csv")
            work.extend(x["work"][x["arm"] == 1])
    assert factor == min(1.0, np.sqrt(f.RT / np.median(work)))
    return float(factor)


def trace_decision(row, profile, idx, arm, seed, sign, u):
    d0, d1 = profile[[0, -1]]
    n = int(f.label(d0))
    end = int(f.label(d1))
    assert row["id"] == idx and row["arm"] == arm
    assert row["source"] == n and row["end"] == end
    assert row["seed"] == seed and row["sign"] == sign and row["u"] == u
    assert min(row[k] for k in ("shared_s", "forward_s", "reverse_s")) > 0.0
    dh = (row["e1"] - row["e0"]) + (row["k1"] - row["k0"])
    assert dh == row["dh"] and dh - row["work"] == row["error"]
    if arm == 0:
        assert row["work"] == 0.0
    q, r, loga, take = f.decision(d0, d1, sign, dh, u)
    np.testing.assert_allclose(
        [row["q"], row["r"], row["log_alpha"]], [q, r, loga], atol=1.0e-10, rtol=1.0e-12
    )
    assert 0.25 <= q <= 0.75 and 0.25 <= r <= 0.75 and 0 <= u < 1
    back_q, back_r, back_loga, _ = f.decision(d1, d0, -sign, -dh, u)
    assert back_q == r and back_r == q
    flow = abs((np.log(q) + loga) - (-dh / f.RT + np.log(r) + back_loga))
    assert flow < 1.0e-10
    assert row["back_nm"] >= 0 and row["back_velocity"] >= 0
    valid = int(row["back_nm"] < 1.0e-4)
    accepted = int(take and valid)
    assert take == row["take"] and valid == row["reverse_ok"] and accepted == row["accept"]
    assert int(accepted and n * end == -1) == row["accepted_cross"]
    np.testing.assert_allclose(np.linalg.norm(d1 - d0), row["move_nm"], atol=1.0e-12, rtol=0)
    return flow


def verify(version, name):
    base = f.ROOT / f"v{version}"
    folder = base / "results" / name
    ref = f.ROOT / "v31/results" / name
    ledger = read(folder / "ledger.json")
    info = read(ref / "minimized.json")
    assert ledger["inputs"] == f.sha(ref / "minimized.npz") == info["sha256"]
    assert ledger["system_sha256"] == info["system_sha256"]
    assert ledger["n"] == 8 and ledger["cpu_threads"] == 1 and ledger["domain"] == name
    assert ledger["openmm"] == info["openmm"] == "8.6.1"
    with np.load(ref / "minimized.npz") as data:
        bank = dict(data)
    x = rows(folder / "shots.csv")
    with np.load(folder / "states.npz") as data:
        z = dict(data)
    assert all(np.isfinite(v).all() for v in z.values())
    base_xyz, ca, pairs = f.geometry(name)
    mass = z["mass"]
    assert z["profiles"].shape == (16, 17, 3) and (mass > 0).all()
    assert mass.shape == (len(base_xyz),) and z["starts"].shape == (8, *base_xyz.shape)
    np.testing.assert_array_equal(z["ids"], bank["ids"])
    np.testing.assert_array_equal(z["ca"], ca)
    np.testing.assert_array_equal(z["resid"][ca], np.arange(1, len(ca) + 1))
    np.testing.assert_allclose(z["starts"], bank["starts"], atol=1.0e-6, rtol=0)
    delta, cos, smooth = f.field(name)
    field = f.per_atom(smooth, z["resid"], mass)
    for key, expected in (
        ("field", field),
        ("delta", delta),
        ("cos", cos),
        ("impulse", field * mass[:, None]),
    ):
        np.testing.assert_allclose(z[key], expected, atol=1.0e-10, rtol=1.0e-10)
    np.testing.assert_allclose(z["impulse"].sum(0), 0, atol=1.0e-10)
    norm = np.linalg.norm(field, axis=-1)
    scale = coefficient(version, name)
    rms = np.sqrt(np.average(norm**2, weights=mass))
    assert rms <= 0.024 + 1.0e-12 and norm.max() <= 0.16 + 1.0e-12
    wave = scale * f.waveform()
    np.testing.assert_array_equal(wave, -wave[::-1])
    np.testing.assert_allclose(wave.sum(), 0, atol=1.0e-10)
    assert np.isclose(np.sum(np.cumsum(wave)) * (f.DT * f.L) ** 2, scale, rtol=1.0e-12)
    for arr in ("v0", "v1"):
        k = 0.5 * (mass[None, :, None] * z[arr] ** 2).sum((1, 2))
        expected = np.repeat(k, 2) if arr == "v0" else k
        np.testing.assert_allclose(expected, x[arr.replace("v", "k")], atol=1.0e-8, rtol=0)
    d0 = f.distances(z["starts"][:, ca], pairs)
    d1 = f.distances(z["ends"][:, ca], pairs)
    np.testing.assert_allclose(z["profiles"][:, 0], np.repeat(d0, 2, 0), atol=1.0e-12, rtol=0)
    np.testing.assert_allclose(z["profiles"][:, -1], d1, atol=1.0e-12, rtol=0)
    expected = np.where(
        x["accept"][:, None, None].astype(bool), z["ends"], np.repeat(z["starts"], 2, 0)
    )
    np.testing.assert_array_equal(expected, z["retained"])
    retained_move = np.linalg.norm(
        f.distances(z["retained"][:, ca], pairs) - np.repeat(d0, 2, 0), axis=1
    )
    np.testing.assert_allclose(retained_move, x["accept"] * x["move_nm"], atol=1.0e-12, rtol=0)
    seed0 = f.SEED if version == 30 else 2026123136
    flows = []
    for j, idx in enumerate(z["ids"]):
        with patch.object(f, "SEED", seed0):
            seed, direction, u = f.choose(name, idx, d0[j])
        pair = x[2 * j : 2 * j + 2]
        for k in ("target", "e0", "k0", "u", "shared_s", "seed", "source"):
            assert pair[0][k] == pair[1][k]
        assert pair[0]["target"] == bank["target"][j]
        for k, arm in enumerate((0, 1) if j % 2 == 0 else (1, 0)):
            flows.append(
                trace_decision(
                    pair[k], z["profiles"][2 * j + k], idx, arm, seed, direction * arm, u
                )
            )
    if version == 36:
        with np.load(f.HERE / "results" / name / "states.npz") as old:
            for key in ("ca", "ids", "starts", "mass", "resid", "field", "impulse"):
                np.testing.assert_array_equal(z[key], old[key])
        previous = rows(f.HERE / "results" / name / "shots.csv")
        assert (x["seed"] != previous["seed"]).all()
    duration = float(ledger["total_s"])
    share = float(x["shared_s"][::2].sum())
    own = float((x["forward_s"] + x["reverse_s"]).sum())
    other = duration - share - own - ledger["setup_s"]
    assert other > 0
    clock = dict(
        setup_s=ledger["setup_s"], shared_s=share, archive_and_control_s=other, total_s=duration
    )
    extra = dict(
        scale=scale,
        field_rms_nm=float(scale * rms),
        field_max_nm=float(scale * norm.max()),
        max_log_balance=float(max(flows)),
        source_adjustment_nm=float(abs(z["starts"] - bank["starts"]).max()),
    )
    return x, f.label(z["profiles"]), clock, extra


def summarize(domain, arm, x, profiles, clock):
    flag = x["arm"] == arm
    a = x[flag]
    states = profiles[flag]
    move = a["move_nm"]
    retained = move * a["accept"]
    accepted = move[a["accept"] == 1]
    fwd = float(a["forward_s"].sum())
    rev = float(a["reverse_s"].sum())
    return dict(
        domain=domain,
        arm="guided" if arm else "control",
        n=len(a),
        initial_closed=int((a["source"] == -1).sum()),
        initial_middle=int((a["source"] == 0).sum()),
        initial_open=int((a["source"] == 1).sum()),
        toward_open=int((a["sign"] == 1).sum()),
        toward_closed=int((a["sign"] == -1).sum()),
        opposite_at_observation=int(((states * a["source"][:, None]) == -1).any(1).sum()),
        proposed_cross=int((a["source"] * a["end"] == -1).sum()),
        accepted=int(a["accept"].sum()),
        accepted_cross=int(a["accepted_cross"].sum()),
        closed_to_open=int(((a["source"] == -1) & (a["end"] == 1) & (a["accept"] == 1)).sum()),
        open_to_closed=int(((a["source"] == 1) & (a["end"] == -1) & (a["accept"] == 1)).sum()),
        accepted_changed=int(((a["source"] != a["end"]) & (a["accept"] == 1)).sum()),
        median_work=float(np.median(a["work"])),
        median_dh=float(np.median(a["dh"])),
        median_abs_error=float(np.median(abs(a["error"]))),
        max_back_nm=float(a["back_nm"].max()),
        max_back_nm_per_ps=float(a["back_velocity"].max()),
        n_reverse_ok=int(a["reverse_ok"].sum()),
        median_log_alpha=float(np.median(a["log_alpha"])),
        mean_proposed_nm=float(move.mean()),
        mean_retained_nm=float(retained.mean()),
        conditional_move_nm=float(accepted.mean()) if len(accepted) else None,
        sum_retained_nm=float(retained.sum()),
        mean_squared_retained_nm2=float((retained**2).mean()),
        forward_s=fwd,
        reverse_s=rev,
        charged_s=fwd + rev + clock["setup_s"] + clock["shared_s"] + clock["archive_and_control_s"],
    )


def audit(version):
    base = f.ROOT / f"v{version}"
    freeze(base)
    entries = {}
    stats = []
    for d in f.DOMAINS:
        x, profiles, c, v = verify(version, d)
        entries[d] = dict(clock=c, field=v)
        stats.extend(summarize(d, k, x, profiles, c) for k in (0, 1))
        if d == f.DOMAINS[0]:
            allshots = x
            allstates = profiles
        else:
            allshots = np.concatenate([allshots, x])
            allstates = np.concatenate([allstates, profiles])
    total = {k: sum(z["clock"][k] for z in entries.values()) for k in c}
    stats.extend(summarize("all", k, allshots, allstates, total) for k in (0, 1))
    assert np.isclose(
        sum(z["charged_s"] for z in stats[-2:])
        - sum(total[k] for k in ("setup_s", "shared_s", "archive_and_control_s")),
        total["total_s"],
    )
    files = sorted([base / "protocol.sha256", *(base / "results").glob("*/*")])
    return stats, dict(
        version=version,
        domains=entries,
        combined=total,
        files={str(p.relative_to(base)): f.sha(p) for p in files},
    )


def main(version, check):
    t = perf_counter()
    folder = f.ROOT / f"v{version}/analysis"
    stats, meta = audit(version)
    single = read(folder / "single-points.json")
    assert single["version"] == version
    for d in f.DOMAINS:
        single_d = single["domains"][d]
        assert single_d["initial"] == 8 and single_d["endpoints"] == 16
        assert (
            single_d["system"]
            == read(folder.parent / "results" / d / "ledger.json")["system_sha256"]
        )
        assert max(single_d["max_abs"].values()) <= 1.0e-5
    meta["single_points"] = f.sha(folder / "single-points.json")
    if check:
        old = read(folder / "audit.json")
        old.pop("offline_s")
        assert old["files"] == meta["files"] and old["single_points"] == meta["single_points"]
        for d in f.DOMAINS:
            assert old["domains"][d]["clock"] == meta["domains"][d]["clock"]
            for k, v in meta["domains"][d]["field"].items():
                np.testing.assert_allclose(
                    old["domains"][d]["field"][k], v, rtol=1.0e-10, atol=1.0e-10
                )
        assert old["version"] == version and old["combined"] == meta["combined"]
        with (folder / "summary.csv").open() as fp:
            for old, row in zip(csv.DictReader(fp), stats, strict=True):
                assert old.keys() == row.keys()
                for k, v in row.items():
                    if isinstance(v, float):
                        np.testing.assert_allclose(float(old[k]), v, rtol=1.0e-10, atol=1.0e-12)
                    else:
                        assert old[k] == ("" if v is None else str(v))
    else:
        with (folder / "summary.csv").open("x") as fp:
            w = csv.DictWriter(fp, stats[0], lineterminator="\n")
            w.writeheader()
            w.writerows(stats)
        with (folder / "audit.json").open("x") as fp:
            json.dump(dict(**meta, offline_s=perf_counter() - t), fp, indent=2, allow_nan=False)
            fp.write("\n")
    print(f"V{version} verified")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("version", type=int, choices=[30, 36])
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    main(args.version, args.check)
