"""Blind 1kwgA03 evaluation. Replay is never counted as new data."""

import argparse
import hashlib
import json
import platform
import re
import sys
from datetime import datetime
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent / "replicas"))
import followup as fw  # noqa: E402

f = fw.f
check = f.require
N = f.FRAMES
PDB = "fc677af6f3cfd97eafe2e8a7395e2054b5c51e380ad6e7a337cca6901e802893"
H5 = "f2c684f338d97aa4568ce425e301fdef29186cffeb7c208c5b57e76c890b796d"
EXPECTED = {
    "domain": fw.DOMAIN,
    "engine": "ACEMD",
    "force_field": "CHARMM22*",
    "solvent": "TIP3P",
    "save_ps": 1000,
    "coords_unit": "angstrom",
    "reference_sha256": H5,
    "pdbProteinAtoms_sha256": PDB,
    "start": "mdCATH_equilibration_end",
    "continuous": True,
}
TOL = 0.002  # angstrom, maximum absolute difference over all intra-frame C-alpha distances


def prepare():
    for path, sha in [
        (
            fw.BASE / "followup.py",
            "4ddc8380e5ddd9f24b649af31226b71ff04e521e496766bfc630f9ec8959834a",
        ),
        (fw.V1 / "LOCK.sha256", "15e5b3c77f4a6f21a453cb7d53948bec39b20c5edd8e0355f2a6659cac3a6854"),
        (fw.MD / "freeze.json", "b576cffd289b8d233f3d7e90ec62c94a5d9af0550ec805bbe343e2efcf79b22f"),
    ]:
        check(f.checksum(path) == sha, path)
    fw.validate_inputs()
    archive = fw.read(fw.MD / "states.json")
    cfg = archive["protocol"]
    prepared = {}
    for d, t, data in f.real():
        if d != fw.DOMAIN or t not in fw.TEMPS:
            continue
        case = next(a for a in archive["cases"] if a["case"] == f"{d}_{t}K")
        ids = [f"sampling/{d}/{t}/{r}" for r in range(5)]
        check(case["fit"] == ids[:2] and case["held_out"] == ids[2:], "split")
        check(case["feature_order"] == f.names(d, "geometry"), "feature order")
        models = fw.fit_variants({k: v[:2] for k, v in data.items()}, cfg, case)
        old = [{k: v[r] for k, v in data.items()} for r in fw.REPS]
        reports, _, failed, unstable = fw.classify(old, models, cfg, N)
        fw.check_v1(reports, case, failed, unstable)
        prepared[t] = (case, models, old)
    return cfg, prepared


def unique_fields(rows):
    check(len(rows) == 3, "exactly three runs")
    for k in ("run_id", "stream_id", "source_uri", "npz_sha256", "log_sha256"):
        vals = [r[k] for r in rows]
        check(all(isinstance(v, str) and v == v.strip() and len(v) > 0 for v in vals), k)
        check(len(set(vals)) == 3, f"reused {k}")
    for r in rows:
        check(re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]{2,79}", r["run_id"]), "new run ID")
        check(r["run_id"].lower() not in {f"r0{i}" for i in range(5)}, "old replica")
        check(re.match(r"^[a-zA-Z][a-zA-Z0-9+.-]*://.+", r["source_uri"]), "source URI")


def read_submission(folder):
    p = folder / "manifest.json"
    m = fw.read(p)
    review = fw.read(folder / "review.json")
    check(review["manifest_sha256"] == f.checksum(p), "review does not bind manifest")
    check(
        review["independence_checked"] is True
        and review["protocol_checked"] is True
        and review["blind_selection_checked"] is True,
        "manual review missing",
    )
    check(review["reviewer"].strip() and review["evidence"].strip(), "reviewer and evidence")
    when = datetime.fromisoformat(review["reviewed_at"])
    check(when.tzinfo is not None, "review timezone")
    check(m["temperature_K"] in fw.TEMPS, "temperature")
    check(
        all(m[k] == v and type(m[k]) is type(v) for k, v in EXPECTED.items()), "protocol mismatch"
    )
    unique_fields(m["runs"])
    for r in m["runs"]:
        for ext in ("npz", "log"):
            path = folder / (r["run_id"] + "." + ext)
            check(path.stat().st_size > 0 and f.checksum(path) == r[ext + "_sha256"], "source hash")
    return m, review


def load_run(path, temp):
    with np.load(path, allow_pickle=False) as src:
        check(set(src.files) == {"coords", "time_ps", "temperature_K"}, "unexpected arrays")
        x = src["coords"]
        t = src["time_ps"]
        check(
            src["temperature_K"].shape == () and src["temperature_K"].item() == temp,
            "temperature mismatch",
        )
        check(x.shape == (N, 799, 3) and x.dtype == np.float32 and np.isfinite(x).all(), "coords")
        check(
            t.shape == (N,)
            and np.issubdtype(t.dtype, np.integer)
            and t[0] >= 0
            and np.array_equal(t.astype(float) - float(t[0]), np.arange(N) * 1000.0),
            "time grid",
        )
    return x, int(t[0])


def distances(ca):
    i, j = np.triu_indices(ca.shape[1], 1)
    return np.linalg.norm(ca.astype(float)[:, i] - ca.astype(float)[:, j], axis=-1).astype(
        np.float32
    )


def overlaps(new, reference):
    # Filter candidates by a single long distance first, then check all C-alpha pairs.
    k = new.shape[1] // 2
    order = reference[:, k].argsort()
    sorted_d = reference[order, k].astype(float)
    for i, d in enumerate(new[:, k].astype(float)):
        lo, hi = np.searchsorted(sorted_d, [d - TOL - 1e-6, d + TOL + 1e-6])
        js = order[lo:hi]
        matches = np.flatnonzero(np.max(abs(reference[js] - new[i]), axis=1) <= TOL)
        if len(matches):
            return i, int(js[matches[0]])
    return None


def reject_copies(sig, bank):
    for i in range(1, len(sig)):
        check(not np.any(np.max(abs(sig[:i] - sig[i]), axis=1) <= TOL), f"repeat in run at {i}")
    for name, other in bank.items():
        match = overlaps(sig, other)
        check(match is None, f"overlap with {name} at {match}")


def features(x, top):
    import mdtraj as md

    area = f.exposure(md.Trajectory(x / 10, top))
    y, ca = f.geometry(x, top, area)
    y = np.rint(y * f.scales())
    check(np.isfinite(y).all() and np.max(abs(y)) <= 32767, "invalid geometry")
    with np.load(f.SOURCE / "observations.npz") as obs:
        _, pairs = f.contact_pairs(obs, fw.DOMAIN)
    i, j = pairs - 1
    return {
        "geometry": y / f.scales(),
        "contacts": (np.linalg.norm(ca[:, i] - ca[:, j], axis=-1) < 8).astype(float),
    }


def raw_inputs(ref, submission, prepared, log):
    import h5py
    import mdtraj as md

    check(f.checksum(ref) == H5, "reference HDF5 hash")
    log.update(mdtraj=md.__version__, h5py=h5py.__version__, reference_sha256=H5)
    with h5py.File(ref) as h:
        g = h[fw.DOMAIN]
        check(hashlib.sha256(g["pdbProteinAtoms"][()]).hexdigest() == PDB, "topology")
        top = f.topology(g)
        ca = [r.atom("CA").index for r in top.residues]
        bank = {
            "mdCATH": np.concatenate(
                [distances(g[f"{t}/{r}/coords"][:][:, ca]) for t in f.TEMPS for r in range(5)]
            )
        }
        log["old_frames_checked"] = len(bank["mdCATH"])
        if submission is None:
            runs = {}
            for t, (case, _, old) in prepared.items():
                tracks = []
                for i, r in enumerate(fw.REPS):
                    raw = g[f"{t}/{r}/coords"][:N]
                    check(
                        overlaps(distances(raw[:, ca]), bank["mdCATH"]) is not None,
                        "missed old data",
                    )
                    track = features(raw, top)
                    for key in track:
                        np.testing.assert_array_equal(track[key], old[i][key])
                    tracks.append(track)
                runs[t] = (case["held_out"], tracks)
            return runs
    manifest, review = read_submission(submission)
    log.update(manifest=manifest, review=review, first_ps=[])
    t = manifest["temperature_K"]
    xs = []
    ids = []
    for r in manifest["runs"]:
        rid = r["run_id"]
        x, start = load_run(submission / (rid + ".npz"), t)
        backbone = x[:, ca]
        lengths = np.linalg.norm(np.diff(backbone, axis=1), axis=-1)
        check(np.all((lengths > 2.5) & (lengths < 4.5)), "C-alpha spacing")
        sig = distances(backbone)
        reject_copies(sig, bank)
        bank["incoming/" + rid] = sig
        log["first_ps"].append(start)
        xs.append(x)
        ids.append(rid)
    check(len(set(log["first_ps"])) == 1, "unmatched clocks")
    return {t: (ids, [features(x, top) for x in xs])}


def run(out, ref=None, submission=None):
    start = fw.ex.clock()
    out.mkdir(parents=True, exist_ok=False)
    replay = submission is None
    kind = "v1_raw_replay" if replay and ref else "v1_replay" if replay else "blind_submission"
    log = dict(
        start=datetime.now().astimezone().isoformat(),
        mode=kind,
        status="rejected",
        python=platform.python_version(),
        numpy=np.__version__,
        code=f.checksum(Path(__file__)),
        additional_runs=0,
        release=False,
        gpu_hours=0,
    )
    try:
        check(replay or ref is not None, "reference required")
        cfg, prepared = prepare()
        batches = (
            raw_inputs(ref, submission, prepared, log)
            if ref
            else {t: (case["held_out"], old) for t, (case, _, old) in prepared.items()}
        )
        results = []
        for t, (ids, tracks) in batches.items():
            case, models, _ = prepared[t]
            reports, life, failed, unstable = fw.classify(tracks, models, cfg, N)
            q = fw.modes.project(np.stack([x["geometry"] for x in tracks]), case["model"])
            labels, events, _, _ = fw.ex.measure(q, case["model"], cfg["primary"], cfg)
            if replay:
                fw.check_v1(reports, case, failed, unstable)
                with np.load(fw.MD / "projections.npz") as saved:
                    np.testing.assert_allclose(
                        q, saved[case["case"] + "_q"], atol=1e-10, rtol=1e-10
                    )
                    np.testing.assert_array_equal(labels, saved[case["case"] + "_labels"])
            for name, rows in (("variants", reports), ("lifetimes", life)):
                fw.write(out / f"{t}-{name}.csv", [dict(mode=kind, **x) for x in rows])
            fw.write(
                out / f"{t}-projections.csv",
                [
                    dict(mode=kind, run_id=rid, frame=i, q=value)
                    for rid, row in zip(ids, q, strict=True)
                    for i, value in enumerate(row)
                ],
            )
            passed = not failed and not unstable
            results.append(
                dict(
                    temperature_K=t,
                    train=case["fit"],
                    held_out=ids,
                    passes_all=passed,
                    failed=failed,
                    unstable=unstable,
                    diagnostic_events=events,
                    decision="replay_only"
                    if replay
                    else "candidate_for_review"
                    if passed
                    else "continuous_only",
                )
            )
        log.update(
            status="replayed" if replay else "evaluated",
            results=results,
            additional_runs=0 if replay else 3,
        )
    except Exception as exc:
        log["error"] = str(exc)
        raise
    finally:
        log.update(files={p.name: f.checksum(p) for p in out.iterdir()}, **fw.ex.duration(start))
        (out / "run.json").write_text(json.dumps(log, indent=2, allow_nan=False) + "\n")
    return log


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--reference", type=Path, help="original 1kwgA03.h5")
    choice = cli.add_mutually_exclusive_group(required=True)
    choice.add_argument("--replay", action="store_true")
    choice.add_argument("--submission", type=Path)
    a = cli.parse_args()
    result = run(a.output, a.reference, a.submission)
    print(result["mode"], result["status"], result["additional_runs"], "additional")
