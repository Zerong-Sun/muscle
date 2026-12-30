"""Separate evidence streams. Temporal windows never inherit checkpoint force labels."""

import io
import json
import os
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile, ZipInfo

import numpy as np
from study import BASE, bootstrap, read, write

TEST = BASE / "d1/v2/transfer/runs/2026-12-29-D1-E02"
ARCHIVE = BASE.parents[1] / "gpu/diagnosis/results/v12/readings.npz"
TOP = BASE.parents[1] / "data/v1"
MODES = ["full", "xor", "rounded", "windows", "events_only", "representatives"]


def pack(z, name, **args):
    buf = io.BytesIO()
    np.savez_compressed(buf, **args)
    z.writestr(ZipInfo(name), buf.getvalue())
    return buf.tell()


def load(z, name):
    with np.load(io.BytesIO(z.read(name))) as data:
        return dict(data)


def xor(x):
    u = x.view("u" + str(x.itemsize))
    return np.concatenate([u[:1], u[1:] ^ u[:-1]])


def restore(u):
    return np.bitwise_xor.accumulate(u, axis=0).view("f" + str(u.itemsize))


def contacts(a, x):
    i, j = np.triu_indices(len(a), 4)
    d = np.linalg.norm(a[i] - a[j], axis=1)
    near = (d >= 0.65) & (d < 0.95)
    i, j, d = i[near], j[near], d[near]
    s = np.argmin(abs(d - 0.8))
    c = np.linalg.norm(x[:, i] - x[:, j], axis=2) < 0.8
    return c, s, i[s], j[s]


def predict(out):
    files = [TEST / "input/prepared.npz", ARCHIVE]
    a = np.load(files[0])
    costs = []
    windows = []
    rng = np.random.default_rng(294)
    with ZipFile(out / "evidence.zip", "x") as z:
        for d in sorted(a.files):
            for rep in [1, 2]:
                files.extend([TEST / d / f"320_{rep}.npz", TEST / d / f"320_{rep}.json"])
                x = np.load(files[-2])["xyz"]
                meta = json.loads(files[-1].read_text())
                assert len(x) == 50 and meta["valid_time"] and meta["saved_ps"] == 0.2
                c, s, i, j = contacts(a[d], x)
                event = np.r_[False, np.diff(c[:, s])]
                has = event.reshape(10, 5).any(1)
                sample = rng.random(10) < 0.25
                for w in range(10):
                    windows.append(
                        dict(
                            domain=d,
                            rep=rep,
                            i0=i,
                            j0=j,
                            window=w,
                            event=int(has[w]),
                            included=int(has[w] or sample[w]),
                            pi=1 if has[w] else 0.25,
                            dt_ps=0.2,
                            observed_ps=9.8,
                        )
                    )
                for mode in MODES:
                    t = perf_counter()
                    keep = np.ones(50, bool)
                    wt = np.ones(50)
                    if mode in ["windows", "events_only"]:
                        chosen = has | sample if mode == "windows" else has
                        core = np.repeat(chosen, 5)
                        keep = core | np.r_[core[1:], False] | np.r_[False, core[:-1]]
                        wt = np.where(core, np.repeat(np.where(has, 1.0, 4.0), 5), 0.0)
                    elif mode == "representatives":
                        keep = np.arange(50) % 5 == 2
                        wt[:] = 5
                    vals = x[keep]
                    if mode == "rounded":
                        vals = np.round(vals, 3)
                    if mode == "xor":
                        vals = xor(vals)
                    name = f"{d}-{rep}-{mode}"
                    size = pack(
                        z,
                        name,
                        x=vals,
                        index=np.flatnonzero(keep),
                        weight=wt[keep],
                        n=50,
                        spacing=0.2,
                    )
                    costs.append(
                        dict(
                            domain=d,
                            rep=rep,
                            mode=mode,
                            frames=sum(keep),
                            payload_bytes=size,
                            encode_s=perf_counter() - t,
                        )
                    )
        x = np.load(ARCHIVE)["coord"]
        for mode, arr in [("xor", xor(x)), ("rounded", np.round(x, 3))]:
            t = perf_counter()
            size = pack(z, "force-" + mode, x=arr)
            costs.append(
                dict(
                    domain="v12",
                    rep=0,
                    mode=mode,
                    frames=len(x),
                    payload_bytes=size,
                    encode_s=perf_counter() - t,
                )
            )
    write(out / "windows.csv", windows)
    write(out / "storage.csv", costs)
    return files


def check_force(out, z):
    import openmm as mm
    from openmm import app, unit
    from v12 import probe

    inc = Path(os.environ.get("GMX_INC", "/opt/homebrew/share/gromacs/top"))
    gro = app.GromacsGroFile(str(TOP / "warm.gro"))
    top = app.GromacsTopFile(
        str(TOP / "topol.top"), periodicBoxVectors=gro.getPeriodicBoxVectors(), includeDir=str(inc)
    )
    system = top.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=1 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        ewaldErrorTolerance=1e-5,
    )
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    nb.setPMEParameters(probe.ALPHA, *probe.GRID)
    a = np.load(ARCHIVE)
    f0, e0 = a[str(a["reference_full"])], a["reference_energy_full"]
    rows = []
    for mode in ["xor", "rounded"]:
        t = perf_counter()
        x = load(z, "force-" + mode)["x"]
        if mode == "xor":
            x = restore(x)
            assert x.tobytes() == a["coord"].tobytes()
        f, e = probe.evaluate(system, x)
        elapsed = perf_counter() - t
        for i in range(len(x)):
            df = f[i] - f0[i]
            rows.append(
                dict(
                    mode=mode,
                    frame=i,
                    openmm=mm.__version__,
                    batch_s=elapsed,
                    max_df=abs(df).max(),
                    abs_dE=abs(e[i] - e0[i]),
                    sqerr=np.sum(df**2),
                    sqref=np.sum(f0[i] ** 2),
                    relative=np.linalg.norm(df) / np.linalg.norm(f0[i]),
                )
            )
    write(out / "force.csv", rows)
    return [TOP / x for x in ["warm.gro", "topol.top", "topol_Protein.itp", "topol_Other2.itp"]] + [
        Path(probe.__file__).resolve()
    ]


def score(out):
    import sys

    sys.path.insert(0, str(BASE.parent))
    a = np.load(TEST / "input/prepared.npz")
    rows = []
    with ZipFile(out / "evidence.zip") as z:
        for r in read(out / "storage.csv"):
            d, mode, rep = r["domain"], r["mode"], int(r["rep"])
            if d == "v12":
                continue
            x = np.load(TEST / d / f"320_{rep}.npz")["xyz"]
            y = np.load(TEST / d / f"320_{3 - rep}.npz")["xyz"]
            c, s, _, _ = contacts(a[d], x)
            target = contacts(a[d], y)[0].mean(0)
            truth = np.flatnonzero(np.diff(c[:, s])) + 1
            t = perf_counter()
            obj = load(z, f"{d}-{rep}-{mode}")
            idx, w = obj["index"], obj["weight"]
            vals = restore(obj["x"]) if mode == "xor" else obj["x"]
            if mode == "xor":
                assert vals.tobytes() == x.tobytes()
            assert obj["n"] == 50 and obj["spacing"] == 0.2
            dec = contacts(a[d], vals)[0]
            events = idx[1:][(np.diff(idx) == 1) & np.diff(dec[:, s])]
            # The weighted sample mean is the constant-probability least squares fit per pair.
            if w.sum():
                fit = np.average(dec, axis=0, weights=w)
                err = abs(fit - c.mean(0)).mean()
                loss = abs(fit - target).mean()
            else:
                err = loss = ""

            def gaps(v):
                return 0.2 * np.diff(v).max() if len(v) >= 2 else ""

            rows.append(
                dict(
                    **r,
                    weight_sum=w.sum(),
                    event_count=len(truth),
                    events=" ".join(map(str, events)),
                    exact=int(np.array_equal(events, truth)),
                    max_gap_ps=gaps(events),
                    reference_gap_ps=gaps(truth),
                    contact_mae=err,
                    heldout_mae=loss,
                    full_mae=abs(c.mean(0) - target).mean(),
                    observed_ps=(int(obj["n"]) - 1) * float(obj["spacing"]),
                    read_fit_s=perf_counter() - t,
                )
            )
        refs = check_force(out, z)
    write(out / "roundtrip.csv", rows)
    summary = []
    for mode in MODES:
        group = [r for r in rows if r["mode"] == mode]
        for metric in ["contact_mae", "loss_delta"]:
            vals = []
            for d in sorted(a.files):
                subset = [r for r in group if r["domain"] == d and r["heldout_mae"] != ""]
                if len(subset) == 2:
                    vals.append(
                        np.mean(
                            [
                                r["contact_mae"]
                                if metric == "contact_mae"
                                else r["heldout_mae"] - r["full_mae"]
                                for r in subset
                            ]
                        )
                    )
            if vals:
                summary.append(
                    dict(
                        mode=mode,
                        metric=metric,
                        domains=len(vals),
                        complete=sum(r["exact"] for r in group),
                        total_bytes=sum(int(r["payload_bytes"]) for r in group),
                        **bootstrap(vals),
                    )
                )
    write(out / "summary.csv", summary)
    return refs
