"""Paired force pulses, fresh momenta, and an independent reverse replay per shot."""

import csv
import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter as now

import field30 as f
import numpy as np

sys.path[:0] = [str(f.ROOT / p) for p in ("v27", "v31")]


def setup(name, ca, pairs):
    import split27 as split
    import worker31 as w

    mm = w.mm
    raw = w.system(name, pairs + 1, ca)
    digest = hashlib.sha256(mm.XmlSerializer.serialize(raw).encode()).hexdigest()
    top, _ = w.load_domain(f.INTERNAL / "data", name)
    for i, force in enumerate(raw.getForces()):
        if isinstance(force, mm.CMMotionRemover):
            raw.removeForce(i)
            break
    mass = np.array([raw.getParticleMass(i)._value for i in range(raw.getNumParticles())])
    resid = np.array([a.residue.index for a in top.atoms()])
    assert np.array_equal(resid[ca], np.arange(1, len(ca) + 1))
    delta, cos, robust = f.field(name)
    u = f.per_atom(robust, resid, mass)
    impulse = mass[:, None] * u
    force = mm.CustomExternalForce("-pulse*(x*fx+y*fy+z*fz)")
    force.addGlobalParameter("pulse", 0.0)
    for p in ("fx", "fy", "fz"):
        force.addPerParticleParameter(p)
    for i, v in enumerate(impulse):
        force.addParticle(i, v)
    force.setForceGroup(1)
    raw.addForce(force)
    it = split.integrator(mm)
    ctx = mm.Context(raw, it, w.PLATFORM, dict(w.PROPS, Threads="1"))
    return (
        ctx,
        it,
        digest,
        dict(delta=delta, cos=cos, field=u, impulse=impulse, mass=mass, resid=resid),
        mm.__version__,
    )


def snap(ctx):
    st = ctx.getState(positions=True, velocities=True, energy=True, groups={0})
    return (
        st.getPositions(asNumpy=True)._value,
        st.getVelocities(asNumpy=True)._value,
        st.getPotentialEnergy()._value,
        st.getKineticEnergy()._value,
    )


def launch(name, folder, source=None):
    t0 = now()
    if source is None:
        source = f.ROOT / "v31/results" / name
    fingerprint = json.loads((source / "minimized.json").read_text())
    assert f.sha(source / "minimized.npz") == fingerprint["sha256"]
    with np.load(source / "minimized.npz") as z:
        ids = z["ids"]
        bank = z["starts"]
        targets = z["target"]
        ca = z["ca"]
    _, c0, pairs = f.geometry(name)
    assert np.array_equal(ca, c0)
    ctx, it, system, extra, version = setup(name, ca, pairs)
    assert system == fingerprint["system_sha256"]
    out = folder / name
    out.mkdir(parents=True, exist_ok=False)
    metadata = dict(
        domain=name,
        system_sha256=system,
        inputs=fingerprint["sha256"],
        openmm=version,
        cpu_threads=1,
        setup_s=now() - t0,
    )
    rows = []
    starts = []
    v0s = []
    ends = []
    vel = []
    retained = []
    profiles = []
    for z, (idx, x_init, target) in enumerate(zip(ids, bank, targets, strict=True)):
        t = now()
        ctx.setPositions(x_init)
        ctx.applyConstraints(1.0e-9)
        x = ctx.getState(positions=True).getPositions(asNumpy=True)._value
        d0 = f.distances(x[ca], pairs)
        seed, sgn, unif = f.choose(name, idx, d0)
        ctx.setVelocitiesToTemperature(320.0, seed)
        ctx.applyVelocityConstraints(1.0e-9)
        x0, v0, e0, k0 = snap(ctx)
        starts.append(x0)
        v0s.append(v0)
        shared = now() - t
        for arm in [0, 1] if z % 2 == 0 else [1, 0]:
            t = now()
            sign = sgn * arm
            values = f.waveform() * sign
            ctx.setPositions(x0)
            ctx.setVelocities(v0)
            obs = [d0]
            work = 0.0
            prior = x0
            for a in values:
                ctx.setParameter("pulse", a)
                it.step(f.L)
                y = ctx.getState(positions=True).getPositions(asNumpy=True)._value
                work += a * np.sum(extra["impulse"] * (y - prior))
                obs.append(f.distances(y[ca], pairs))
                prior = y
            ctx.setParameter("pulse", 0.0)
            y, w, e1, k1 = snap(ctx)
            dh = (e1 - e0) + (k1 - k0)
            assert np.isfinite([dh, work]).all()
            q, r, loga, take = f.decision(d0, obs[-1], sign, dh, unif)
            forward = now() - t
            t = now()
            ctx.setVelocities(-w)
            for a in values[::-1]:
                ctx.setParameter("pulse", a)
                it.step(f.L)
            ctx.setParameter("pulse", 0.0)
            xb, vb, _, _ = snap(ctx)
            assert np.isfinite(xb).all()
            err = abs(xb - x0).max()
            valid = int(err < 1.0e-4)
            accepted = int(valid and take)
            source_state = int(f.label(d0))
            state = int(f.label(obs[-1]))
            rows.append(
                dict(
                    id=int(idx),
                    target=int(target),
                    arm=arm,
                    seed=seed,
                    sign=sign,
                    u=unif,
                    source=source_state,
                    end=state,
                    q=q,
                    r=r,
                    e0=e0,
                    k0=k0,
                    e1=e1,
                    k1=k1,
                    work=work,
                    dh=dh,
                    error=dh - work,
                    log_alpha=loga,
                    take=take,
                    reverse_ok=valid,
                    back_nm=err,
                    back_velocity=abs(vb + v0).max(),
                    accept=accepted,
                    accepted_cross=int(accepted and state * source_state == -1),
                    move_nm=np.linalg.norm(obs[-1] - d0),
                    shared_s=shared,
                    forward_s=forward,
                    reverse_s=now() - t,
                )
            )
            profiles.append(obs)
            ends.append(y)
            vel.append(w)
            retained.append(y if accepted else x0)
        print(name, int(idx), round(now() - t0, 2), flush=True)
    np.savez_compressed(
        out / "states.npz",
        ids=ids,
        ca=ca,
        starts=starts,
        v0=v0s,
        profiles=profiles,
        ends=ends,
        v1=vel,
        retained=retained,
        **extra,
    )
    with (out / "shots.csv").open("x") as fh:
        if rows:
            writer = csv.DictWriter(fh, rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    metadata.update(n=len(ids), total_s=now() - t0)
    (out / "ledger.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    launch(sys.argv[1], Path(sys.argv[2]))
