"""Blind local-state search on one public all-atom A. No evaluator imports."""

import csv
import hashlib
import json
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

HERE = Path(__file__).resolve().parent
ARMS = ["restart", "direct", "frontier", "hybrid", "reap_like"]
SEEDS = list(range(6731, 6735))
CENTERS = np.array([-60, 60, 180])
ROUNDS = 3
STRIDE = 50


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save_csv(path, rows):
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def delta(x, y):
    return (x - y + 180) % 360 - 180


def angles(x, idx):
    a, b, c, d = np.moveaxis(x[..., idx, :], -2, 0)
    u = c - b
    u = u / np.linalg.norm(u, axis=-1, keepdims=True)
    v = a - b
    v = v - u * np.sum(u * v, axis=-1, keepdims=True)
    w = d - c
    w = w - u * np.sum(u * w, axis=-1, keepdims=True)
    return np.degrees(np.arctan2(np.sum(np.cross(u, v) * w, axis=-1), np.sum(v * w, axis=-1)))


def wells(x):
    return CENTERS[np.abs(delta(x[..., None], CENTERS)).argmin(-1)]


def locate(top):
    ca = []
    idx = []
    sites = []
    move = []
    graph = [set() for _ in top.atoms()]
    for i, j in top.bonds():
        graph[i.index].add(j.index)
        graph[j.index].add(i.index)
    for r in top.residues():
        t = {a.name: a.index for a in r.atoms()}
        ca.append(t["CA"])
        if not 4 <= r.index + 1 <= 32 or r.name in ("ALA", "GLY", "PRO"):
            continue
        last = next(k for k in ("CG", "OG", "OG1", "CG1", "SG") if k in t)
        idx.append([t[k] for k in ("N", "CA", "CB", last)])
        sites.append(r.index + 1)
        seen = {t["CB"]}
        pending = [t["CB"]]
        while pending:
            j = pending.pop()
            for k in graph[j] - seen:
                if j == t["CB"] and k == t["CA"]:
                    continue
                pending.append(k)
                seen.add(k)
        if seen - set(t.values()):
            raise ValueError("cross-linked side chain")
        move.append(np.array(sorted(seen - {t["CB"]})))
    return np.array(ca), np.array(idx), np.array(sites), move


def native(system):
    index, custom = next(
        (i, f) for i, f in enumerate(system.getForces()) if isinstance(f, mm.CustomGBForce)
    )
    obc = mm.GBSAOBCForce()
    obc.setSolventDielectric(78.5)
    obc.setSoluteDielectric(1)
    obc.setNonbondedMethod(mm.GBSAOBCForce.NoCutoff)
    for i in range(custom.getNumParticles()):
        q, r, s = custom.getParticleParameters(i)
        obc.addParticle(q, r + 0.009, s / r)
    system.removeForce(index)
    system.addForce(obc)


class Model:
    def __init__(self, start, stream):
        p = app.PDBFile(str(start))
        self.ca, self.idx, self.sites, self.move = locate(p.topology)
        atoms = list(p.topology.atoms())
        self.heavy = np.array([a.element.atomic_number > 1 for a in atoms])
        self.res = np.array([a.residue.index + 1 for a in atoms])
        ff = app.ForceField("amber14/protein.ff14SB.xml", "implicit/obc2.xml")
        system = ff.createSystem(
            p.topology, nonbondedMethod=app.NoCutoff, constraints=app.HBonds, removeCMMotion=True
        )
        native(system)
        self.it = mm.LangevinMiddleIntegrator(320, 1, 0.002)
        self.it.setRandomNumberSeed(stream)
        self.it.setConstraintTolerance(1e-6)
        self.ctx = mm.Context(
            system, self.it, mm.Platform.getPlatformByName("CPU"), {"Threads": "1"}
        )
        self.ctx.setPositions(p.positions)
        self.ctx.applyConstraints(1e-6)
        self.x, _, self.base_energy = self.get()
        self.base = angles(self.x, self.idx)
        self.initial = wells(self.base)
        self.pairs = np.array(np.triu_indices(29, 4)) + 3
        self.d0 = self.dist(self.x)
        self.near = self.d0 <= 0.77

    def get(self):
        s = self.ctx.getState(getPositions=True, getVelocities=True, getEnergy=True)
        return (
            s.getPositions(asNumpy=True).value_in_unit(unit.nanometer),
            s.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond),
            s.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole),
        )

    def dist(self, x):
        i, j = self.ca[self.pairs]
        return np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1)

    def run(self, x, v, seed, n=10):
        self.ctx.setPositions(x)
        self.ctx.applyConstraints(1e-6)
        if v is None:
            self.ctx.setVelocitiesToTemperature(320, int(seed))
        else:
            self.ctx.setVelocities(v)
        frames = []
        energy = []
        for _k in range(n):
            self.it.step(STRIDE)
            y, v, e = self.get()
            frames.append(y)
            energy.append(e)
        if not np.isfinite(energy).all():
            raise ValueError("unstable trajectory")
        return np.array(frames), v, np.array(energy)

    def describe(self, f):
        ang = angles(f, self.idx)
        tail = ang[-4:]
        target = wells(ang[-1])
        passed = (
            (target != self.initial)
            & (np.abs(delta(tail, target)) <= 40).all(0)
            & (np.abs(delta(tail, self.base)) >= 60).all(0)
        )
        d = self.dist(f[-4:])
        c = f[-4:, self.ca]
        b = np.linalg.norm(np.diff(c, axis=1), axis=-1)
        i, j = np.triu_indices(35, 2)
        valid = bool(
            np.isfinite(f).all()
            and b.min() >= 0.27
            and b.max() <= 0.46
            and np.linalg.norm(c[:, i] - c[:, j], axis=-1).min() > 0.25
            and ((d[:, self.near] <= 0.95).mean(1) >= 0.70).all()
            and (np.linalg.norm(np.diff(c[:, 3:-3], axis=0), axis=-1).max(1) > 1e-6).all()
        )
        labels = (
            {(int(s), int(t)) for s, t in zip(self.sites[passed], target[passed], strict=False)}
            if valid
            else set()
        )
        feat = np.array(
            [
                float(
                    ((self.near & (d[-1] >= 0.83)) | ((self.d0 >= 0.83) & (d[-1] <= 0.77))).sum()
                ),
                np.linalg.norm(d[-1] - self.d0),
                len(labels),
            ]
        )
        return valid, labels, feat, ang

    def proposals(self, rng):
        pool = []
        records = []
        for num in range(64):
            k = int(rng.integers(len(self.idx)))
            site = self.sites[k]
            new = int(rng.choice(CENTERS[CENTERS != self.initial[k]]))
            angle = np.radians(delta(new + rng.uniform(-14, 14), self.base[k]))
            x = self.x.copy()
            ii = self.move[k]
            o = x[self.idx[k, 1]]
            u = x[self.idx[k, 2]] - o
            u = u / np.linalg.norm(u)
            y = x[ii] - o
            x[ii] = (
                o
                + y * np.cos(angle)
                + np.cross(u, y) * np.sin(angle)
                + np.outer(y @ u, u) * (1 - np.cos(angle))
            )
            a = x[ii[self.heavy[ii]]]
            b = x[self.heavy & (self.res != site)]
            gap = float(np.linalg.norm(a[:, None] - b, axis=-1).min())
            ah = x[ii]
            bh = x[self.res != site]
            atomgap = float(np.linalg.norm(ah[:, None] - bh, axis=-1).min())
            ok = gap >= 0.27 and atomgap >= 0.148
            de = None
            if ok:
                self.ctx.setPositions(x)
                de = self.get()[2] - self.base_energy
                ok = bool(np.isfinite(de) and de <= 120)
            records.append(
                dict(
                    proposal=num,
                    site=int(site),
                    state=new,
                    heavy_nm=gap,
                    any_nm=atomgap,
                    delta_kjmol=de,
                    legal=int(ok),
                    selected=0,
                )
            )
            if ok:
                pool.append((x, (int(site), new), num))
        return pool, records


def fmt(labels):
    return "|".join(f"{s}/{t}" for s, t in sorted(labels))


def trial(args):
    start, out, arm, seed = args
    t0, c0 = time.monotonic(), time.process_time()
    stream = 1000000 + 100 * seed + ARMS.index(arm)
    m = Model(start, stream)
    prior = []
    launched = set()
    seen = set()
    attempts = []
    ledger = []
    pools = []
    cost = []
    snapshots = []
    energies = []
    starts = []
    ends = []
    trial_id = f"{arm}_{seed}"
    for r in range(ROUNDS):
        rng = np.random.default_rng([seed, r])
        proposals = []
        if arm in ("hybrid", "direct"):
            pool, raw = m.proposals(rng)
            while pool and len(proposals) < (2 if arm == "hybrid" else 4):
                # Half the slots address a singly observed state, the rest explore.
                wish = (
                    {
                        k
                        for k in seen
                        if sum(k in p["labels"] and p["parent"] == -1 for p in prior) == 1
                    }
                    if len(proposals) % 2 == 0
                    else set()
                )
                best = max(
                    range(len(pool)), key=lambda j: (pool[j][1] in wish, pool[j][1] not in seen)
                )
                x, k, i = pool.pop(best)
                raw[i]["selected"] = 1
                proposals.append((x, None, k, -1))
                pool = [q for q in pool if q[1] != k]
            pools.extend([dict(round=r + 1, **q) for q in raw])
        valid = [p for p in prior if p["valid"]]
        if valid and arm in ("frontier", "hybrid", "reap_like"):
            feats = np.array([p["feat"] for p in valid])
            z = (feats - feats.mean(0)) / (feats.std(0) + 1e-6)
            if arm == "reap_like":
                w = np.abs(z).max(0) + 1e-6
                priority = np.abs(z) @ (w / w.sum())
            else:
                priority = z.sum(1) + np.array([len(p["labels"] - launched) for p in valid])
            for i in np.argsort(-priority, kind="stable"):
                if len(proposals) >= 3:
                    break
                p = valid[i]
                if p.get("used"):
                    continue
                proposals.append((p["x"], p["v"], None, p["id"]))
                p["used"] = True
        proposals.extend([(m.x, None, None, -1)] * (4 - len(proposals)))
        batch = []
        for slot in range(6):
            sid = r * 6 + slot
            kind = "explore"
            if slot < 4:
                x, v, injected, parent = proposals[slot]
            else:
                if slot == 4:
                    # Greedy for independent evidence, then coverage, then first segment.
                    selected = max(
                        batch,
                        key=lambda p: (
                            sum(
                                any(q["root"] != p["root"] and k in q["labels"] for q in prior)
                                for k in p["labels"] - launched
                            ),
                            len(p["labels"] - launched),
                            len(p["labels"]),
                        ),
                    )
                    candidate = selected["labels"]
                    launched.update(candidate)
                    shared = set(candidate)
                kind = "verify" if candidate else "pad"
                x, v, injected, parent = (
                    (selected["x"], None, None, selected["id"])
                    if candidate
                    else (m.x, None, None, -1)
                )
            root = ledger[parent]["root"] if parent >= 0 else sid
            vs = seed * 100 + sid if v is None else 0
            frames, v1, energy = m.run(x, v, vs)
            valid_seg, labels, feat, ang = m.describe(frames)
            snapshots.append(frames.astype("f4"))
            energies.append(energy)
            starts.append(x)
            ends.append(v1)
            ledger.append(
                dict(
                    segment=sid,
                    round=r + 1,
                    slot=slot,
                    kind=kind,
                    parent=parent,
                    root=root,
                    velocity_seed=vs,
                    injected=fmt([injected]) if injected else "",
                    valid=int(valid_seg),
                    tail=fmt(labels),
                    contacts=int(feat[0]),
                    distance=float(feat[1]),
                    energy_kjmol=float(energy[-1]),
                )
            )
            if slot < 4:
                p = dict(
                    id=sid,
                    root=root,
                    parent=parent,
                    labels=labels,
                    valid=valid_seg,
                    feat=feat,
                    x=frames[-1],
                    v=v1,
                )
                batch.append(p)
                prior.append(p)
                seen.update(labels)
            else:
                shared &= labels
        attempts.append(
            dict(
                round=r + 1,
                center=selected["id"] if candidate else -1,
                nomination=fmt(candidate),
                both=fmt(shared),
            )
        )
        cost.append(
            dict(
                trial=trial_id,
                arm=arm,
                seed=seed,
                stream=stream,
                round=r + 1,
                steps=(r + 1) * 3000,
                cpu_s=time.process_time() - c0,
                wall_s=time.monotonic() - t0,
            )
        )
    d = out / trial_id
    d.mkdir()
    save_csv(d / "segments.csv", ledger)
    save_csv(d / "challenges.csv", attempts)
    if pools:
        save_csv(d / "pool.csv", pools)
    np.savez_compressed(
        d / "trace.npz", frames=np.array(snapshots), initial=starts, final_v=ends, energy=energies
    )
    cost[-1].update(cpu_s=time.process_time() - c0, wall_s=time.monotonic() - t0)
    save_csv(d / "rounds.csv", cost)
    print(trial_id, "done", round(cost[-1]["wall_s"], 2), flush=True)
    return cost


if __name__ == "__main__":
    start, out = map(Path, sys.argv[1:3])
    n = int(sys.argv[3])
    out.mkdir(parents=True)
    t = time.monotonic()
    with ProcessPoolExecutor(n) as ex:
        rows = [
            q for z in ex.map(trial, [(start, out, a, s) for s in SEEDS for a in ARMS]) for q in z
        ]
    save_csv(out / "costs.csv", rows)
    info = dict(
        code=sha(__file__),
        plan=sha(HERE / "PLAN.md"),
        input=sha(start),
        workers=n,
        elapsed_s=time.monotonic() - t,
        python=sys.version,
        platform=platform.platform(),
        numpy=np.__version__,
        openmm=mm.__version__,
        files={str(p.relative_to(out)): sha(p) for p in sorted(out.rglob("*")) if p.is_file()},
    )
    (out / "freeze.json").write_text(json.dumps(info, indent=2) + "\n")
    print(sha(out / "freeze.json"))
