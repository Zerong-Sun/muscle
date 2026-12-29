"""Private synthetic laws and observations, with paired budgets and frame readings."""

import numpy as np
from c3_shared import AGES
from design import EXTRA, LAGS, TEST, TRAIN, contexts
from reference import draw, hazard, holdout, training

SEED = 20261229033
WORLDS = ("double", "outside", "triple_strong", "triple_weak", "memory_strong", "memory_weak")
BUDGETS = (96, 384, 1536)
FRAMES = (0.05, 0.5)


def _family(world):
    if world not in WORLDS:
        raise ValueError("unknown synthetic law")
    return "double" if world == "outside" else world.split("_")[0]


def _stream(world, rep, phase, dev, offset=0):
    # Strong and weak share random inputs. The two double worlds share only training.
    slot = ("double", "triple", "memory").index(_family(world))
    if world == "outside" and phase >= 10:
        slot = 3
    return np.random.default_rng([SEED, slot, rep, phase, int(dev), offset])


def law(world, rep, dev=False):
    """Return ordered entrances, per-entrance risks, and per-entrance change times."""
    family = _family(world)
    ctx = contexts(2 if family == "double" else 3)
    states = np.asarray(ctx)[:, 0]
    rates = hazard(family, ctx)
    if family == "double":
        cuts = np.zeros(len(ctx))
        if world == "outside":
            cuts[states == 0] = 15
            rates[states == 0, 1] *= 5
    else:
        rng = _stream(world, rep, 0, dev)
        early, late = rng.uniform(0.65, 1.35), rng.uniform(2.65, 3.45)
        cuts = rng.permutation([early, rng.uniform(1.8, 2.2), late])[states]
        if world.endswith("_weak"):
            rates[:, 1] = rates[:, 0] + 0.2 * (rates[:, 1] - rates[:, 0])
    return ctx, rates, cuts


def _frames(rng, ctx, rates, cuts, first, dest, deadline):
    """Observe both grids on identical continuous paths, including unobserved returns."""
    n = rates.shape[-1]
    lookup = np.full((n, n, 4), -1, dtype=int)
    for k, (state, prev, direction, water) in enumerate(ctx):
        lookup[state, prev, direction + 1 + water] = k
    origin = np.repeat(np.asarray(ctx)[:, 0], first.shape[1])
    stop = deadline.ravel()
    times = np.tile(stop, (len(FRAMES), 1))
    labels = np.full(times.shape, -1, dtype=np.int8)
    active = np.flatnonzero(first.ravel() <= stop)
    now = first.ravel()[active]
    current, previous = dest.ravel()[active], origin[active]
    for _ in range(1000):
        if not len(active):
            break
        ids = lookup[current, previous, rng.integers(4, size=len(active))]
        wait, nxt = draw(rng, rates, cuts, ids)
        end = now + wait
        for col, dt in enumerate(FRAMES):
            # The state occupies [now, end). Integer tick counts avoid drifting grids.
            scale = round(1 / dt)
            tick = np.ceil(now * scale) / scale
            seen = (
                (labels[col, active] < 0)
                & (current != origin[active])
                & (tick < end)
                & (tick <= stop[active])
            )
            rows = active[seen]
            times[col, rows] = tick[seen] - dt / 2
            labels[col, rows] = current[seen]
        keep = (end <= stop[active]) & (labels[:, active] < 0).any(axis=0)
        active, now = active[keep], end[keep]
        previous, current = current[keep], nxt[keep]
    else:
        raise RuntimeError("frame observation exceeded path cap")
    return {
        f"frame{dt}": (times[i].reshape(first.shape), labels[i].reshape(first.shape))
        for i, dt in enumerate(FRAMES)
    }


def variants(world, rep, dev=False):
    """Censor one launch panel. Keep identical unknown-onset records in every variant."""
    ctx, rates, cuts = law(world, rep, dev)
    shape = (len(ctx), TRAIN)
    ids = np.repeat(np.arange(len(ctx)), TRAIN)
    wait, dest = draw(_stream(world, rep, 1, dev), rates, cuts, ids)
    wait, dest = wait.reshape(shape), dest.reshape(shape)
    deadline = _stream(world, rep, 2, dev).choice([1.0, 10.0], size=shape, p=[0.35, 0.65])
    unknown = training(_stream(world, rep, 3, dev), rates, cuts, 0, EXTRA)
    observed = np.minimum(wait, deadline)
    labels = np.where(wait <= deadline, dest, -1).astype("i1")

    def packet(t, j):
        return {
            "duration": np.column_stack((t, unknown["duration"])),
            "dest": np.column_stack((j, unknown["dest"])),
            "known": np.column_stack((np.ones(t.shape, dtype=bool), unknown["known"])),
        }

    if _family(world) == "double":
        return {"full": packet(observed, labels)}
    panels = {f"n{k}": packet(observed[:, :k], labels[:, :k]) for k in BUDGETS}
    if world.endswith("_strong"):
        panels["n2"] = packet(observed[:, :2], labels[:, :2])
        grids = _frames(_stream(world, rep, 4, dev), ctx, rates, cuts, wait, dest, deadline)
        for name, (t, j) in grids.items():
            panels[name] = packet(t, j)
        shuffled = labels.copy()
        rng = _stream(world, rep, 5, dev)
        for row in shuffled:
            mask = row >= 0
            row[mask] = rng.permutation(row[mask])
        panels["shuffle"] = packet(observed, shuffled)
    return panels


def validation(world, rep, stage, dev=False):
    """Independent launches from entry and conditional launches after each attained age."""
    if stage not in ("calibration", "test"):
        raise ValueError("unrecognized validation stage")
    phase = 10 if stage == "calibration" else 11
    ctx, rates, cuts = law(world, rep, dev)
    result = holdout(_stream(world, rep, phase, dev), rates, cuts, ctx, TEST, LAGS)
    ids = np.repeat(np.arange(len(ctx)), TEST)
    for age in AGES:
        if age == 0:
            continue
        # Only the remaining length of the early segment changes after survival.
        rng = _stream(world, rep, phase, dev, int(age))
        wait, dest = draw(rng, rates, np.maximum(cuts - age, 0), ids)
        result[f"t{age:g}"] = wait
        result[f"j{age:g}"] = dest.astype("i1")
    return result
