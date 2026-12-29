"""The blind policy receives only A, a callable force and a seed."""

import math
import random

import numpy as np

ARMS = ("restart", "direct", "frontier", "hybrid")
ROUNDS, STEPS, STRIDE = 16, 128, 16
COST = 3 * STEPS
DT = 0.004
NOISE = math.sqrt(2 * DT)


def propagate(force, start, rng):
    """Euler-Maruyama; all segments, including both checks, use identical dynamics."""
    frames = []
    z = start
    for step in range(1, STEPS + 1):
        z += DT * force(z) + NOISE * complex(rng.gauss(0, 1), rng.gauss(0, 1))
        if step % STRIDE == 0:
            frames.append(z)
    return np.array(frames, dtype=np.complex128)


def initial(arm, a, history, rng):
    """Select a launch point without consulting any validation trajectories."""
    i = len(history)
    if arm == "direct" or (arm == "hybrid" and i % 2 == 0):
        return a + 1.5 * complex(rng.gauss(0, 1), rng.gauss(0, 1)), -1, -1
    if arm == "restart" or not history:
        return a, -1, -1
    # Explore new directions periodically, otherwise extend the farthest point.
    pool = np.array(history) - a
    if (i // 2 if arm == "hybrid" else i) % 3 == 0:
        theta = rng.uniform(0, 2 * math.pi)
        merit = pool.real * math.cos(theta) + pool.imag * math.sin(theta)
    else:
        merit = np.abs(pool)
    j, k = map(int, np.unravel_index(merit.argmax(), merit.shape))
    return complex(history[j][k]), j, k


def screen(a, segments):
    """Recompute the blind decisions from stored snapshots."""
    explore, probe1, probe2 = segments
    tail = explore[-4:]
    z = complex(tail.mean())
    candidate = abs(z - a) >= 1.2 and max(abs(tail - z)) <= 0.5
    passes = []
    for path in (probe1, probe2):
        near = (np.abs(path - z) <= 0.65) & (np.abs(path - a) >= 1.2)
        passes.append(int(near[-1] and near.sum() >= 6))
    return z, int(candidate), *passes


def search(arm, a, force, seed):
    history = []
    for i in range(ROUNDS):
        # Pair identical random streams across methods, independent streams across probes.
        base = (seed * ROUNDS + i) * 4
        start, parent, frame = initial(arm, a, history, random.Random(base))
        explore = propagate(force, start, random.Random(base + 1))
        history.append(explore)
        tip = complex(explore[-1])
        probes = [propagate(force, tip, random.Random(base + j)) for j in (2, 3)]
        paths = np.stack([explore, *probes])
        center, candidate, p1, p2 = screen(a, paths)
        record = dict(
            launch=i,
            parent=parent,
            frame=frame,
            start_x=start.real,
            start_y=start.imag,
            x=center.real,
            y=center.imag,
            candidate=candidate,
            retain1=p1,
            retain2=p2,
            call=int(candidate and p1 and p2),
            spent=(i + 1) * COST,
        )
        yield record, paths
