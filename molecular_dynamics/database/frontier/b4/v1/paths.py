"""Path proposals; only direct and cut give independent target paths by design."""

from bisect import bisect_right
from random import Random
from time import perf_counter

import numpy as np

from chain import A, B, EDGE, FREE, GATE, LANE, N, X, Y, edge_mass, initial, stream

METHODS = ("straight", "minimax", "bridge48", "tps", "direct", "cut", "recross", "uniform")
REPS = 16


def bridges(m, rng, n=128, length=48):
    # h[k,i] is the probability of hitting B in exactly k more steps without returning.
    h = np.zeros((length, N))
    h[0] = B
    for k in range(1, length):
        h[k] = (m.p @ h[k - 1]) * FREE
    prob = edge_mass(m, EDGE) * h[-1, EDGE + 13]
    rows = np.empty((n, length + 1), dtype=int)
    rows[:, 0] = rng.choice(EDGE, size=n, p=prob / prob.sum())
    rows[:, 1] = rows[:, 0] + 13
    for k in range(2, length + 1):
        idx = rows[:, k - 1]
        prob = m.p[idx] * h[length - k]
        prob = np.cumsum(prob, axis=1)
        rows[:, k] = (prob <= rng.random((n, 1)) * prob[:, -1:]).sum(1)
    return rows.tolist()


def propose(m, method, rng):
    """Returns paths, original trial indices, attempts, accepted moves and simulated steps."""
    if method in ("straight", "minimax"):
        path = initial(m, method == "straight")
        return ([], [], 1, 0, 0) if path is None else ([path.tolist()], [0], 1, 1, 0)
    if method == "bridge48":
        rows = bridges(m, rng)
        return rows, list(range(len(rows))), len(rows), len(rows), len(rows) * 48

    # Cheap scalar propagation avoids changing the law by cutting off long paths.
    rand = Random(int(rng.integers(2**63)))
    uniform = rand.random
    dest = m.dest.tolist()
    cdf = m.cdf.tolist()
    free = FREE.tolist()
    before = ((X < 0) & ~A).tolist()

    def shoot(i, allowed=free):
        path = [i]
        while allowed[i]:
            i = dest[i][bisect_right(cdf[i], uniform())]
            path.append(i)
            if len(path) > 100000:
                raise RuntimeError("trajectory guard reached; no truncation allowed")
        return path

    paths, ids = [], []
    work = accepted = 0
    if method == "tps":
        path = initial(m).tolist()
        for trial in range(128 + 512):
            i = path[rand.randrange(1, len(path) - 1)]
            back, forward = shoot(i), shoot(i)
            work += len(back) + len(forward) - 2
            if A[back[-1]] and B[forward[-1]]:
                new = back[::-1] + forward[1:]
                if uniform() < (len(path) - 2) / (len(new) - 2):
                    path = new
                    accepted += 1
            if trial >= 128:
                paths.append(path)
                ids.append(trial)
        return paths, ids, 640, accepted, work

    if method not in ("direct", "cut", "uniform", "recross"):
        raise ValueError(method)
    n = 8192 if method == "direct" else 1024
    left = EDGE if method == "direct" else GATE - 13
    mass = edge_mass(m, left)
    if method == "uniform":
        mass = (mass > 0).astype(float)
    edges = rng.choice(left, size=n, p=mass / mass.sum()).tolist()
    for trial, i in enumerate(edges):
        back = shoot(i, free if method == "recross" else before)
        work += len(back)  # selected edge plus the backward steps
        if not A[back[-1]]:
            continue
        forward = shoot(i + 13)
        work += len(forward) - 1
        if B[forward[-1]]:
            paths.append(back[::-1] + forward)
            ids.append(trial)
    return paths, ids, n, len(paths), work


def batch(m, cid, method, rep):
    start = perf_counter()
    key = (cid, METHODS.index(method), rep)
    paths, ids, attempts, accepted, work = propose(m, method, stream(*key))
    gen = perf_counter() - start
    nodes = []
    lanes, lengths, gates = [], [], []
    for trial, path in zip(ids, paths, strict=True):
        g = path[next(i for i, state in enumerate(path) if X[state] == 0)]
        lengths.append(len(path) - 1)
        lanes.append(int(LANE[g]))
        gates.append(int(Y[g]))
        nodes.append(
            dict(
                case=m.case,
                method=method,
                replicate=rep,
                trial=trial,
                gate_y=gates[-1],
                lane=lanes[-1],
                length=lengths[-1],
                nodes=path,
            )
        )
    if paths:
        assert all(A[p[0]] and B[p[-1]] for p in paths)
        assert FREE[np.concatenate([p[1:-1] for p in paths])].all()
        assert (
            m.p[np.concatenate([p[:-1] for p in paths]), np.concatenate([p[1:] for p in paths])] > 0
        ).all()
    detail = dict(
        case=m.case,
        method=method,
        replicate=rep,
        attempts=attempts,
        moves=accepted,
        records=len(paths),
        steps=work,
        lower=lanes.count(0),
        middle=lanes.count(1),
        upper=lanes.count(2),
        propose_s=gen,
        check_s=perf_counter() - start - gen,
    )
    return nodes, detail
