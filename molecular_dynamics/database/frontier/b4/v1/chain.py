"""Reversible synthetic chain, exact first-crossing law and independent shooting."""

from dataclasses import dataclass
from heapq import heappop, heappush

import numpy as np
from scipy.stats import beta

ROOT = 2026123004
CASES = ("twin", "tilt", "high", "blocked")
X = np.repeat(np.arange(-8, 9), 13)
Y = np.tile(np.arange(-6, 7), 17)
A, B = X <= -6, X >= 6
FREE = ~(A | B)
GATE = np.where(X == 0)[0]
EDGE = np.where(X == -6)[0]
LANE = np.where(Y <= -2, 0, np.where(Y >= 2, 2, 1))
N = len(X)


def stream(*key):
    return np.random.default_rng([ROOT, *key])


@dataclass
class Model:
    case: str
    u: np.ndarray
    pi: np.ndarray
    p: np.ndarray
    dest: np.ndarray
    cdf: np.ndarray


def model(case):
    if case not in CASES:
        raise ValueError(case)
    h = 7 if case == "high" else 2
    s = 0.20 if case == "tilt" else 0
    u = h * (1 - (X / 6) ** 2) ** 2 + 0.115 * Y**2
    u += 8 * np.exp(-((X / 2.3) ** 2) - (Y / 1.85) ** 2)
    u += s * Y * np.exp(-(((X - 1) / 3) ** 2))
    pi = np.exp(-u)
    pi /= pi.sum()
    allowed = abs(X[:, None] - X) + abs(Y[:, None] - Y) == 1
    if case == "blocked":
        blocked = GATE[Y[GATE] < 2]
        allowed[blocked - 13, blocked] = allowed[blocked, blocked - 13] = False
    p = allowed * np.minimum(1, np.exp(u[:, None] - u)) / 4
    np.fill_diagonal(p, 1 - p.sum(1))
    assert np.max(abs(pi[:, None] * p - pi * p.T)) < 1e-15
    dest = np.tile(np.arange(N)[:, None], (1, 5))
    probs = np.zeros((N, 5))
    for i in range(N):
        indices = np.flatnonzero(p[i])
        dest[i, : len(indices)] = indices
        probs[i, : len(indices)] = p[i, indices]
    return Model(case, u, pi, p, dest, probs.cumsum(1)[:, :-1].clip(max=1.0))


def dirichlet(p, zero, one):
    inner = ~(zero | one)
    answer = one.astype(float)
    answer[inner] = np.linalg.solve(
        np.eye(inner.sum()) - p[inner][:, inner], p[inner][:, one].sum(1)
    )
    return answer


def edge_mass(m, left):
    return m.pi[left] * m.p[left, left + 13]


def reference(m):
    """Compute channel weights two ways, without using any observed trajectory."""
    p = m.p
    q = dirichlet(p, A, B)
    r = dirichlet(p, X >= 0, A)
    cut = GATE - 13
    flow = edge_mass(m, cut) * r[cut] * q[GATE]
    # Independent forward occupation before the first visit to the cut.
    occ = np.zeros(N)
    occ[EDGE + 13] = edge_mass(m, EDGE)
    left = (X < 0) & ~A
    visits = np.linalg.solve(np.eye(left.sum()) - p[left][:, left].T, occ[left])
    np.testing.assert_allclose((visits @ p[left][:, GATE]) * q[GATE], flow, atol=1e-17, rtol=1e-10)
    total = occ @ q
    np.testing.assert_allclose(flow.sum(), total, rtol=1e-10, atol=0)
    length = [0.0, 0.0]
    move = p[FREE][:, FREE]
    hit = p[FREE][:, B].sum(1)
    active = occ[FREE]
    while active.sum() > total * 1e-12:
        length.append(active @ hit / total)
        active = active @ move
        if len(length) > 20000:
            raise RuntimeError("tail bound failed")
    assert abs(sum(length) - 1) < 2e-12
    return q, flow / total, np.cumsum(length), total


def step(m, idx, rng):
    u = rng.random((len(idx), 1))
    k = (u >= m.cdf[idx]).sum(1)
    return m.dest[idx, k]


def bounds(b, u, n):
    # Simultaneous outer Clopper-Pearson bounds on P(B now) and P(B now or unresolved).
    a = 0.05 / (2 * len(CASES) * len(GATE) * 2 * 2)
    low = beta.ppf(a, b, n - b + 1) if b else 0.0
    high = beta.ppf(1 - a, b + u + 1, n - b - u) if b + u < n else 1.0
    return float(low), float(high)


def held_shots(m, case_id):
    rows = []
    for part, size in enumerate((512, 4096)):
        rng = stream(case_id, 90, part)
        states = np.repeat(GATE, size)
        ticks = np.zeros(len(states), dtype=int)
        for tick in range(1, 513):
            active = np.flatnonzero(FREE[states])
            states[active] = step(m, states[active], rng)
            ticks[active] += 1
            if tick not in (32, 512):
                continue
            for idx, batch, steps in zip(
                GATE, states.reshape(-1, size), ticks.reshape(-1, size), strict=True
            ):
                b, a = int(B[batch].sum()), int(A[batch].sum())
                u = size - a - b
                lo, hi = bounds(b, u, size)
                rows.append(
                    dict(
                        case=m.case,
                        y=int(Y[idx]),
                        batch=("pilot", "holdout")[part],
                        tick=tick,
                        n=size,
                        a=a,
                        b=b,
                        unresolved=u,
                        steps=int(steps.sum()),
                        lower=b / size,
                        upper=(b + u) / size,
                        low95=lo,
                        high95=hi,
                        candidate=bool(lo >= 0.35 and hi <= 0.65),
                    )
                )
    return rows


def initial(m, straight=False):
    """Lexicographic minimax energy, then minimum steps. Use a threshold search."""
    root, dest = EDGE[6], EDGE[6] + 12 * 13
    if straight:
        path = np.arange(root, dest + 1, 13)
        return path if np.all(m.p[path[:-1], path[1:]] > 0) else None
    # First settle the minimum achievable barrier, then BFS under that barrier.
    cost = np.full(N, np.inf)
    cost[root] = m.u[root]
    queue = [(cost[root], root)]
    while queue:
        value, i = heappop(queue)
        if i == dest:
            break
        if value > cost[i]:
            continue
        for j in m.dest[i]:
            v = max(value, m.u[j])
            if (FREE[j] or j == dest) and v < cost[j]:
                cost[j] = v
                heappush(queue, (v, j))
    if not np.isfinite(cost[dest]):
        raise ValueError("unreachable")
    parent = {root: None}
    todo = [root]
    for i in todo:
        for j in m.dest[i]:
            if (FREE[j] or j == dest) and m.u[j] <= cost[dest] and j not in parent:
                parent[j] = i
                todo.append(j)
    path = []
    while dest is not None:
        path.append(dest)
        dest = parent[dest]
    return np.array(path[::-1])
