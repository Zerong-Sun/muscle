"""Direct conditional sampling of observed future event snippets, with renewal fallback.

Every time is in mdCATH observation intervals (1 ns). A model is diagnostic only.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DOMAIN = "1gcyA02"
HORIZON = 100
TIMES = np.arange(9, 300, 10)
STATES = ("closed", "open")
METHODS = ("hold", "constant", "state", "geometry", "context")
SEED = 2026123125


def sources():
    for line in (HERE / "sources.sha256").read_text().splitlines():
        sha, name = line.split()
        yield HERE / name, sha


def load_refs(domain):
    path, sha = next((p, h) for p, h in sources() if p.stem == domain)
    if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
        raise ValueError("unexpected reference")
    with np.load(path) as z:
        x = z["refs"]
    if x.shape[:2] != (5, 400) or x.shape[-1] != 3 or not np.isfinite(x).all():
        raise ValueError("expected 5 x 400 public CA frames")
    return x


def distances(x, pairs):
    i, j = np.asarray(pairs).T - 1
    return np.linalg.norm(np.asarray(x[..., i, :], float) - x[..., j, :], axis=-1)


def labels(d):
    return np.all(d >= 0.83, axis=-1).astype(np.int8) - np.all(d < 0.77, axis=-1).astype(np.int8)


def confirmations(raw):
    out = np.zeros_like(raw)
    out[1:] = np.where(raw[1:] == raw[:-1], raw[1:], 0)
    return out


def choose(domain, train):
    """Freeze a residue triplet before accessing any evaluation replica."""
    if len(train) != 2:
        raise ValueError("exactly two development replicas required")
    if domain == DOMAIN:
        return [[25, 51], [26, 51], [28, 51]]
    size = train.shape[-2]
    js = np.arange(size - 3)
    j, i = np.where(
        (np.arange(size)[None, :] <= js[:, None] - 4)
        | (np.arange(size)[None, :] >= js[:, None] + 7)
    )
    worst = np.full(len(j), 400)
    support = worst.copy()
    for trajectory in train:
        x = np.asarray(trajectory, float)
        short = np.ones((400, len(j)), bool)
        long = np.ones_like(short)
        for delta in (0, 1, 3):
            d = np.linalg.norm(x[:, j + delta] - x[:, i], axis=-1)
            short &= d < 0.77
            long &= d >= 0.83
        locks = confirmations(long.astype(np.int8) - short)
        # Compress runs of identical non-zero confirmations per triplet.
        last = np.maximum.accumulate(np.where(locks != 0, np.arange(400)[:, None], 0), axis=0)
        prev = np.take_along_axis(locks, last[:-1], axis=0)
        for target in (-1, 1):
            transitions = ((locks[1:] == target) & (prev == -target)).sum(axis=0)
            worst = np.minimum(worst, transitions)
            support = np.minimum(support, (locks[TIMES] == target).sum(axis=0))
    best = np.lexsort((i, j, -support, -worst))[0]
    return [[int(j[best] + k + 1), int(i[best] + 1)] for k in (0, 1, 3)]


def trajectory(d, replica, mode="core"):
    """Extract forward-only locks first. No event from one replica spans another."""
    d = np.asarray(d, float)
    if d.ndim != 2 or d.shape[1] != 3 or not np.isfinite(d).all():
        raise ValueError("expected T x 3 finite pair distances")
    if mode not in ("core", "history"):
        raise ValueError("unknown observation mode")
    raw = labels(d)
    locked = confirmations(raw)
    events = []
    observations = []
    state = 0
    entry = 0
    episodes = []
    for t in range(len(d)):
        new = int(locked[t])
        if new and new != state:
            if state:
                # With two consecutive confirmations, t-2 is the final failing frame.
                failed = np.flatnonzero(d[t - 2] < 0.83 if new == 1 else d[t - 2] >= 0.77)
                assert len(failed) > 0
                mark = int(failed[0]) if len(failed) == 1 else 3
                episodes.append(
                    dict(
                        replica=replica,
                        state=state,
                        start=entry,
                        stop=t,
                        unknown=not events,
                        event=True,
                        mark=mark,
                    )
                )
                events.append((t, mark))
            state, entry = new, t
        eligible = new != 0 if mode == "core" else state != 0 and raw[t] != -state
        if eligible and t in TIMES and t + HORIZON < len(d):
            observations.append(
                dict(
                    replica=replica,
                    start=t,
                    state=state,
                    unknown=not events,
                    observed=t - entry,
                    d=d[t].tolist(),
                )
            )
    if state:
        episodes.append(
            dict(
                replica=replica,
                state=state,
                start=entry,
                stop=len(d) - 1,
                unknown=not events,
                event=False,
                mark=None,
            )
        )
    for record in observations:
        t = record["start"]
        record["jumps"] = [[k - t, m] for k, m in events if t < k <= t + HORIZON]
    return episodes, observations


def fit(domain, train, pairs, replicas=(0, 1), mode="core"):
    """Training arrays must correspond exactly to the explicitly supplied replica IDs."""
    if (
        len(train) != len(replicas)
        or len(set(replicas)) != len(train)
        or not set(replicas) <= {0, 1}
    ):
        raise ValueError("only distinct development replicas may be used")
    rows = []
    risk = []
    for replica, x in zip(replicas, train, strict=True):
        episodes, observations = trajectory(distances(x, pairs), replica, mode)
        risk.extend(episodes)
        rows.extend(observations)
    rates = {}
    for state in (-1, 1):
        group = [r for r in risk if r["state"] == state]
        exposures = sum(max(r["stop"] - r["start"] - 1, 0) for r in group)
        marks = [r["mark"] for r in group if r["event"]]
        count = np.bincount(marks, minlength=4)
        rates[str(state)] = dict(
            exposure=exposures,
            events=len(marks),
            mark_counts=count.tolist(),
            hazard=(len(marks) + 0.5) / (exposures + 50),
            channel=((count + 0.5) / (len(marks) + 2)).tolist(),
        )
    return dict(
        domain=domain,
        mode=mode,
        replicas=list(replicas),
        size=train.shape[-2],
        pairs=pairs,
        rates=rates,
        library=rows,
    )


def load_model(domain=DOMAIN, folder=HERE / "results"):
    if domain not in {p.stem for p, _ in sources()}:
        raise ValueError("unknown domain")
    return json.loads((Path(folder) / f"{domain}.json").read_text())


def vector(state, jumps):
    """Bins 0..11 = three first-time bins x four marks. 12 = no jump. 13..15 endpoint."""
    v = np.zeros(16)
    if jumps:
        t, mark = jumps[0]
        v[4 * int(np.searchsorted([25, 50, 100], t)) + mark] = 1
    else:
        v[12] = 1
    v[13:] = [int((state == 1) ^ (len(jumps) % 2 == 1)), int(len(jumps) >= 2), len(jumps)]
    return v


def renewal(model, state):
    """Analytic constant-hazard first time, terminal parity, and return probabilities."""
    pmf = {}
    for s in (1, -1):
        q = model["rates"][str(s)]["hazard"]
        pmf[s] = np.r_[0.0, 0.0, q * (1 - q) ** np.arange(HORIZON - 1)]
    p = pmf[state]
    marginal = np.array([p[:26].sum(), p[26:51].sum(), p[51:].sum()])
    channels = model["rates"][str(state)]["channel"]
    out = np.zeros(16)
    out[:12] = np.outer(marginal, channels).ravel()
    out[12] = 1 - marginal.sum()
    arrival = np.r_[1.0, np.zeros(HORIZON)]
    tails = [1.0]
    current = state
    for _ in range(HORIZON // 2):
        arrival = np.convolve(arrival, pmf[current])[: HORIZON + 1]
        tails.append(float(arrival.sum()))
        current = -current
    counts = -np.diff([*tails, 0.0])
    out[13:] = [counts[int(state == -1) :: 2].sum(), tails[2], sum(tails[1:])]
    return out


class Kernel:
    """Cache predictions once per model. No physical time is authorized."""

    def __init__(self, model):
        self.model = model
        self.base = {s: renewal(model, s) for s in (-1, 1)}
        self.bank = {}
        for state in (-1, 1):
            rows = [r for r in model["library"] if r["state"] == state]
            replica = np.array([r["replica"] for r in rows], int)
            count = np.bincount(replica, minlength=2)
            self.bank[state] = dict(
                rows=rows,
                replica=replica,
                volume=count[replica],
                distances=np.array([r["d"] for r in rows]),
                elapsed=np.log1p([r["observed"] for r in rows]),
                unknown=np.array([r["unknown"] for r in rows]),
                outcomes=np.array([vector(state, r["jumps"]) for r in rows]).reshape(-1, 16),
            )

    def mixture(self, query, method):
        """Only observed covariates are read. Weight shrinkage uses replica count."""
        if method not in METHODS:
            raise ValueError("unknown forecasting method")
        state = query["state"]
        bank = self.bank[state]
        if method in ("hold", "constant") or not bank["rows"]:
            return 0.0, np.zeros(len(bank["rows"]))
        logw = -np.log(bank["volume"])
        if method in ("geometry", "context"):
            logw -= np.mean((bank["distances"] - query["d"]) ** 2, axis=1) / (2 * 0.10**2)
        if method == "context":
            logw -= 0.5 * (bank["elapsed"] - np.log1p(query["observed"])) ** 2
            logw += np.log(0.25) * (bank["unknown"] != query["unknown"])
        w = np.exp(logw - logw.max())
        w /= w.sum()
        cluster = np.bincount(bank["replica"], weights=w)
        eff = 1.0 / (cluster @ cluster)
        return float(eff / (1 + eff)), w

    def forecast(self, query, method="context"):
        s = query["state"]
        if method == "hold":
            return vector(s, [])
        a, w = self.mixture(query, method)
        return (1.0 - a) * self.base[s] + a * (w @ self.bank[s]["outcomes"])

    def sampler(self, query, method="context"):
        """Compile a one-query sampler. Each call returns all jumps in (0,100] ns."""
        state = query["state"]
        a, w = self.mixture(query, method)
        cdf = w.cumsum()
        if len(cdf):
            cdf[-1] = 1.0
        rates = self.model["rates"]
        marks = {s: np.cumsum(rates[str(s)]["channel"])[:3] for s in (-1, 1)}

        def sample(rng):
            if method == "hold":
                return []
            if rng.random() < a:
                idx = int(np.searchsorted(cdf, rng.random(), side="right"))
                return [list(r) for r in self.bank[state]["rows"][idx]["jumps"]]
            s, t = state, 0
            jumps = []
            while True:
                t += 1 + int(rng.geometric(rates[str(s)]["hazard"]))
                if t > HORIZON:
                    return jumps
                jumps.append([t, int(np.searchsorted(marks[s], rng.random(), side="right"))])
                s = -s

        return sample


def predict_ca(model, ca_nm):
    """Geometry-only what-if for a single frame. Never infer a clock from ps data."""
    kernel = model if isinstance(model, Kernel) else Kernel(model)
    model = kernel.model
    x = np.asarray(ca_nm, float)
    if x.shape != (model["size"], 3) or not np.isfinite(x).all():
        raise ValueError("one finite CA frame in nm required")
    d = distances(x, model["pairs"])
    s = int(labels(d))
    out = dict(
        state="middle",
        p_switch=None,
        p_open_end=None,
        p_return=None,
        channel_prob=None,
        supported=False,
        status="middle",
        horizon_ns=100,
        nearest_rms_nm=None,
    )
    if not s:
        return out
    bank = kernel.bank[s]
    p = kernel.forecast(dict(d=d, state=s), "geometry")
    if bank["rows"]:
        out["nearest_rms_nm"] = float(np.sqrt(np.mean((bank["distances"] - d) ** 2, axis=1)).min())
    out.update(
        state="open" if s == 1 else "closed",
        p_switch=float(1 - p[12]),
        p_open_end=float(p[13]),
        p_return=float(p[14]),
        channel_prob=p[:12].reshape(3, 4).sum(axis=0).tolist(),
        status="unconfirmed_scenario" if bank["rows"] else "no_matching_history",
    )
    return out


def query_history(model, ca_nm, *, spacing_ns):
    """Extract a causal query at the final observed time, without any follow-up data.

    A suffix cut from a longer trajectory has unknown entry age until a switch
    has been observed within that suffix. Pass the full available prefix.
    """
    data = model.model if isinstance(model, Kernel) else model
    x = np.asarray(ca_nm, float)
    if (
        spacing_ns != 1
        or x.ndim != 3
        or x.shape[1:] != (data["size"], 3)
        or not np.isfinite(x).all()
    ):
        raise ValueError("one continuous T x CA x 3 prefix, spaced 1 ns, is required")
    if len(x) < 2:
        return None
    d = distances(x, data["pairs"])
    raw = labels(d)
    locked = confirmations(raw)
    entries = np.flatnonzero(locked)
    if not len(entries):
        return None
    changed = entries[np.r_[True, np.diff(locked[entries]) != 0]]
    state = int(locked[changed[-1]])
    if (data["mode"] == "core" and not locked[-1]) or raw[-1] == -state:
        return None
    return dict(
        state=state,
        d=d[-1].tolist(),
        observed=len(x) - 1 - int(changed[-1]),
        unknown=len(changed) == 1,
    )
