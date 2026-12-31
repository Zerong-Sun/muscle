"""1gcyA02 contact events. The unit is one stored mdCATH interval (1 ns)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "internal/data/1gcyA02.npz"
SOURCE_SHA256 = "d927904a45d288f891ae2ea9b261f236c200df299ef0700c0f958fe71a74d126"
PAIRS = np.array([[25, 51], [26, 51], [28, 51]]) - 1
STATES = ("open", "closed")
OTHER = {"open": "closed", "closed": "open"}
STARTS = (2, 11, 51, 201)


def load_refs():
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise ValueError("unexpected reference file")
    with np.load(SOURCE) as data:
        refs = data["refs"]
    if refs.shape != (5, 400, 56, 3):
        raise ValueError("invalid mdCATH reference shape")
    return refs


def distances(ca_nm):
    x = np.asarray(ca_nm, dtype=float)
    if x.shape[-2:] != (56, 3) or not np.isfinite(x).all():
        raise ValueError("expected finite 56 x 3 C-alpha coordinates in nm")
    return np.linalg.norm(x[..., PAIRS[:, 0], :] - x[..., PAIRS[:, 1], :], axis=-1)


def classify(d):
    return np.where(
        np.all(d >= 0.83, axis=-1), "open", np.where(np.all(d < 0.77, axis=-1), "closed", "middle")
    )


def episodes(d, replica):
    """Causal locks; the last arriving contact is an outcome, never a covariate."""
    d = np.asarray(d, float)
    if d.ndim != 2 or d.shape[1] != 3 or not np.isfinite(d).all():
        raise ValueError("expected T x 3 contact distances")
    labels = classify(d)
    state = None
    start = 0
    rows = []
    for t in range(1, len(d)):
        current = str(labels[t])
        if current == "middle" or current == state or labels[t - 1] != current:
            continue
        if state is not None:
            segment = d[start : t + 1]
            fail = segment < 0.83 if current == "open" else segment >= 0.77
            last = np.max(np.where(fail, np.arange(len(segment))[:, None], -1), axis=0)
            tied = np.flatnonzero(last == last.max())
            margin = d[t - 1] - 0.83 if current == "open" else 0.77 - d[t - 1]
            channel = int(tied[np.argmin(margin[tied])])
            rows.append(
                dict(
                    replica=replica,
                    start=start,
                    stop=t,
                    state=state,
                    unknown=not rows,
                    duration=t - start,
                    event=True,
                    channel=channel,
                    ties=len(tied),
                )
            )
        state, start = current, t
    if state is not None:
        rows.append(
            dict(
                replica=replica,
                start=start,
                stop=len(d) - 1,
                state=state,
                unknown=not rows,
                duration=len(d) - 1 - start,
                event=False,
                channel=None,
                ties=0,
            )
        )
    return rows


def spans(starts, age, end):
    """Yield bin index and risk duration in (age,end] with a two-frame lock."""
    for i, left in enumerate(starts):
        low = max(age + 1, left)
        high = min(end, starts[i + 1] - 1) if i + 1 < len(starts) else end
        if high >= low:
            yield i, high - low + 1


def fit(rows, starts=STARTS, beta=49.5):
    rows = list(rows)
    if not starts or starts[0] != 2 or list(starts) != sorted(set(starts)) or beta <= 0:
        raise ValueError("invalid bins or prior")
    model = {"starts": list(starts), "beta": beta, "train": sorted({r["replica"] for r in rows})}
    for state in STATES:
        exposure = np.zeros(len(starts), dtype=int)
        channels = np.zeros((len(starts), 3), dtype=int)
        replicas = set()
        for r in rows:
            if r["unknown"] or r["state"] != state:
                continue
            duration = _time(r["duration"])
            for i, n in spans(starts, 0, duration):
                exposure[i] += n
            if r["event"]:
                if r["duration"] < 2 or r["channel"] not in range(3):
                    raise ValueError("impossible event or missing channel")
                bucket = int(np.searchsorted(starts, duration, side="right") - 1)
                channels[bucket, r["channel"]] += 1
                replicas.add(r["replica"])
        events = channels.sum(axis=1)
        model[state] = dict(
            exposure=exposure.tolist(),
            events=events.tolist(),
            replicas=len(replicas),
            alpha=(events + 0.5).tolist(),
            beta=(exposure - events + beta).tolist(),
            gamma=(channels + 0.5).tolist(),
        )
    return model


def fit_reference():
    refs = load_refs()
    return fit([r for replica in (0, 1) for r in episodes(distances(refs[replica]), replica)])


def load_model(path=HERE / "results/model.json"):
    return json.loads(Path(path).read_text())


def _time(value):
    if not np.isfinite(value) or value < 0 or int(value) != value:
        raise ValueError("age and horizon must be non-negative integers in ns")
    return int(value)


def probabilities(model, state):
    p = model[state]
    a, b, c = map(np.asarray, (p["alpha"], p["beta"], p["gamma"]))
    return a / (a + b), c / c.sum(axis=1, keepdims=True)


def distribution(model, state, age_ns, horizon_ns, draws=0):
    """First-event categorical vector [no event, channel 0, 1, 2] and optional draws."""
    age, horizon = _time(age_ns), _time(horizon_ns)
    q, c = probabilities(model, state)
    if draws:
        rng = np.random.default_rng(1717)
        p = model[state]
        q = np.vstack([q, rng.beta(p["alpha"], p["beta"], size=(draws, len(q)))])
        g = rng.gamma(p["gamma"], size=(draws, len(c), 3))
        c = np.concatenate([c[None], g / g.sum(axis=-1, keepdims=True)])
    else:
        q, c = q[None], c[None]
    out = np.zeros((draws + 1, 4))
    out[:, 0] = 1
    for i, n in spans(model["starts"], age, age + horizon):
        hit = out[:, 0] * (-np.expm1(n * np.log1p(-q[:, i])))
        out[:, 1:] += hit[:, None] * c[:, i]
        out[:, 0] -= hit
    return out


def predict_ca(model, ca_nm, *, age_ns=0, horizon_ns=100, confirmed=False):
    """Single frames have no demonstrated arrival time. Treat them as scenarios."""
    d = distances(ca_nm)
    if d.shape != (3,):
        raise ValueError("pass one frame")
    state = str(classify(d).item())
    return predict_locked(model, state, age_ns=age_ns, horizon_ns=horizon_ns, confirmed=confirmed)


def predict_locked(model, state, *, age_ns, horizon_ns, confirmed):
    """A prior lock can persist even if the instantaneous label is middle."""
    if state not in (*STATES, "middle"):
        raise ValueError("unknown contact state")
    age, horizon = _time(age_ns), _time(horizon_ns)
    result = dict(
        state=state,
        next_state=None,
        p_switch=None,
        p_hold=None,
        channel_prob=None,
        lower=None,
        upper=None,
        channel_lower=None,
        channel_upper=None,
        supported=False,
        status="middle",
        age_ns=age,
        horizon_ns=horizon,
    )
    if state == "middle":
        return result
    probs = distribution(model, state, age, horizon, draws=2048)
    lower, upper = np.quantile(1 - probs[1:, 0], [0.025, 0.975])
    channel_lower, channel_upper = np.quantile(probs[1:, 1:], [0.025, 0.975], axis=0)
    enough = all(sum(model[s]["events"]) >= 30 and model[s]["replicas"] >= 3 for s in STATES)
    enough &= all(
        model[state]["events"][i] > 0 for i, _ in spans(model["starts"], age, age + horizon)
    )
    status = (
        "unconfirmed_scenario"
        if not confirmed
        else ("support_check_passed" if enough else "insufficient_events")
    )
    result.update(
        next_state=OTHER[state],
        p_switch=float(1 - probs[0, 0]),
        p_hold=float(probs[0, 0]),
        channel_prob=probs[0, 1:].tolist(),
        lower=float(lower),
        upper=float(upper),
        channel_lower=channel_lower.tolist(),
        channel_upper=channel_upper.tolist(),
        supported=bool(confirmed and enough),
        status=status,
    )
    return result


def draw_events(model, state, *, age_ns=0, horizon_ns=100, rng=None):
    """Sample a renewal sequence with geometric jumps. Return a final censored row."""
    rng = np.random.default_rng() if rng is None else rng
    age, remaining = _time(age_ns), _time(horizon_ns)
    records = []
    elapsed = 0
    while True:
        q, c = probabilities(model, state)
        for i, n in spans(model["starts"], age, age + remaining):
            wait = int(rng.geometric(q[i]))
            if wait > n:
                continue
            delta = max(age + 1, model["starts"][i]) - age + wait - 1
            channel = int(np.searchsorted(c[i, :2].cumsum(), rng.random(), side="right"))
            elapsed += delta
            remaining -= delta
            records.append(
                dict(
                    time_ns=elapsed,
                    state=state,
                    wait_ns=delta,
                    age_ns=age,
                    channel=channel,
                    next_state=OTHER[state],
                    event=True,
                )
            )
            state, age = OTHER[state], 0
            break
        else:
            records.append(
                dict(
                    time_ns=elapsed + remaining,
                    state=state,
                    wait_ns=remaining,
                    age_ns=age,
                    channel=None,
                    next_state=None,
                    event=False,
                )
            )
            return records


def endpoint_forecast(model, state, *, horizon_ns, age_ns=0):
    """Diagnostic for short horizons. Convolve jump laws to include all returns."""
    age, h = _time(age_ns), _time(horizon_ns)

    def jump_pmf(start, current_age):
        q, _ = probabilities(model, start)
        # Index 0 gives a probability of zero duration, always forbidden.
        hazard = np.zeros(h + 1)
        for i, n in spans(model["starts"], current_age, current_age + h):
            j = max(current_age + 1, model["starts"][i]) - current_age
            hazard[j : j + n] = q[i]
        return np.r_[1.0, np.cumprod(1.0 - hazard[:-1])] * hazard

    start_law = jump_pmf(state, age)
    laws = {s: jump_pmf(s, 0) for s in STATES}
    tails = [1.0]
    arrival = np.zeros(h + 1)
    arrival[0] = 1.0
    current = state
    for k in range((h + 1) // 2):
        arrival = np.convolve(arrival, start_law if k == 0 else laws[current])[: h + 1]
        tails.append(float(arrival.sum()))
        current = OTHER[current]
    pmf = -np.diff([*tails, 0.0])
    return dict(
        p_open=float(pmf[int(state == "closed") :: 2].sum()),
        p_return=tails[2] if len(tails) > 2 else 0.0,
        expected_events=sum(tails[1:], 0.0),
    )
