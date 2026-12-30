"""Frozen 75% policy. Time metadata and inclusion indicators travel with each payload."""

from time import perf_counter
from zipfile import ZipFile

import numpy as np

from e4.v1.run import contacts, load, pack, restore, xor
from study import BASE, read, write

EXTRA = [BASE / "e4/v1/run.py"]
SHORT = BASE / "internal/results/conformations.npz"
LONG = BASE / "sampling/observations.npz"
TEMP = [320, 348, 379, 413, 450]


def datasets():
    z = np.load(SHORT)
    obs = np.load(LONG)
    for name in sorted(obs.files):
        if not name.endswith("_r"):
            continue
        domain = name[:-2]
        a = z[domain + "_initial"]
        for r, x in enumerate(z[domain + "_refs"]):
            c, s, i, j = contacts(a, x)
            yield domain, 320, r, "short", x, c[:, s], (i, j)
        d = obs[name]
        s = np.argmin(abs(d - 8))
        pair = obs[domain + "_ij"][:, s]
        packed = obs[domain + "_bits"]
        for t in range(5):
            for r in range(5):
                x = packed[t, r]
                yield (
                    domain,
                    TEMP[t],
                    r,
                    "long",
                    x,
                    np.unpackbits(x, axis=-1)[:, s].astype(bool),
                    pair,
                )


def predict(out):
    rng = np.random.default_rng(294)
    rows = []
    with ZipFile(out / "evidence.zip", "x") as z:
        for domain, temp, rep, kind, x, signal, pair in datasets():
            n = len(x)
            dt = 0.2 if kind == "short" else 1.0
            event = np.r_[False, np.diff(signal)].reshape(-1, 5).any(1)
            selected = event | (rng.random(len(event)) < 0.75)
            core = np.repeat(selected, 5)
            keep = core | np.r_[core[1:], False] | np.r_[False, core[:-1]]
            for mode in ["xor", "windows"]:
                start = perf_counter()
                name = f"{kind}-{domain}-{temp}-{rep}-{mode}"
                args = dict(n=n, dt=dt, pair=pair)
                if mode == "windows":
                    args.update(
                        x=x[keep],
                        index=np.flatnonzero(keep),
                        selected=selected,
                        pi=np.where(event, 1.0, 0.75),
                    )
                else:
                    args.update(x=xor(x))
                size = pack(z, name, **args)
                rows.append(
                    dict(
                        name=name,
                        kind=kind,
                        domain=domain,
                        temp=temp,
                        rep=rep,
                        mode=mode,
                        bytes=size,
                        encode_s=perf_counter() - start,
                    )
                )
    write(out / "storage.csv", rows)
    return [SHORT, LONG]


def score(out):
    info = {r["name"]: r for r in read(out / "storage.csv")}
    archive = np.load(SHORT)
    long = np.load(LONG)
    rows = []
    with ZipFile(out / "evidence.zip") as z:
        for d, temp, r, kind, x, signal, pair in datasets():
            n = len(signal)
            ref = np.flatnonzero(np.diff(signal)) + 1
            for mode in ["xor", "windows"]:
                key = f"{kind}-{d}-{temp}-{r}-{mode}"
                t = perf_counter()
                data = load(z, key)
                assert np.array_equal(data["pair"], pair) and int(data["n"]) == n
                dt = float(data["dt"])
                if mode == "xor":
                    y = (
                        restore(data["x"])
                        if kind == "short"
                        else np.bitwise_xor.accumulate(data["x"], axis=0)
                    )
                    assert y.tobytes() == x.tobytes()
                    idx = np.arange(n)
                    w = np.ones(n)
                else:
                    y = data["x"]
                    idx = data["index"]
                    w = (data["selected"] / data["pi"])[idx // 5]
                    np.testing.assert_array_equal(y, x[idx])
                err = delta = ""
                if kind == "short":
                    a = archive[d + "_initial"]
                    c, s, *_ = contacts(a, y)
                    saved = c[:, s]
                    full = contacts(a, x)[0].mean(0)
                    target = contacts(a, archive[d + "_refs"][1 - r])[0].mean(0)
                    assert w.sum() > 0
                    fit = np.average(c, axis=0, weights=w)
                    err = abs(fit - full).mean()
                    delta = abs(fit - target).mean() - abs(full - target).mean()
                else:
                    j = np.argmin(abs(long[d + "_r"] - 8))
                    saved = np.unpackbits(y, axis=-1)[:, j].astype(bool)
                events = idx[1:][(np.diff(idx) == 1) & np.diff(saved)]
                gaps = np.diff(events) * dt
                rows.append(
                    dict(
                        **info[key],
                        duration=(n - 1) * dt,
                        unit="ps" if kind == "short" else "ns",
                        kept=len(idx),
                        weight_sum=w.sum(),
                        exact=int(np.array_equal(ref, events)),
                        count=len(events),
                        first=events[0] * dt if len(events) else "",
                        right_censored=(n - 1 - events[-1]) * dt
                        if len(events)
                        else (n - 1) * dt,
                        gap_n=len(gaps),
                        over20=int((gaps > 20).sum()),
                        max_gap=gaps.max() if len(gaps) else "",
                        event_indices=" ".join(map(str, events)),
                        contact_mae=err,
                        heldout_delta=delta,
                        decode_s=perf_counter() - t,
                    )
                )
    write(out / "roundtrip.csv", rows)
    summary = []
    for kind in ["short", "long"]:
        for mode in ["xor", "windows"]:
            g = [r for r in rows if r["kind"] == kind and r["mode"] == mode]
            summary.append(
                dict(
                    kind=kind,
                    mode=mode,
                    paths=len(g),
                    complete=sum(r["exact"] for r in g),
                    events=sum(r["count"] for r in g),
                    no_event=sum(not r["count"] for r in g),
                    duration=sum(r["duration"] for r in g),
                    gaps=sum(r["gap_n"] for r in g),
                    over20=sum(r["over20"] for r in g),
                    payload=sum(int(r["bytes"]) for r in g),
                )
            )
    write(out / "summary.csv", summary)
    stats = []
    for metric in ["contact_mae", "heldout_delta"]:
        v = np.array(
            [r[metric] for r in rows if r["kind"] == "short" and r["mode"] == "windows"]
        ).reshape(5, 2)
        rng = np.random.default_rng(123)
        u = v[
            rng.integers(5, size=(10000, 5, 1)), rng.integers(2, size=(10000, 5, 2))
        ].mean((1, 2))
        stats.append(
            dict(
                metric=metric,
                mean=v.mean(),
                lo=np.quantile(u, 0.025),
                upper2=np.quantile(u, 0.975),
            )
        )
    write(out / "limits.csv", stats)
    return [SHORT, LONG]


def check(out):
    r = read(out / "roundtrip.csv")
    assert len(r) == 270
    for a, b in zip(r[::2], r[1::2], strict=True):
        assert a["mode"] == "xor" and b["mode"] == "windows"
        assert all(
            a[k] == b[k]
            for k in [
                "domain",
                "temp",
                "rep",
                "kind",
                "event_indices",
                "max_gap",
                "over20",
                "right_censored",
            ]
        )
        assert float(b["duration"]) == (0.2 * 49 if b["kind"] == "short" else 399)
