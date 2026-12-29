"""Re-read archive frames, run the original judge and verify geometry against v1."""

import csv
import gzip
import json
import sys

import numpy as np
from judge import judge
from prepare import DATA, DOMAINS, FRONT, HERE, csv_file, history, judge_source, read_csv, sha

sys.path.append(str(HERE.parents[1] / "v1"))
from model import Geometry, rms  # noqa: E402


def archive():
    rows = []
    with np.load(DATA / "long/heldout.npz") as z:
        for d in DOMAINS:
            with np.load(FRONT / f"b1/v2/external/inputs/{d}.npz") as c:
                i, j = c["ij"] - 1
                for t in (320, 348, 379):
                    ix = int(np.flatnonzero(c["temperatures"] == t)[0])
                    bits = np.unpackbits(c["contacts"][ix, :, 4:400:10], axis=-1, count=len(i))
                    x = z[f"{d}_{t}"].astype(float)
                    dist = np.linalg.norm(x[:, :, i] - x[:, :, j], axis=3)
                    off = bits != (dist < 0.8)
                    maximum = np.max(np.abs(dist[off] - 0.8), initial=0.0)
                    assert maximum <= 1.0e-6
                    rows.append(
                        dict(
                            domain=d,
                            K=t,
                            bits=bits.size,
                            different=off.sum(),
                            max_threshold_deviation_nm=maximum,
                        )
                    )
    return rows


def frames(row):
    d, t = row["domain"], row["K"]
    if row["kind"] == "positive":
        with np.load(DATA / "long/heldout.npz") as z:
            return z[f"{d}_{t}"].astype(float)
    data = []
    seeds = set()
    for r in (1, 2):
        p = DATA / d / f"{t}_{r}.npz"
        meta = json.loads(p.with_suffix(".json").read_text())
        assert sha(p) == meta["sha256"]
        assert meta["temperature_K"] == int(t) and meta["saved_ps"] == 0.2
        seeds.add(meta["seed"])
        data.append(np.load(p)["xyz"])
    assert len(seeds) == 2
    return np.array(data, dtype=float)


def result(name, rows):
    if not (HERE / name).exists():
        csv_file(HERE / name, rows)
    else:
        assert read_csv(HERE / name) == [{k: str(v) for k, v in r.items()} for r in rows]


def run():
    assert __debug__
    old = history()
    cases = read_csv(HERE / "cases.csv")
    assert (HERE / "judge.py").read_text() == judge_source([r["case"] for r in cases])
    checks = []
    support = []
    for r in cases:
        name = r["case"]
        traj = frames(r)
        a, b = [np.load(HERE / f"{folder}/{name}.npy") for folder in ("public", "sealed")]
        ar, af, br, bf = [int(r[k]) for k in ("a_rep", "a_frame", "b_rep", "b_frame")]
        np.testing.assert_array_equal(traj[ar, af], a)
        np.testing.assert_array_equal(traj[br, bf], b)
        prior = [y for y in old if y.shape == a.shape]
        prior_min = min((rms(x, y) for y in prior for x in (a, b)), default=np.inf)
        assert prior_min > 0.03
        g = Geometry(a)
        assert g.features(a)[0]
        legal, kept, changed, ab = g.features(b)
        static = bool(legal and kept >= 0.70 and changed >= 3 and ab >= 0.15)
        end = a.copy()
        end[:3] = b[:3]
        end[-3:] = b[-3:]
        probes = np.stack([a, b, end, b * [-1, 1, 1], b[:, [1, 2, 0]] + 7])
        kind, m, _ = judge(name, probes)
        pos = kind == "positive"
        assert legal and kind == r["kind"] and m.tolist() == [not pos, True, not pos, False, True]
        assert pos == static
        assert (ar != br and bf >= 4 and ab <= 0.27) if pos else (ab <= 0.03)
        others = []
        for s in cases:
            if s["case"] == name or s["n_ca"] != r["n_ca"]:
                continue
            x = np.load(HERE / "public" / (s["case"] + ".npy"))
            y = np.load(HERE / "sealed" / (s["case"] + ".npy"))
            others.append(rms(x, b))
            if pos:
                assert not judge(name, x[None])[1][0]
                if s["kind"] == "positive":
                    assert (
                        rms(a, x) >= 0.15 and rms(b, y) >= 0.15 and not judge(name, y[None])[1][0]
                    )
        checks.append(
            dict(
                case=name,
                kind=kind,
                ab_nm=round(ab, 8),
                kept=round(kept, 7),
                changed=changed,
                exact_B_static=int(static),
                A_match=int(m[0]),
                B_match=int(m[1]),
                end_only=int(m[2]),
                mirror_B=int(m[3]),
                rigid_B=int(m[4]),
                prior_same_length=len(prior),
                prior_min_nm=round(prior_min, 7) if prior else "",
                other_public_min_nm=round(min(others), 7),
            )
        )
        qualified = []
        for rep, x in enumerate(traj):
            ok, k, _, ra = g.features(x)
            hits = judge(name, x)[1] & ok
            if pos:
                hits[:4] = False
                hits &= k >= 0.70
            else:
                hits &= ra <= 0.1
            intervals = []
            for index in np.flatnonzero(hits):
                if not intervals or index > intervals[-1][1] + 1:
                    intervals.append([index, index])
                else:
                    intervals[-1][1] = index
            run = max((t - s + 1 for s, t in intervals), default=0)
            if rep not in (ar, br) and hits.sum() >= 2:
                qualified.append(run)
            if pos and rep == br:
                assert any(start <= bf <= end and end > start for start, end in intervals)
            support.append(
                dict(
                    case=name,
                    rep=rep,
                    role="source_A_B"
                    if ar == br == rep
                    else "A"
                    if rep == ar
                    else "B"
                    if rep == br
                    else "independent",
                    hits=hits.sum(),
                    longest=run,
                    intervals=" ".join(f"{start}-{end}" for start, end in intervals),
                )
            )
        if pos:
            assert len(qualified) >= 2 and max(qualified) >= 2
        elif ar == br:
            assert bf == af + 1 and max(qualified) >= 3
    result("checks.csv", checks)
    result("support.csv", support)
    result("bitcheck.csv", archive())
    with gzip.open(HERE / "sealed/passed.csv.gz", "rt") as f:
        assert len(list(csv.DictReader(f))) == sum(
            int(r["passed"]) for r in read_csv(HERE / "screen.csv")
        )
    print("Verified", len(cases), "cases against archive and", len(old), "prior coordinates.")


if __name__ == "__main__":
    run()
    if "--replay" in sys.argv:
        from prepare import build

        counts, pool, selected = build()
        result("screen.csv", counts)
        with gzip.open(HERE / "sealed/passed.csv.gz", "rt") as f:
            assert list(csv.reader(f))[1:] == [list(map(str, p)) for p in pool]
        for p, r in zip(selected, read_csv(HERE / "cases.csv"), strict=True):
            n = 40 if r["kind"] == "positive" else 50
            assert p[:5] == (
                r["domain"],
                int(r["K"]),
                r["kind"],
                int(r["a_rep"]) * n + int(r["a_frame"]),
                int(r["b_rep"]) * n + int(r["b_frame"]),
            )
        print("Replay verified all selected pairs and full screening ledger.")
