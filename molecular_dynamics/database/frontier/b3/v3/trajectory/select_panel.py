"""Apply the predeclared rules to repository trajectories, with no generator imports."""

import csv
import hashlib
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FRONT = HERE.parents[2]
DATA = FRONT / "internal/data"
SHORT = FRONT / "internal/results/conformations.npz"
OLD = HERE.parents[1] / "v2/heldout/judge.py"
IDS = tuple(f"t{i:02d}" for i in range(1, 11))
DOMAINS = sorted(f.stem for f in DATA.glob("*.npz"))


def verify_inputs():
    for line in (HERE / "preregistered.sha256").read_text().splitlines():
        h, p = line.split("  ")
        assert hashlib.sha256((HERE / p).read_bytes()).hexdigest() == h
    with (FRONT / "sampling/source.csv").open() as f:
        assert DOMAINS == sorted(r["domain"] for r in csv.DictReader(f))


def csv_file(path, rows):
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def squared(x, y):
    """Kabsch residuals, remove three positions per end before centering."""
    p = x[:, 3:-3]
    q = y[3:-3]
    p = p - p.mean(axis=1, keepdims=True)
    q = q - q.mean(axis=0)
    u, _, vt = np.linalg.svd(p.transpose(0, 2, 1) @ q)
    u[:, :, -1] *= np.sign(np.linalg.det(u @ vt))[:, None]
    z = p @ (u @ vt) - q
    return np.sum(z * z, axis=2)


def valid(x):
    b = np.linalg.norm(np.diff(x, axis=1), axis=2)
    i, j = np.triu_indices(x.shape[1], k=2)
    d = np.linalg.norm(x[:, i] - x[:, j], axis=-1)
    return (b.min(1) >= 0.27) & (b.max(1) <= 0.46) & (d.min(1) > 0.25) & np.isfinite(x).all((1, 2))


def longest(mask):
    stops = np.r_[-1, np.flatnonzero(~mask), len(mask)]
    sizes = np.diff(stops) - 1
    index = sizes.argmax()
    return int(sizes[index]), int(stops[index] + 1) if sizes[index] else ""


def containing(mask, index):
    assert mask[index]
    left = np.flatnonzero(~mask[:index])
    right = np.flatnonzero(~mask[index:])
    start = int(left[-1] + 1) if len(left) else 0
    stop = int(index + right[0]) if len(right) else len(mask)
    return stop - start, start


def candidates(name, ref):
    assert ref.ndim == 4 and ref.shape[:2] == (5, 400) and np.isfinite(ref).all()
    frames = ref.reshape(-1, *ref.shape[-2:])
    legal = valid(frames)
    i, j = np.triu_indices(len(frames[0]) - 6, k=4)
    d = np.linalg.norm(frames[:, i + 3] - frames[:, j + 3], axis=2)
    rows = []
    for src in range(0, 200, 25):
        a = ref[0, src]
        assert legal[src]
        base = d[src]
        kept = (d[:, base <= 0.77] <= 0.95).mean(axis=1)
        changes = ((base <= 0.77) & (d >= 0.83) | (base >= 0.83) & (d <= 0.77)).sum(axis=1)
        geom = legal & (kept >= 0.70)
        err_a = squared(frames, a).mean(axis=1)
        for rep in (1, 2):
            for index in range(50, 400, 5):
                pos = 400 * rep + index
                b = ref[rep, index]
                delta = squared(a[None], b)[0]
                moving = delta >= 0.15**2
                ab = np.sqrt(delta.mean())
                gate = bool(geom[pos] and changes[pos] >= 3 and ab >= 0.15)
                rec = dict(
                    domain=name,
                    a_frame=src,
                    b_rep=rep,
                    b_frame=index,
                    ab_nm=round(float(ab), 7),
                    moving=int(moving.sum()),
                    legal=int(legal[pos]),
                    kept=round(float(kept[pos]), 7),
                    changes=int(changes[pos]),
                    exact_B_eligible=int(gate),
                    level=0,
                    segment=0,
                    start="",
                    n3=0,
                    start3="",
                    n4=0,
                    start4="",
                    reason="",
                )
                rows.append(rec)
                if not gate or ab > 0.27 or moving.sum() < 4:
                    rec["reason"] = "static_or_separation"
                    continue
                # Assess only the source replica and two independent repetitions.
                subset = np.r_[rep * 400 : (rep + 1) * 400, 1200:2000]
                errors = squared(frames[subset], b)
                rmse2 = errors.mean(1)
                near = rmse2 <= 0.14**2
                closer = rmse2 < err_a[subset]
                local = errors[:, moving].mean(1) <= 0.6**2 * delta[moving].mean()
                keep = (near & closer & local & geom[subset]).reshape(3, 400)
                length, start = containing(keep[0], index)
                n3, p3 = longest(keep[1, 50:])
                n4, p4 = longest(keep[2, 50:])
                rec.update(
                    segment=length,
                    start=start,
                    n3=n3,
                    start3=p3 + 50 if n3 else "",
                    n4=n4,
                    start4=p4 + 50 if n4 else "",
                )
                if length < 3:
                    rec["reason"] = "short_source"
                elif min(n3, n4) >= 3:
                    rec.update(level=1, reason="two_repeats")
                elif max(n3, n4) >= 3:
                    rec.update(level=2, reason="one_repeat")
                elif length >= 11:
                    rec.update(level=3, reason="long_window")
                else:
                    rec["reason"] = "unsupported"
        if any(r["level"] == 1 for r in rows):
            break  # Later A cannot outrank this one under the sealed ordering.
    return rows


def rank(row):
    low, high = sorted([row["n3"], row["n4"]])
    return (
        row["level"],
        row["a_frame"],
        -low,
        -high,
        -row["segment"],
        row["b_rep"],
        row["b_frame"],
    )


def controls(name, files, used):
    x = files[f"{name}_refs"].astype(float)
    a0 = files[f"{name}_initial"].astype(float)
    assert x.shape[:2] == (2, 50)
    pairs = [(0, "r1.0", "r2.0", x[0, 0], x[1, 0])]
    pairs.extend((1, "prep", f"r{rep + 1}.0", a0, x[rep, 0]) for rep in range(2))
    pairs.extend(
        (2, f"r{rep + 1}.{j}", f"r{rep + 1}.{j + 1}", x[rep, j], x[rep, j + 1])
        for rep in range(2)
        for j in range(49)
    )
    pairs.append((3, "r1.0", "round", x[0, 0], np.round(x[0, 0], 3)))
    records = []
    for level, at, bt, a, b in pairs:
        delta = np.sqrt(squared(a[None], b)[0])
        rms = np.sqrt(np.mean(delta**2))
        passed = valid(np.stack([a, b])).all() and rms <= 0.03 and delta.max() < 0.1
        rec = dict(
            domain=name,
            level=level,
            a=at,
            b=bt,
            ab_nm=round(float(rms), 7),
            max_nm=round(float(delta.max()), 7),
            passed=int(passed),
            selected=0,
        )
        records.append(rec)
    which = next(i for i, r in enumerate(records) if r["passed"])
    priority = (pairs[which][0], int(name in used), name)
    return records, (priority, records[which], *pairs[which][-2:])


def select(out):
    verify_inputs()
    out.mkdir(exist_ok=True, parents=True)
    (out / "public").mkdir()
    (out / "sealed").mkdir()
    positive = []
    review = []
    used = set()
    for name in DOMAINS:
        with np.load(DATA / f"{name}.npz") as z:
            refs = z["refs"]
        records = candidates(name, refs)
        eligible = [r for r in records if r["level"]]
        chosen = min(eligible, key=rank) if eligible else None
        for r in records:
            r["selected"] = int(r is chosen)
        review.extend(records)
        print(name, len(records), len(eligible), chosen, flush=True)
        if chosen:
            used.add(name)
            r = chosen
            a = refs[0, r["a_frame"]]
            b = refs[r["b_rep"], r["b_frame"]]
            positive.append((r, a, b))
    control_rows = []
    options = []
    with np.load(SHORT) as z:
        for name in DOMAINS:
            rs, opt = controls(name, z, used)
            control_rows.extend(rs)
            options.append(opt)
    all_cases = list(positive)
    for _, row, a, b in sorted(options)[:2]:
        row["selected"] = 1
        print("picked control", row)
        all_cases.append((row, a, b))
    order = np.random.default_rng(731921).permutation(len(all_cases))
    cases = []
    for number, index in enumerate(order, 1):
        row, a, b = all_cases[index]
        positive_kind = index < len(positive)
        tag = f"d{number:02d}"
        for d, xyz in (("public", a), ("sealed", b)):
            assert xyz.dtype == np.float64
            np.save(out / d / f"{tag}.npy", np.ascontiguousarray(xyz), allow_pickle=False)
        cases.append(
            dict(
                case=tag,
                kind="positive" if positive_kind else "control",
                domain=row["domain"],
                n_ca=len(a),
                level=row["level"],
                a=f"0.{row['a_frame']}" if positive_kind else row["a"],
                b=f"{row['b_rep']}.{row['b_frame']}" if positive_kind else row["b"],
                ab_nm=row["ab_nm"],
                source_run=row.get("segment", ""),
                verified3=row.get("n3", ""),
                verified4=row.get("n4", ""),
            )
        )
    csv_file(out / "selection.csv", review)
    csv_file(out / "controls.csv", control_rows)
    csv_file(out / "cases.csv", cases)
    original = OLD.read_text()

    def allow(xs):
        return "(" + ", ".join(f'"{k}"' for k in xs) + ")"

    assert original.count(allow(IDS)) == 1
    (out / "judge.py").write_text(original.replace(allow(IDS), allow([c["case"] for c in cases])))


if __name__ == "__main__":
    select(Path(sys.argv[1]))
