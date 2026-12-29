"""Independent feasibility check for the archived Yfh1 two-state interpretation.

Contrasts delete a measurement block without fitting a new forward response.
No held-out readout is used to update the published forecast.
"""

import argparse
import csv
import json
from hashlib import sha256
from pathlib import Path
from time import perf_counter, process_time

import numpy as np
import scipy
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1] / "nmr"
RUN = ROOT / "results/2026-12-29/run-01"
TEMPS = (283, 288, 293, 298, 303)
LABELS = ("Ile79_HG13", "Leu85_HD1", "Ile93_HD2", "Ile79_HD1")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def profile_data():
    h = read(ROOT / "sources/hsqc.csv")
    y = read(ROOT / "sources/peaks.csv")
    for rows in (h, y):
        if tuple(int(r["K"]) for r in rows) != TEMPS:
            raise ValueError("temperature panel changed")
    # Half-widths are the published spreads, not standard errors.
    dg = np.array([float(r["dG_kcal_per_mol"]) for r in h])
    spread = np.array([float(r["spread_kcal_per_mol"]) for r in h])
    area = np.array([[263 - float(r[p + "_y"]) for p in LABELS] for r in y])
    return dg, spread, area


def intervals(dg, spread, factor):
    rt = np.array(TEMPS) * 8.31446261815324 / 4184
    return np.column_stack([1 / (1 + np.exp(-(dg + s * factor * spread) / rt)) for s in (-1, 1)])


def solve(bands, area, width, target=None, sign=1):
    """Variables are the folded fractions followed by inverse peak response factors."""
    n, m = area.shape
    if (
        n == 0
        or m == 0
        or bands.shape != (n, 2)
        or not np.isfinite(bands).all()
        or np.any(bands[:, 0] > bands[:, 1])
        or np.any(bands <= 0)
        or np.any(bands > 1)
        or not np.isfinite(area).all()
        or not 0 <= width < area.min()
    ):
        raise ValueError("invalid peak or population bounds")
    # (Y - width) * q <= p <= (Y + width) * q, for q = 1/response.
    a = np.zeros((2 * n * m, n + m))
    for i, j in np.ndindex(area.shape):
        k = 2 * (i * m + j)
        a[k, [i, n + j]] = [-1, area[i, j] - width]
        a[k + 1, [i, n + j]] = [1, -area[i, j] - width]
    c = np.zeros(n + m)
    if target is not None:
        c[target] = sign
    r = linprog(
        c,
        A_ub=a,
        b_ub=np.zeros(len(a)),
        bounds=[*bands.tolist(), *[(0, None)] * m],
        method="highs",
        options={"primal_feasibility_tolerance": 1e-9},
    )
    if r.status == 2:
        return None
    if not r.success or (r.x[n:] <= 0).any() or (a @ r.x).max() > 2e-8:
        raise ArithmeticError("invalid LP solution")
    return r.x[:n]


def threshold(bands, area):
    lo, hi = 0.0, float(area.min()) / 2
    if solve(bands, area, hi) is None:
        raise ValueError("no bracket")
    if solve(bands, area, 0) is not None:
        return 0.0
    for _ in range(28):
        mid = (lo + hi) / 2
        if solve(bands, area, mid) is None:
            lo = mid
        else:
            hi = mid
    return hi


def audit():
    dg, spread, y = profile_data()
    nominal = intervals(dg, spread, 1)
    controls = read(RUN / "compatible.csv")
    if len({(r["readout"], r["K"], r["pixel_radius"]) for r in controls}) != 75:
        raise ValueError("incomplete compatibility table")
    for r in controls:
        peak = r["readout"]
        area = y if peak == "joint" else y[:, [LABELS.index(peak)]]
        radius = float(r["pixel_radius"])
        i = TEMPS.index(int(r["K"]))
        solution = solve(nominal, area, radius, i)
        if solution is None:
            if (r["feasible"], r["unfolded_min"], r["unfolded_max"]) != ("False", "", ""):
                raise ArithmeticError("infeasible set mislabeled")
        else:
            np.testing.assert_allclose(
                [1 - solve(nominal, area, radius, i, -1)[i], 1 - solution[i]],
                [float(r["unfolded_min"]), float(r["unfolded_max"])],
                atol=1e-7,
                rtol=0,
            )
    recorded = read(RUN / "intervals.csv")
    results = []
    for row in read(RUN / "witness.csv"):
        factor = float(row["spread_factor"])
        box = intervals(dg, spread, factor)
        limit = threshold(box, y)
        if abs(limit - float(row["joint_required_px"])) > 2e-5:
            raise ArithmeticError("threshold mismatch")
        for i, t in enumerate(TEMPS):
            (saved,) = [
                r for r in recorded if float(r["spread_factor"]) == factor and int(r["K"]) == t
            ]
            w = float(saved["relaxed_px"])
            extrema = [1 - solve(box, y, w, i, s)[i] for s in (-1, 1)]
            expected = [float(saved[f"relaxed_unfolded_{side}"]) for side in ("min", "max")]
            np.testing.assert_allclose(extrema, expected, atol=1e-7, rtol=0)
        results.append((factor, "none", "all", limit))
    for j, label in enumerate(LABELS):
        results.append((1.0, "peak", label, threshold(nominal, np.delete(y, j, axis=1))))
    for i, t in enumerate(TEMPS):
        results.append(
            (
                1.0,
                "temperature",
                str(t),
                threshold(np.delete(nominal, i, axis=0), np.delete(y, i, axis=0)),
            )
        )
    return [
        dict(
            spread_factor=f,
            omitted=kind,
            omitted_id=name,
            min_width_px=round(limit, 5),
            compatible_at_2px=bool(limit <= 2),
        )
        for f, kind, name, limit in results
    ]


def execute(folder, verify):
    start, cpu = perf_counter(), process_time()
    results = audit()
    table = folder / "nmr_lp.csv"
    record = folder / "nmr_lp.json"
    sources = [
        ROOT / "sources/peaks.csv",
        ROOT / "sources/hsqc.csv",
        *(RUN / name for name in ("compatible.csv", "intervals.csv", "witness.csv")),
    ]
    checks = {
        path.name: sha256(path.read_bytes()).hexdigest() for path in [Path(__file__), *sources]
    }
    if verify:
        data = json.loads(record.read_text())
        if (
            data["inputs"] != checks
            or data["table_sha256"] != sha256(table.read_bytes()).hexdigest()
        ):
            raise ValueError("changed evidence")
        for row, old in zip(results, read(table), strict=True):
            for k, v in row.items():
                if k == "min_width_px":
                    if abs(float(old[k]) - v) > 2e-5:
                        raise ValueError("threshold drift")
                elif str(v) != old[k]:
                    raise ValueError("changed comparison")
    else:
        folder.mkdir(exist_ok=True, parents=True)
        with table.open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(results[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
        data = dict(
            inputs=checks,
            table_sha256=sha256(table.read_bytes()).hexdigest(),
            cpu_s=process_time() - cpu,
            wall_s=perf_counter() - start,
            scipy=scipy.__version__,
            archived_compatibility_rows=75,
            relaxed_extrema=30,
            valid_population=False,
            valid_time=False,
        )
        with record.open("x") as stream:
            json.dump(data, stream, indent=2, sort_keys=True)
            stream.write("\n")
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    print(len(execute(args.folder, args.verify)), "comparisons")
