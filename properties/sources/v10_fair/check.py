"""Compare archived scores on the same measured panel. No predictor is run or tuned."""

import csv
import io
import re
import sys
import zipfile
from pathlib import Path
from statistics import correlation

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "outputs/properties/v9/work/selection"))
import xlrd  # noqa: E402

PM = "PMC7114132"
SEED = 20261219
DRAWS = 10000
MATCHED = ("Automute dTm", "Hotmusic dTm")


def read_files():
    import hashlib

    with (HERE.parent / "v9_external/documents.csv").open() as f:
        files = [r for r in csv.DictReader(f) if r["pmcid"] == PM]
    source = {}
    assert len(files) == 6
    for r in files:
        p = HERE.parents[2] / r["local_file"]
        assert hashlib.sha256(p.read_bytes()).hexdigest() == r["sha256"]
        source[p.name] = p

    def read(z, key):
        return list(csv.DictReader(io.StringIO(z.read(key).decode("utf-8-sig"))))

    with zipfile.ZipFile(source["ao9b04105_si_002.zip"]) as z:
        final = read(z, "SI2/data_finalized.csv")
        raw = read(z, "SI2/raw_data/tm_t50.csv")
    with zipfile.ZipFile(source["ao9b04105_si_004.zip"]) as z:
        ros = read(z, "SI4/RosettaddG/finalRosetta_ddg_scores.csv")
        fold = read(z, "SI4/FoldX/FoldxPSSM_mutantslist.csv")
        book = xlrd.open_workbook(file_contents=z.read("SI4/7stability_predictors.xls"))
    assert len(final) == len({r["protein"] for r in final}) == 52
    assert len(raw) == len({r["Protein"] for r in raw}) == 59
    dt = {r["protein"]: float(r["mean dTm"]) for r in final}
    ref = next(float(r["mean Tm"]) for r in final if r["protein"] == "WT")
    assert all(abs(float(r["mean Tm"]) - ref - dt[r["protein"]]) < 1e-6 for r in final)
    dt.pop("WT")
    endpoints = {
        "final_dTm": dt,
        "raw_tm": {r["Protein"]: float(r["tm"]) for r in raw},
        "raw_T50": {r["Protein"]: float(r["t50"]) for r in raw},
    }
    scores = {
        "Rosetta total": {r["description"]: float(r["total"]) for r in ros},
        "FoldX total energy": {r["Pdb"]: float(r["total energy"]) for r in fold},
    }
    assert len(scores["Rosetta total"]) == len(scores["FoldX total energy"]) == 129
    for sh in book.sheets():
        result = {}
        for i in range(1, sh.nrows):
            key, v = sh.row_values(i)[:2]
            if str(v).strip().lower() == "n/a":
                continue
            if key in result and float(v) != result[key]:
                raise ValueError("conflicting source entries")
            result[key] = float(v)
        scores[sh.name] = result
    assert len(scores) == 9
    ids = sorted(set.intersection(*(set(d) for d in [*endpoints.values(), *scores.values()])))
    assert len(ids) == 50

    def packed(data):
        vals = np.array([[data[k][i] for i in ids] for k in data])
        assert np.isfinite(vals).all()
        return dict(zip(data, vals, strict=True))

    counts = {k: len(set(d) & set(dt)) for k, d in scores.items()}
    assert all(n == (50 if k.startswith("Automute") else 51) for k, n in counts.items())
    pos = np.array([int(re.fullmatch("[A-Z]([0-9]+)[A-Z]", i)[1]) for i in ids])
    return packed(endpoints), packed(scores), pos, counts


def weights(pos):
    unique, inverse, n = np.unique(pos, return_inverse=True, return_counts=True)
    k = len(unique)
    rng = np.random.default_rng(SEED)
    freq = rng.multinomial(k, np.ones(k) / k, size=DRAWS)
    resampled = freq[:, inverse]
    balanced = 1 / n[inverse] / k
    return balanced, resampled * balanced, resampled


def interval(x):
    a, b = np.quantile(x, [0.025, 0.975])
    return round(a, 7), round(b, 7)


def centered_ranks(x, w):
    # Integer row multiplicities exactly recover the midranks after cluster resampling.
    scale = w.sum(axis=1, keepdims=True)
    below = (x[:, None] > x[None, :]) + 0.5 * (x[:, None] == x[None, :])
    return w @ below.T - scale / 2


def rho(x, y, w):
    a = centered_ranks(x, w)
    b = centered_ranks(y, w)
    den = np.sqrt((w * a * a).sum(1) * (w * b * b).sum(1))
    assert np.all(den > 0)
    return (w * a * b).sum(1) / den


def evaluate():
    endpoints, scores, pos, counts = read_files()
    y = endpoints["final_dTm"]
    equal, samples, repeats = weights(pos)
    k = len(set(pos))
    assert np.allclose(samples.sum(1), 1.0) and np.isclose(equal.sum(), 1.0)
    with (HERE.parent / "v9_comparison/metrics.csv").open() as f:
        old = {
            (r["source"], r["endpoint"]): float(r["spearman"])
            for r in csv.DictReader(f)
            if r["scope"] == "common"
        }
    direct = []
    loss = {"no_change": abs(y), **{m: abs(scores[m] - y) for m in MATCHED}}
    for m, err in loss.items():
        draws = samples @ err
        diff = err - loss["no_change"]
        low, high = interval(draws)
        dl, dh = interval(samples @ diff)
        direct.append(
            dict(
                pmcid=PM,
                method=m,
                endpoint="final_dTm",
                n=len(y),
                groups=k,
                row_mae_c=round(err.mean(), 7),
                group_mae_c=round(equal @ err, 7),
                lo_c=low,
                hi_c=high,
                delta_zero_c=round(equal @ diff, 7),
                delta_lo_c=dl,
                delta_hi_c=dh,
                groups_lower_error=sum(int(diff[pos == g].mean() < -1e-10) for g in set(pos)),
            )
        )
    out = []
    w = np.vstack([np.ones(len(pos)), repeats])
    for m, x in scores.items():
        for target, v in endpoints.items():
            r = rho(x, v, w)
            if target != "raw_tm":
                assert abs(r[0] - old[m, target]) < 1e-7
            lo, hi = interval(r[1:])
            out.append(
                dict(
                    pmcid=PM,
                    method=m,
                    endpoint=target,
                    n_available=counts[m],
                    n=len(y),
                    groups=k,
                    spearman=round(r[0], 7),
                    lo=lo,
                    hi=hi,
                )
            )
    return direct, out


def test_weights():
    pos = np.array([0, 1, 1, 2, 2, 2])
    x = np.array([1, 1, 4, 5, 1, 2])
    y = np.array([2, 3, 5, 2, 3, 1])
    mult = np.array([2, 1, 1, 2, 2, 2])

    def rank(vals):
        return [sum(v < u for v in vals) + (1 + sum(v == u for v in vals)) / 2 for u in vals]

    actual = correlation(rank(np.repeat(x, mult)), rank(np.repeat(y, mult)))
    assert abs(actual - rho(x, y, mult[None, :])[0]) < 1e-10
    equal, w, _ = weights(pos)
    assert np.allclose(equal, [1 / 3, 1 / 6, 1 / 6, 1 / 9, 1 / 9, 1 / 9])
    assert np.allclose(w[:, 1], w[:, 2])


def main():
    test_weights()
    for name, result in zip(("direct", "ranks"), evaluate(), strict=True):
        buf = io.StringIO()
        writer = csv.DictWriter(buf, fieldnames=list(result[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(result)
        path = HERE / f"{name}.csv"
        if not path.exists():
            path.write_text(buf.getvalue())
        if path.read_bytes() != buf.getvalue().encode():
            raise ValueError(name + " changed")
        print("Verified", name, len(result))


if __name__ == "__main__":
    main()
