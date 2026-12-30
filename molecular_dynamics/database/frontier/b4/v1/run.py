"""B4-001: independent generator, committor check, path-distribution test, and costs."""

import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path
from time import perf_counter

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import scipy

from chain import CASES, GATE, LANE, ROOT, Y, held_shots, model, reference, stream
from paths import METHODS, REPS, batch

HERE = Path(__file__).resolve().parent
OUT = HERE / "results/2026-12-30/B4-001"
SCHEMA = pa.schema(
    [
        ("case", pa.string()),
        ("method", pa.string()),
        ("replicate", pa.int16()),
        ("trial", pa.int32()),
        ("gate_y", pa.int8()),
        ("lane", pa.int8()),
        ("length", pa.int32()),
        ("nodes", pa.list_(pa.int16())),
    ]
)


def write(dest, name, rows):
    with (dest / name).open("x", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def score(rows, stats, gate, law, eligible, case, method, seed_key):
    length = max(len(law), max((r["length"] + 1 for r in rows), default=0))
    truth = np.bincount(LANE[GATE], weights=gate, minlength=3)
    length_cdf = np.pad(law, (0, length - len(law)), constant_values=1.0)
    freq = np.zeros((len(stats), length), dtype=int)
    shares = np.zeros((len(stats), 3), dtype=int)
    visits = np.zeros((len(stats), len(GATE)), dtype=bool)
    for row in rows:
        rep = row["replicate"]
        freq[rep, row["length"]] += 1
        shares[rep, row["lane"]] += 1
        visits[rep, row["gate_y"] + 6] = True
    n = len(rows)
    flag = int((shares.sum(1) > 0).sum())
    tv = ks = tv95 = ks95 = None
    rates = [None] * 3
    good = (visits.sum(0) >= 8) & eligible
    both = False
    if n:
        rates = shares.sum(0) / n
        both = all(rates[l] >= 0.05 and good[LANE[GATE] == l].any() for l in (0, 2))
        tv = abs(rates - truth).sum() / 2
        ks = abs(freq.sum(0).cumsum() / n - length_cdf).max()
        if flag >= 8:
            rng = stream(*seed_key)
            mix = rng.multinomial(len(stats), np.full(len(stats), 1 / len(stats)), size=2048)
            counts = mix @ shares
            denom = counts.sum(1)[:, None]
            # A resample with no observation receives maximum distance.
            tv_res = abs(counts / np.maximum(denom, 1) - truth).sum(1) / 2
            ks_res = abs((mix @ freq.cumsum(1)) / np.maximum(denom, 1) - length_cdf).max(1)
            tv_res[denom[:, 0] == 0] = 1
            ks_res[denom[:, 0] == 0] = 1
            tv95, ks95 = np.quantile(tv_res, 0.95), np.quantile(ks_res, 0.95)
    passed = flag >= 8 and tv95 <= 0.08 and ks95 <= 0.08
    return dict(
        case=case,
        method=method,
        trials=sum(d["attempts"] for d in stats),
        paths=n,
        nonempty=flag,
        lower=rates[0],
        middle=rates[1],
        upper=rates[2],
        lower_candidate_sites=int(good[:5].sum()),
        upper_candidate_sites=int(good[8:].sum()),
        two_routes=bool(both),
        tv=tv,
        ks=ks,
        tv95=tv95,
        ks95=ks95,
        distribution_pass=bool(passed),
        full_pass=bool(both and passed),
        steps=sum(r["steps"] for r in stats),
        sampling_s=sum(r["propose_s"] + r["check_s"] for r in stats),
    )


def run(dest):
    start = perf_counter()
    expected = (HERE / "protocol.sha256").read_text().split()[0]
    assert expected == hashlib.sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest()
    dest.mkdir(parents=True, exist_ok=False)
    all_shots, batches, scores, exact, costs = [], [], [], [], []
    archive = pq.ParquetWriter(dest / "paths.parquet", SCHEMA, compression="zstd")
    for cid, case in enumerate(CASES):
        t = perf_counter()
        m = model(case)
        built = perf_counter()
        shots = held_shots(m, cid)
        launched = perf_counter()
        eligible = np.array(
            [
                sum(r["candidate"] for r in shots if r["y"] == y and r["tick"] == 512) == 2
                for y in range(-6, 7)
            ]
        )
        paths = {method: [] for method in METHODS}
        details = {method: [] for method in METHODS}
        for rep in range(REPS):
            for mid in stream(cid, 92, rep).permutation(len(METHODS)):
                name = METHODS[mid]
                if rep and name in ("straight", "minimax"):
                    continue
                rows, record = batch(m, cid, name, rep)
                batches.append(record)
                paths[name].extend(rows)
                details[name].append(record)
        sampled = perf_counter()
        q, gate, law, total = reference(m)
        for i, g in enumerate(GATE):
            exact.append(
                dict(
                    case=case,
                    y=int(Y[g]),
                    q=q[g],
                    share=gate[i],
                    gate_eligible=bool(eligible[i]),
                    total_per_tick=total,
                    mean_length=float(np.sum(1 - law)),
                )
            )
        for r in shots:
            r["q"] = q[GATE[r["y"] + 6]]
            r["covered"] = bool(r["low95"] <= r["q"] <= r["high95"])
        all_shots.extend(shots)
        reference_done = perf_counter()
        for name in METHODS:
            scored = score(
                paths[name],
                details[name],
                gate,
                law,
                eligible,
                case,
                name,
                (cid, 91, METHODS.index(name)),
            )
            scores.append(scored)
        checked = perf_counter()
        for name in METHODS:
            if paths[name]:
                archive.write_table(pa.Table.from_pylist(paths[name], schema=SCHEMA))
        saved = perf_counter()
        costs.append(
            dict(
                case=case,
                model_s=built - t,
                shots_s=launched - built,
                all_generators_s=sampled - launched,
                reference_s=reference_done - sampled,
                all_scores_s=checked - reference_done,
                all_parquet_s=saved - checked,
                elapsed_s=saved - t,
            )
        )
        print(case, "elapsed", round(saved - t, 3), flush=True)
    archive.close()
    for name, rows in (
        ("shots", all_shots),
        ("batches", batches),
        ("scores", scores),
        ("reference", exact),
        ("costs", costs),
    ):
        write(dest, name + ".csv", rows)
    write(dest, "efficiency.csv", efficiency(scores, batches, costs))
    meta = dict(
        protocol=expected,
        seed=ROOT,
        system=platform.platform(),
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        pyarrow=pa.__version__,
        wall_s=perf_counter() - start,
    )
    (dest / "run.json").write_text(json.dumps(meta, indent=2) + "\n")


def efficiency(scores, batches, costs):
    out = []
    for cid, c in enumerate(costs):
        # Charge each strategy the full reference, holdout, scoring and archive overhead
        # for all methods. Wall estimates use the observed number of direct paths.
        common = c["elapsed_s"] - c["all_generators_s"]
        direct, cut = [
            next(s for s in scores if s["case"] == c["case"] and s["method"] == k)
            for k in ("direct", "cut")
        ]
        ratio = None
        if min(direct["paths"], cut["paths"]) > 0:
            ratio = direct["paths"] / cut["paths"]
        mix = stream(cid, 93).multinomial(REPS, np.full(REPS, 1 / REPS), size=2048)

        def counts(method):
            return mix @ np.array(
                [
                    [r["records"], r["propose_s"] + r["check_s"]]
                    for r in batches
                    if r["case"] == c["case"] and r["method"] == method
                ]
            )

        nd, td = counts("direct").T
        nc, tc = counts("cut").T
        ok = (nd > 0) & (nc > 0)
        speed = (td[ok] + common) / (tc[ok] * nd[ok] / nc[ok] + common)
        out.append(
            dict(
                case=c["case"],
                direct_n=direct["paths"],
                cut_n=cut["paths"],
                direct_s=direct["sampling_s"],
                cut_s=cut["sampling_s"],
                common_s=common,
                direct_steps=direct["steps"],
                cut_steps=cut["steps"],
                step_ratio=direct["steps"] / cut["steps"] / ratio if ratio else None,
                sampling_ratio=direct["sampling_s"] / cut["sampling_s"] / ratio if ratio else None,
                adjusted_ratio=(direct["sampling_s"] + common)
                / (cut["sampling_s"] * ratio + common)
                if ratio
                else None,
                adjusted_low=np.quantile(speed, 0.025) if ok.all() else None,
                adjusted_high=np.quantile(speed, 0.975) if ok.all() else None,
                both_distributions=direct["distribution_pass"] and cut["distribution_pass"],
            )
        )
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--out", type=Path, default=OUT)
    run(cli.parse_args().out)
