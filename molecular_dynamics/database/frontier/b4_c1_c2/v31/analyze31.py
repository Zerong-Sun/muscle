# ruff: noqa: E402
"""Full paired replay and cross-domain design expectations, without OpenMM."""

from time import perf_counter

START = perf_counter()

import argparse
import csv
from pathlib import Path

import numpy as np
import run31 as r
import score31 as s

ARMS = ("deep", "direct")
FIELDS = ("local", "strict")


def same(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k, v in a.items():
            same(v, b[k])
    elif isinstance(a, list):
        for i, j in zip(a, b, strict=True):
            same(i, j)
    elif isinstance(a, float):
        assert np.isclose(a, b, atol=1.0e-10, rtol=1.0e-9)
    else:
        assert a == b


def enumerate_design(mask, y, draw):
    y = np.asarray(y, float)
    assert mask.shape[1] == 8 and y.shape == (8,) and (mask.mean(0) == 0.5).all()
    n = mask @ y
    rates = (mask @ (y / mask.mean(0))) / 8
    np.testing.assert_allclose(rates.mean(), y.mean())
    both = (mask[:, :4] @ y[:4] > 0) & (mask[:, 4:] @ y[4:] > 0)
    return dict(
        observed_count=int(n[draw]),
        observed_rate=float(rates[draw]),
        expected_count=float(n.mean()),
        true_rate=float(y.mean()),
        variance=float(rates.var()),
        both=bool(both[draw]),
        both_probability=float(both.mean()),
        miss_probability=float((n == 0).mean()),
        histogram=np.bincount(n.astype(int), minlength=5).tolist(),
    )


def combine(metrics):
    hist = np.array([1.0])
    for x in metrics:
        hist = np.convolve(hist, np.asarray(x["histogram"]) / sum(x["histogram"]))
    size = 4 * len(metrics)
    rate = np.arange(len(hist)) / size
    mean = hist @ rate
    var = hist @ ((rate - mean) ** 2)
    np.testing.assert_allclose(
        var, sum(m["variance"] for m in metrics) / len(metrics) ** 2, atol=1.0e-14
    )
    return dict(
        found=sum(m["observed_count"] for m in metrics),
        expected_count=float(size * mean),
        estimate_variance=float(var),
        all_domains_both=all(m["both"] for m in metrics),
        probability_all_domains_both=float(np.prod([m["both_probability"] for m in metrics])),
        pmf=hist.tolist(),
    )


def verify_logs(out):
    d = out.name
    lock = r.read(out / "plan.json")
    assert lock == r.plan(d)
    digest = r.digest(out / "plan.json")
    mini = r.read(out / "minimized.json")
    assert mini["plan"] == digest and mini["sha256"] == r.digest(out / "minimized.npz")
    assert [entry["id"] for entry in mini["records"]] == lock["valid"]
    assert mini["props"] == dict(Threads="2", DeterministicForces="true")
    with np.load(out / "minimized.npz") as z, np.load(r.source(d)) as f:
        np.testing.assert_array_equal(z["ca"], f["ca"])
        assert z["ids"].tolist() == lock["valid"]
        np.testing.assert_array_equal(z["target"], np.where(z["ids"] < 4, 1, -1))
        assert z["starts"].shape == (len(lock["valid"]), *f["x0"].shape)
    logs = {}
    for arm in ARMS:
        log = r.read(out / (arm + ".json"))
        assert log["plan"] == digest and log["minimized"] == mini["sha256"]
        for field in ("openmm", "props", "system_sha256"):
            assert log[field] == mini[field]
        ids = lock["valid"] if arm == "deep" else list(range(8))
        for (i, phase), shot in zip(
            ((i, j) for i in ids for j in (1, 2)), log["shots"], strict=True
        ):
            assert (i, phase) == (shot["id"], shot["phase"])
            assert shot["velocity"] == r.seed(d, i, phase, 0) and shot["noise"] == r.seed(
                d, i, phase, 1
            )
            assert shot["elapsed_s"] > 0
        logs[arm] = log
    return lock, mini, logs


def inspect(out, score_times):
    d = out.name
    lock, mini, logs = verify_logs(out)
    prep = r.read(out / "prep-clock.json")
    md = r.read(out / "md-clock.json")
    meta = r.read(r.V29 / d / "pool.json")
    chosen = lock["draws"]["quota"]["selected"]
    pool = meta["total_s"]
    np.testing.assert_allclose(
        pool,
        sum(
            meta[k]
            for k in ("prepare_s", "generation_s", "screen_s", "archive_other_s", "correction_s")
        ),
    )
    relax = {v["id"]: v["elapsed_s"] for v in mini["records"]}
    min_a = mini["reference"]["elapsed_s"]
    shared = prep["freeze_s"] + prep["prep_s"] - sum(relax.values()) - min_a
    overhead = md["total_s"] - md["deep"] - md["direct"]
    assert min_a > 0 and shared > 0 and overhead >= 0
    summary = {}
    all_rows = []
    sums = dict(
        shared_s=shared,
        md_control_s=overhead,
        v29_s=pool,
        reference_relax_s=min_a,
        all_s=pool + sum(prep.values()) + md["total_s"] + sum(score_times.values()),
    )
    for arm in ARMS:
        scores = s.score(out, arm)
        same(scores, r.read(out / (arm + "-score.json")))
        lookup = {item["id"]: item for item in scores["rows"]}
        rows = []
        for i in range(8):
            item = lookup.get(i, {})
            shot_s = sum(z["elapsed_s"] for z in logs[arm]["shots"] if z["id"] == i)
            role = 1 if i < 4 else -1
            opt_s = relax.get(i, 0.0) if arm == "deep" else 0.0
            row = dict(
                domain=d,
                id=i,
                arm=arm,
                target=role,
                blend=i // 2 % 2,
                strength=i % 2,
                chosen=int(i in chosen),
                ran=int(i in lookup),
                minimize_s=opt_s,
                md_s=shot_s,
                variable_s=opt_s + shot_s,
            )
            for field in ("raw_state", "start_state", "native"):
                row[field] = item.get(field, "")
            for field in (
                "initial_ok",
                "end_ok",
                "backbone_ok",
                "physical",
                "sustained",
                "local",
                "strict",
            ):
                row[field] = int(item.get(field, False))
            for j in range(3):
                z = item.get("projection", [None] * 3)[j]
                row[f"score_{2 + j}"] = "" if z is None else z
                row[f"pass_{2 + j}"] = int(item.get("passed", [False] * 3)[j])
            for j in range(2):
                row[f"trace_{1 + j}"] = item.get("traces", ["", ""])[j]
            rows.append(row)
        all_rows += rows
        full = (
            shared
            + overhead
            + md[arm]
            + score_times[arm]
            + (pool + sum(relax.values()) if arm == "deep" else min_a)
        )
        variable = np.array([row["variable_s"] for row in rows])
        fixed = full - float(variable.sum())
        assert fixed > 0
        sums[arm] = dict(
            charged_full_s=full,
            minimize_s=sum(relax.values()) if arm == "deep" else min_a,
            propagation_s=sum(a["md_s"] for a in rows),
            score_s=score_times[arm],
            md_worker_s=md[arm],
            quota_replay_s=fixed + float(variable[chosen].sum()),
        )
        designs = {}
        for k, m in r.designs().items():
            idx = lock["draws"][k]["draw"]
            costs = fixed + m @ variable
            designs[k] = dict(
                realized_s=float(costs[idx]),
                expected_s=float(costs.mean()),
                **{f: enumerate_design(m, [a[f] for a in rows], idx) for f in FIELDS},
            )
        summary[arm] = dict(
            designs=designs,
            raw_reference=scores["a_state"],
            min_reference=scores["min_a_state"],
            contacts=scores["contact_count"],
            disulfides=scores["disulfides"],
            supported=scores["supported"],
            reference_counts=scores["reference_counts"],
            full={
                k: sum(a[k] for a in rows)
                for k in ("ran", "physical", "local", "strict", "pass_2", "pass_3", "pass_4")
            },
            directions={
                k: [sum(a[k] for a in rows if a["target"] == t) for t in (1, -1)] for k in FIELDS
            },
        )
    np.testing.assert_allclose(
        sums["all_s"] + shared + overhead, sum(sums[k]["charged_full_s"] for k in ARMS)
    )
    return all_rows, summary, sums


def analyze(root):
    for line in (r.HERE / "score.sha256").read_text().splitlines():
        sha, name = line.split()
        assert sha == r.digest(r.HERE / name)
    times = r.read(root / "score-clock.json")
    candidates = []
    detail = {}
    clocks = {}
    for d in r.DOMAINS:
        rows, info, c = inspect(root / d, times[d])
        candidates += rows
        detail[d] = info
        clocks[d] = c
    aggregate = {}
    for arm in ARMS:
        aggregate[arm] = dict(
            complete_s=sum(c[arm]["charged_full_s"] for c in clocks.values()),
            quota_replay_s=sum(c[arm]["quota_replay_s"] for c in clocks.values()),
            designs={},
        )
        for name in r.designs():
            metrics = [detail[d][arm]["designs"][name] for d in r.DOMAINS]
            aggregate[arm]["designs"][name] = dict(
                replay_s=sum(m["realized_s"] for m in metrics),
                expected_s=sum(m["expected_s"] for m in metrics),
                **{f: combine([m[f] for m in metrics]) for f in FIELDS},
            )
    strict = [m["strict"] for m in aggregate["deep"]["designs"].values()]
    supported = all(detail[d]["deep"]["supported"] for d in r.DOMAINS)
    better = (
        supported
        and strict[0]["expected_count"] > 0
        and all(
            strict[0]["estimate_variance"] < b["estimate_variance"] - 1.0e-14
            and strict[0]["probability_all_domains_both"] >= b["probability_all_domains_both"]
            for b in strict[1:]
        )
    )
    return (
        candidates,
        dict(
            per_domain=detail,
            combined=aggregate,
            quota_improves=bool(better),
            all_supported=supported,
            speed_identified=False,
        ),
        dict(stages=clocks, total_s=sum(c["all_s"] for c in clocks.values())),
    )


def signatures(root):
    files = sorted(
        [p for d in r.DOMAINS for p in (root / d).glob("*")]
        + [
            root / f
            for f in ("score-clock.json", "candidates.csv", "comparison.json", "costs.json")
        ]
    )
    return {str(p.relative_to(root)): r.digest(p) for p in files}


def main(root, check):
    if check:
        assert r.read(root / "manifest.json")["files"] == signatures(root)
    rows, comparison, costs = analyze(root)
    for name, obj in [("comparison.json", comparison), ("costs.json", costs)]:
        if check:
            same(obj, r.read(root / name))
        else:
            r.save(root / name, obj)
    if check:
        with (root / "candidates.csv").open() as fp:
            for record, row in zip(csv.DictReader(fp), rows, strict=True):
                assert record.keys() == row.keys()
                for k, v in row.items():
                    if isinstance(v, float):
                        same(v, float(record[k]))
                    else:
                        assert str(v) == record[k]
    else:
        with (root / "candidates.csv").open("x") as fp:
            w = csv.DictWriter(fp, rows[0], lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        files = signatures(root)
        t = perf_counter() - START
        r.save(
            root / "manifest.json",
            dict(files=files, audit_s=t, total_with_audit_s=costs["total_s"] + t),
        )
    print("V31 verified" if check else "V31 archived")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, default=r.HERE / "results")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    main(args.root, args.check)
