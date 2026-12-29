"""Paired rollout metrics. Costs are additive only over whole child processes."""

import csv
import json
import sys
from collections import defaultdict
from statistics import median

import numpy as np
import replay as r
from batch import buckets
from seal import PRODUCTION

N = r.CONFIG["intervals"]["draws"]
SEED = r.CONFIG["intervals"]["seed"]


def select(rows, **keys):
    return [d for d in rows if all(d[k] == v for k, v in keys.items())]


def family_ids():
    with (r.ROOT / "families.csv").open() as f:
        m = {row["root_id"]: row["superfamily"] for row in csv.DictReader(f)}
    assert set(m) == set(r.NAMES)
    labels = [m[name] for name in r.NAMES]
    return np.unique(labels, return_inverse=True)[1]


def resample(family, nblocks, seed=SEED):
    """Pair methods first, sample clusters, and retain whole two-seed batches."""
    rng = np.random.default_rng(seed)
    ids = family_ids() if family else np.arange(len(r.NAMES))
    n = int(ids.max()) + 1
    order = rng.integers(n, size=(N, n))
    # Each outer draw has its own block draws even when a family is repeated.
    rows, _, domains = np.nonzero(order[:, :, None] == ids)
    draws = rng.integers(nblocks, size=(len(rows), nblocks))
    weights = np.bincount(ids)[ids] * n

    def apply(values):
        assert values.shape == (len(ids), nblocks)
        obs = values[domains[:, None], draws].mean(axis=1)
        return np.bincount(rows, weights=obs / weights[domains], minlength=N)

    return apply


def deltas(table, stage):
    for label in ("historical", "matched"):

        def values(mode, key, label=label):
            rows = select(table["quality"], stage=stage, reference=label, mode=mode)
            d = {(x["domain"], x["block"]): x[key] for x in rows}
            return np.array([[d[n, b] for b in (1, 2)] for n in r.NAMES])

        for arm in r.CONFIG[stage]["arms"][1:]:
            for key in r.PRIMARY:
                x = values(arm, key) - values("cold", key)
                for family in (False, True):
                    s = resample(family, 2)(x)
                    ci = np.quantile(s, [0.025, 0.975, 1 - 0.05 / (2 * len(r.PRIMARY))])
                    ids = family_ids() if family else np.arange(len(r.NAMES))
                    avg = float(np.mean([np.mean(x[ids == k]) for k in set(ids)]))
                    table["noninferiority"].append(
                        dict(
                            stage=stage,
                            reference=label,
                            mode=arm,
                            metric=key,
                            unit="family" if family else "domain",
                            n=len(set(ids)),
                            delta=avg,
                            lo95=ci[0],
                            hi95=ci[1],
                            simultaneous_upper=ci[2],
                            worst=x.max(),
                            pass_zero=int(ci[2] <= 0),
                        )
                    )


def cost(rows):
    return sum(row["wall_s"] for row in rows)


def boot_ratio(a, b, seed=SEED):
    assert a.shape == b.shape and a.ndim == 2
    rng = np.random.default_rng(seed)
    cases, blocks = a.shape
    i = rng.integers(cases, size=(N, cases, 1))
    j = rng.integers(blocks, size=(N, cases, blocks))
    v = 1 - b[i, j].sum((1, 2)) / a[i, j].sum((1, 2))
    return tuple(100 * np.quantile(v, [0.025, 0.975]))


def pairs(table):
    profile = table["profile"]
    # Pair by complete billing unit, never prorate a bucket across domains.
    for stage, mode, base in [
        ("X01", "cache", "cold"),
        ("X03", "topology", "cold"),
        ("X03", "async", "cold"),
        ("X03", "async", "topology"),
        ("X05", "async", "cold"),
        ("X05", "parallel", "cold"),
        ("X05", "parallel", "async"),
    ]:
        units = buckets("bucket") if mode in ("async", "parallel") else [[n] for n in r.NAMES]
        blocks = [1] if stage == "X01" else [1, 2]

        def wall(key, stage=stage, units=units, blocks=blocks):
            return np.array(
                [
                    [
                        sum(
                            e["wall_s"]
                            for e in select(profile, stage=stage, block=block, mode=key)
                            if set(e["domains"].split("+")) <= set(unit)
                        )
                        for block in blocks
                    ]
                    for unit in units
                ]
            )

        a, b = wall(base), wall(mode)
        assert np.isclose(a.sum(), cost(select(profile, stage=stage, mode=base)))
        assert np.isclose(b.sum(), cost(select(profile, stage=stage, mode=mode)))
        for u, unit in enumerate(units):
            for j, block in enumerate(blocks):
                table["pairs"].append(
                    dict(
                        stage=stage,
                        base=base,
                        mode=mode,
                        unit="+".join(unit),
                        block=block,
                        base_s=a[u, j],
                        candidate_s=b[u, j],
                        saving_pct=100 * (1 - b[u, j] / a[u, j]),
                    )
                )
        left, right = boot_ratio(a, b) if len(units) >= 4 else ("", "")
        table["timing"].append(
            dict(
                stage=stage,
                base=base,
                mode=mode,
                groups=len(units),
                blocks=len(blocks),
                base_s=a.sum(),
                candidate_s=b.sum(),
                faster=int((b < a).sum()),
                saving_pct=100 * (1 - b.sum() / a.sum()),
                median_saving_pct=100 * np.median(1 - b / a),
                lo95=left,
                hi95=right,
            )
        )
        if len(units) >= 4:
            apply = resample(True, len(blocks))
            lo, hi = np.quantile(100 * (1 - apply(b) / apply(a)), [0.025, 0.975])
            table["family_cost"].append(
                dict(
                    stage=stage,
                    mode=mode,
                    base=base,
                    lo95=lo,
                    hi95=hi,
                    family_weighted_pct=100
                    * (
                        1
                        - np.mean([b[family_ids() == i].mean() for i in range(4)])
                        / np.mean([a[family_ids() == i].mean() for i in range(4)])
                    ),
                )
            )


def score_cost(table, stage):
    folder = r.RAW / ("A01" if stage == "X03" else "A02")
    ledger = list(map(json.loads, (folder / "process.jsonl").read_text().splitlines()))
    order = r.CONFIG[stage]["arms"]
    assert [v["arm"] for v in ledger] == order + order[::-1]
    for i, v in enumerate(ledger):
        rows = json.loads((folder / f"{i}.json").read_text())
        assert v["slot"] == i and v["rc"] == 0 and v["wall_s"] > 0
        expected = select(table["quality"], stage=stage, mode=v["arm"])
        check(rows, expected)
    return {
        arm: {k: median(v[k] for v in select(ledger, arm=arm)) for k in ("wall_s", "cpu_s")}
        for arm in r.CONFIG[stage]["arms"]
    }


def qualification(stage, mode, count, isolates, assessed):
    expected_domains = [r.VILLIN] if stage == "X04" else r.NAMES
    blocks = [1] if stage == "X01" else [1, 2]
    expected = {(n, b) for n in expected_domains for b in blocks}
    assert len(assessed) == len(expected)
    assert {(d["domain"], d["block"]) for d in assessed} == expected
    per_batch = 2 if stage == "X01" else r.CONFIG[stage]["replicas"]
    assert count == len(expected) * per_batch
    if mode == "cold":
        assert not isolates
        return True
    assert len(isolates) == count == len({d["seed"] for d in isolates})
    for n, b in expected:
        assert len(select(isolates, domain=n, block=b)) == per_batch
    return all(d["matched"] for d in isolates)


def summarize(table):
    acc = {k: score_cost(table, k) for k in ("X03", "X05")}
    profile = table["profile"]
    prep = select(profile, stage="F01")
    with r.ZipFile(r.LEGACY / "S03/raw.zip") as z:
        old = r.lines(z, "freeze.jsonl")
    for stage in ("X01", "X02", "X03", "X04", "X05"):
        stages = select(profile, stage=stage)
        for engine, mode in sorted(set((row["engine"], row["mode"]) for row in stages)):
            trials = select(stages, engine=engine, mode=mode)
            freeze = old if stage == "X01" else ([] if stage == "X04" else prep)
            total = cost(freeze) + cost(trials)
            first = select(trials, block=1)
            second = select(trials, block=2)
            isolates = select(table["isolation"], stage=stage, engine=engine, mode=mode)
            verify = acc[stage][mode] if stage in acc else {}
            count = sum(d["replicas"] for d in trials)
            row = dict(
                stage=stage,
                engine=engine,
                mode=mode,
                jobs=len(trials),
                replicas=count,
                prep_s=cost(freeze),
                block1_s=cost(first),
                block2_s=cost(second) if second else "",
                simulation_s=cost(trials),
                production_s=total,
                production_per_replica_s=total / count,
                reserved_device_h=total / 3600,
                cpu_core_h=sum(d["cpu_s"] for d in freeze + trials) / 3600
                if stage != "X01"
                else "",
                bytes=sum(d["size_bytes"] for d in freeze + trials) if stage != "X01" else "",
                verification_s=verify.get("wall_s", ""),
                verification_cpu_s=verify.get("cpu_s", ""),
                production_and_check_s=total + verify["wall_s"] if verify else "",
                paired=len(isolates),
                matched=sum(d["matched"] for d in isolates),
                same_xyz=sum(d["output"] for d in isolates),
                max_dU_kJ_mol=max((d["max_dU_kJ_mol"] for d in isolates), default=""),
                max_dK_kJ_mol=max((d["max_dK_kJ_mol"] for d in isolates), default=""),
            )
            table["costs"].append(row)
            for label in ("historical", "matched") if stage in acc else ("historical",):
                assessed = select(
                    table["quality"], stage=stage, engine=engine, mode=mode, reference=label
                )
                passes = sum(d["pass_all"] for d in assessed)
                good = qualification(stage, mode, count, isolates, assessed)
                table["qualified"].append(
                    dict(
                        stage=stage,
                        engine=engine,
                        mode=mode,
                        reference=label,
                        passed=passes,
                        total=len(assessed),
                        isolation_ok=int(good) if mode != "cold" else "",
                        complete=int(good and passes == len(assessed)),
                        full_s_per_success=(total + verify["wall_s"]) / passes
                        if good and passes and verify
                        else "",
                        device_s_per_success=total / passes if good and passes else "",
                    )
                )


def system_ranges(table):
    """Give each system the same weight within each pair of complete batches."""
    grouped = defaultdict(list)
    for d in table["quality"]:
        key = (d["stage"], d["engine"], d["mode"], d["reference"], d["domain"])
        grouped[key].append(d)
    for (stage, eng, mode, ref, domain), group in sorted(grouped.items()):
        blocks = sorted(d["block"] for d in group)
        assert blocks == ([1] if stage == "X01" else [1, 2])
        row = dict(
            stage=stage, engine=eng, mode=mode, reference=ref, domain=domain,
            batches=len(group), passed=sum(d["pass_all"] for d in group),
        )
        for key in r.PRIMARY:
            vals = [d[key] for d in group]
            limits = [d["ref_" + key] for d in group]
            assert len(set(limits)) == 1 and np.isfinite(vals).all()
            row["limit_" + key] = limits[0]
            row["mean_" + key] = np.mean(vals)
            row["min_" + key] = min(vals) if len(vals) > 1 else ""
            row["max_" + key] = max(vals) if len(vals) > 1 else ""
            row["passed_" + key] = sum(d["pass_" + key] for d in group)
        table["systems"].append(row)


def load(table):
    for stage in r.FORMAL:
        ledger = list(
            map(json.loads, (r.RAW / "exclusive" / (stage + ".jsonl")).read_text().splitlines())
        )
        assert ledger[0]["phase"] == "before" and ledger[-1]["phase"] == "end"
        assert not ledger[-1]["overlap"] and ledger[-1]["rc"] == 0
        samples = ledger[:-1]
        assert all(d["foreign"] == 0 for d in samples) and any(d["own"] for d in samples)
        prefix = dict(
            stage=stage,
            start=samples[0]["time"],
            end=ledger[-1]["time"],
            reads=len(samples),
            own_reads=sum(q["own"] > 0 for q in samples),
            foreign_reads=0,
            desktop_pct_median=median(d["desktop_pct"] for d in samples),
            renderer_pct_max=max(d["renderer_pct"] for d in samples),
        )
        table["exclusivity"].append(prefix)
        rel = r.RAW.relative_to(r.ROOT) / stage
        if stage in ("Y02", "K02"):
            sub, name = ("sync", "load") if stage == "Y02" else ("sweep", "timed_load")
            src = r.ROOT / sub / rel / (name + ".jsonl")
            observations = list(map(json.loads, src.read_text().splitlines()))
        else:
            root = r.ROOT / "neighbor" if stage == "N02" else r.ROOT
            with r.ZipFile(root / rel / "raw.zip") as z:
                observations = r.lines(z, "load.jsonl")
        assert observations and all(
            prefix["start"] <= q["time"] <= prefix["end"] and not q["other_v17"]
            for q in observations
        )
        prefix["thermal_reads"] = len(observations)
        for p in select(table["profile"], stage=stage):
            assert prefix["start"] <= p["start"] < p["end"] <= prefix["end"]
            window = [q for q in observations if p["start"] <= q["time"] <= p["end"]]
            p["samples"] = len(window)
            for k in ("gpu_pct", "die_max_C", "thermal_state", "load1"):
                p[k] = median(q[k] for q in window) if window else ""
        for k in ("gpu_pct", "die_max_C", "thermal_state", "load1"):
            vals = [q[k] for q in observations]
            prefix[k + "_min"] = min(vals)
            prefix[k + "_median"] = median(vals)
            prefix[k + "_max"] = max(vals)


def thermal(table):
    for n in r.NAMES:
        for stage, mode in (
            ("R01", "reference"),
            ("X03", "cold"),
            ("X03", "topology"),
            ("X03", "async"),
            ("X05", "cold"),
            ("X05", "async"),
            ("X05", "parallel"),
        ):
            group = select(table["replicas"], domain=n, stage=stage, mode=mode)
            assert len(group) == 4 and len({g["rng"] for g in group}) == 4
            means = np.array([v["mean_K"] for v in group])
            dist = np.random.default_rng(SEED).choice(means, size=(N, len(group))).mean(axis=1)
            lo, hi = np.quantile(dist, [0.025, 0.975])
            table["thermostat"].append(
                dict(
                    domain=n,
                    stage=stage,
                    mode=mode,
                    runs=len(group),
                    mean_K=means.mean(),
                    lo95_K=lo,
                    hi95_K=hi,
                    early_K=np.mean([v["early_K"] for v in group]),
                    late_K=np.mean([v["late_K"] for v in group]),
                    within_sd_K=np.mean([v["sd_K"] for v in group]),
                    canonical_sd_K=group[0]["canonical_sd_K"],
                    variance_ratio=np.mean([(v["sd_K"] / v["canonical_sd_K"]) ** 2 for v in group]),
                )
            )


def validate_repeats(table):
    with (r.LEGACY / "replicas.csv").open() as f:
        v1 = {(int(x["seed"]), x["mode"]): x for x in csv.DictReader(f) if x["stage"] == "S06"}
    assert len(v1) == 20
    for row in select(table["replicas"], stage="X01"):
        original = v1[row["seed"], row["mode"]]
        table["repeat"].append(
            dict(
                domain=row["domain"],
                mode=row["mode"],
                seed=row["seed"],
                same_xyz=int(original["xyz_sha"] == row["xyz_sha"]),
                delta_T_K=row["mean_K"] - float(original["mean_T_K"]),
            )
        )


def check(actual, expected):
    assert len(actual) == len(expected)
    for source, target in zip(actual, expected, strict=True):
        assert set(source) == set(target)
        for k, v in target.items():
            if isinstance(v, (float, np.floating)):
                assert np.isclose(float(source[k]), v, rtol=1e-9, atol=1e-12), (k, source[k], v)
            else:
                assert str(source[k]) == str(v if v is not None else ""), (k, source[k], v)


def materialize(table, write):
    for name, rows in sorted(table.items()):
        assert rows, name
        keys = dict.fromkeys(k for rec in rows for k in rec)
        filled = [{k: rec.get(k, "") for k in keys} for rec in rows]
        path = r.RAW / (name + ".csv")
        if write:
            with path.open("x") as f:
                writer = csv.DictWriter(f, fieldnames=keys, lineterminator="\n")
                writer.writeheader()
                writer.writerows(filled)
        with path.open() as f:
            check(list(csv.DictReader(f)), filled)
        print(name, len(rows))


def full():
    table = defaultdict(list)
    ref = r.load_refs()
    recorded = set()
    for stage in PRODUCTION:
        groups = r.collect(stage, ref, table)
        if stage == "F01":
            continue
        r.compare(stage, groups, table)
        ids = {
            row["rng"] for row in select(table["replicas"], stage=stage) if row["rng"] is not None
        }
        assert not recorded.intersection(ids)
        recorded.update(ids)
        if stage == "R01":
            matched = r.read_refs(groups)
        else:
            r.judge(stage, groups, ref, matched, table)
    frames = [r.long(stage, ref, table) for stage in r.PHYSICS]
    table["long_quality"].append(
        dict(
            stage="L01+L02",
            engine="loop",
            seed="pooled",
            frames=40,
            **r.score(r.VILLIN, np.concatenate(frames), ref, ref["villin_refs"]),
        )
    )
    import persistence

    persistence.audit(table, ref)
    persistence.nanosecond(table, ref)
    validate_repeats(table)
    deltas(table, "X03")
    deltas(table, "X05")
    thermal(table)
    pairs(table)
    summarize(table)
    system_ranges(table)
    load(table)
    import ledger

    ledger.ledger(table)
    return table


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Run without -O. Use --write for the first release only.")
    materialize(full(), len(sys.argv) > 1)
