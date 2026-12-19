"""Exploratory controls after viewing the primary results. All fits remain frozen."""

import math
from itertools import permutations, product
from statistics import mean

from validate import PARAM, choose, group, heat_cases, read, save


def pairing():
    # Mean of the errors over all possible reassignments within each panel.
    # Report per-panel descriptive ranks; no assumption of independent test units.
    rows = []
    b = PARAM["thermal"]["tm_median"]
    for (pm, panel), cases in group(heat_cases(), "pmcid", "block").items():
        if cases[0]["task"] != "thermal" or len(cases) < 2:
            continue
        pred = [b * r["x"] for r in cases]
        truth = [r["y"] for r in cases]

        def loss(p, truth=truth):
            return mean(abs(x - y) for x, y in zip(p, truth, strict=True))

        losses = [loss(p) for p in permutations(pred)]
        expected = mean(abs(x - y) for x, y in product(pred, truth))
        assert abs(expected - mean(losses)) < 1e-10
        rows.append(
            dict(
                pmcid=pm,
                block=panel,
                n=len(cases),
                assignments=len(losses),
                matched=loss(pred),
                shuffled_mean=expected,
                gain=expected - loss(pred),
                at_least_as_good=sum(v <= loss(pred) + 1e-10 for v in losses),
            )
        )
    return rows


def binding():
    out = []
    for (pm, m, s), rs in group(
        read("v8_chem/extra_binding.csv"), "pmcid", "material", "series"
    ).items():
        g = {float(r["time_h"]): r for r in rs if r["time_h"] and r["quality"] == "digitized"}
        if not g:
            continue
        t, u = choose(g)

        def pair(k, g=g):
            return [float(g[k][f]) for f in ["low_pct", "high_pct"]]

        drops = [100 * (x - y) / z for x, y, z in product(pair(t), pair(u), pair(0))]

        def value(k, g=g):
            return float(g[k]["estimate_pct"])

        d = 100 * (value(t) - value(u)) / value(0)
        assert min(drops) <= d <= max(drops)

        # For a fixed negative correction, gain grows monotonically with observed drop.
        def gain(v):
            # Exact plateaus avoid round-off when both absolute errors grow together.
            threshold = -PARAM["history"]["increment"]
            if v <= 0:
                return -threshold
            if v >= threshold:
                return threshold
            return 2 * v - threshold

        out.append(
            dict(
                pmcid=pm,
                material=m,
                series=s,
                drop_pp=d,
                drop_low=min(drops),
                drop_high=max(drops),
                gain=gain(d),
                gain_low=gain(min(drops)),
                gain_high=gain(max(drops)),
                overlap=any(g[k]["near_overlap"] == "1" for k in (0, t, u)),
            )
        )
    return out


def graph_heat():
    groups = group(read("v8_external/thermal.csv"), "pmcid", "material")
    data = []
    for r in read("v8_external/thermal_graph.csv"):
        (a,) = groups[r["pmcid"], r["material"]]
        (b,) = groups[r["pmcid"], "row2"]
        assert a["status"] == "direction_only"
        tm = float(a["tm_c"]) - float(b["tm_c"])
        delta = float(r["readout_2px_min"])
        values = [
            math.log((float(r["half_min"]) + u) / float(b["half_min"])) for u in [-delta, 0, delta]
        ]
        data.append(
            dict(
                pmcid=r["pmcid"],
                material=r["material"],
                delta_c=tm,
                log_ratio=values[1],
                low=values[0],
                high=values[2],
                pred=PARAM["thermal"]["tm_median"] * tm,
            )
        )
    return data


if __name__ == "__main__":
    for name, fn in [("pairing", pairing), ("graph_gain", binding), ("downward", graph_heat)]:
        rows = fn()
        save(name + ".csv", rows)
        print(name, len(rows))
        for k in ["matched", "shuffled_mean", "gain", "gain_low", "gain_high"]:
            if k in rows[0]:
                print(k, mean(mean(r[k] for r in rs) for rs in group(rows, "pmcid").values()))
