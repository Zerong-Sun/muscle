"""Material-matched endpoint transfer, holding out complete papers."""

from collections import defaultdict
from statistics import mean

import numpy as np
from benchmark import S, group, read, save, wmedian


def endpoints(raw):
    series = defaultdict(list)
    for r in raw:
        if r["quality"] == "reported":
            series[(r["pmcid"], r["panel"], r["material"])].append(r)
    data = []
    for (p, b, m), rows in sorted(series.items()):
        axis = rows[0]["axis"]
        col = "temperature_c" if axis == "temperature" else "ph"
        values = sorted((float(r[col]), r) for r in rows)
        assert len({v for v, r in values}) == len(rows) >= 2
        assert len({r["reference"] for r in rows}) == 1
        low, start = values[0]
        high, end = values[-1]
        data.append(
            dict(
                pmcid=p,
                panel=b,
                material=m,
                axis=axis,
                low=low,
                high=high,
                span=high - low,
                x=float(start["log_ratio"]),
                y=float(end["log_ratio"]),
                start=start["locator"],
                end=end["locator"],
                low_origin=start["legacy"],
                high_origin=end["legacy"],
            )
        )
    return data


def train_weights(rows):
    scoped = group(rows, "pmcid")
    items = [(r, 1 / len(g)) for g in scoped.values() for r in g]
    return (
        wmedian((r["y"], w) for r, w in items),
        wmedian((r["y"] - r["x"], w) for r, w in items),
        wmedian(((r["y"] - r["x"]) / r["span"], w) for r, w in items),
    )


def predict(rows):
    result = []
    for pm, held in group(rows, "pmcid").items():
        others = [r for r in rows if r["pmcid"] != pm]
        med, change, rate = train_weights(others)
        for r in held:
            x = r["x"]
            for m, value in dict(
                no_change=0.0,
                other_median=med,
                persistence=x,
                shift=x + change,
                per_degree=x + r["span"] * rate,
            ).items():
                result.append(
                    dict(
                        pmcid=pm,
                        panel=r["panel"],
                        material=r["material"],
                        model=m,
                        predicted=value,
                        observed=r["y"],
                        error=abs(value - r["y"]),
                    )
                )
    return result


def results(label, rows):
    preds = predict(rows)
    papers = {}
    for m, part in group(preds, "model").items():
        papers[m] = [
            mean(r["error"] for r in data) for _, data in sorted(group(part, "pmcid").items())
        ]
    result = []
    base = np.array(papers["persistence"])
    idx = np.random.default_rng(101219).integers(0, len(base), size=(10000, len(base)))
    for name, errors in papers.items():
        diff = np.array(errors) - base
        lo, hi = np.quantile(diff[idx].mean(axis=1), [0.025, 0.975])
        result.append(
            dict(
                sample=label,
                model=name,
                papers=len(base),
                materials=len(rows),
                mae=mean(errors),
                delta_vs_persistence=mean(diff),
                lo=lo,
                hi=hi,
                wins=int((diff < -1e-12).sum()),
            )
        )
    return result


def main():
    points = endpoints(read(S / "v10_paired/pairs.csv"))
    temp = [r for r in points if r["axis"] == "temperature"]
    assert len(temp) == 34 and len(group(temp, "pmcid")) == 11
    save("endpoints", points)
    save("transport_predictions", predict(temp))
    save(
        "transport",
        results("all", temp)
        + results("omit_10992289", [r for r in temp if r["pmcid"] != "PMC10992289"])
        + results(
            "no_old_thermal", [r for r in temp if r["low_origin"] == r["high_origin"] == "none"]
        ),
    )
    print("Temperature", len(temp), "pH", len(points) - len(temp))


if __name__ == "__main__":
    main()
