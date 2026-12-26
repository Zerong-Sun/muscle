"""Power sensitivity using historical aggregate proxies. No held-out labels."""

import json
import math
from collections import Counter
from statistics import stdev

import numpy as np
from independence import OLD, D, read
from scipy.stats import nct, t

P = json.loads((D / "protocol.json").read_text())


def sample_size(sd):
    if not math.isfinite(sd) or sd <= 0:
        raise ValueError("positive standard deviation required")
    for n in range(3, 100001):
        crit = t.ppf(1 - P["alpha_two_sided"] / 2, n - 1)
        nc = P["effect_above_delta_pp"] * math.sqrt(n) / sd
        with np.errstate(divide="ignore"):
            if nct.sf(crit, n - 1, nc) >= P["power_min"]:
                return n
    raise ValueError("sample size exceeds available planning grid")


def simulate(n, sd, missing, rng):
    # Model whole-block absence. No incomplete cohort can pass.
    h = P["effect_above_delta_pp"]
    delta = P["delta_research_pp"]
    x = rng.normal(delta + h, sd, (P["simulations"], n))
    lb = x.mean(axis=1) - t.ppf(1 - P["alpha_two_sided"] / 2, n - 1) * x.std(
        axis=1, ddof=1
    ) / np.sqrt(n)
    loo = (x.sum(axis=1) - x.max(axis=1)) / (n - 1)
    complete = rng.random(len(x)) < (1 - missing) ** n
    return round(float(np.mean(complete & (lb > delta) & (loo > 0))), 5)


def build():
    proxy = {
        r["protein"]: float(r["dynamic_minus_standard"])
        for r in read(D.parent / "alkali_dynamic/expected.csv")
        if r["mode"] == "heldout"
    }
    proxy["shared_team"] = (proxy.pop("BacPelA") + proxy.pop("BSP165")) / 2
    sd = stdev(proxy.values())
    n = P["research_group_count"]
    margins = json.loads((OLD / "reader_summary.json").read_text())
    if math.ceil(2 * margins["max_abs_pp"]) != P["delta_research_pp"] or n != sample_size(3 * sd):
        raise ValueError("baseline changed, version the lock")
    rng = np.random.default_rng(P["simulation_seed"])
    scenarios = []
    for scale in (1, 2, 3):
        s = scale * sd
        scenarios.append(
            dict(
                sd_pp=round(s, 5),
                groups=sample_size(s),
                fraction_clearing_primary_at_fixed_n={
                    str(m): simulate(n, s, m, rng) for m in (0, 0.01, 0.05)
                },
            )
        )
    records = read(D.parent / "alkali_dynamic/draws.csv")
    replay = {}
    for scope in ("panel", "open"):
        rows = [r for r in records if r["scope"] == scope]
        counts = Counter(r["protein"] for r in rows)
        if set(counts.values()) != {P["output_slots_per_arm_task"]}:
            raise ValueError("historical sample count")
        complete = [
            r for r in rows if all(r[k + "_pct"] for k in ("standard", "static", "dynamic"))
        ]
        changes = [r for r in rows if r["standard"] != r["dynamic"]]
        replay[scope] = dict(
            rows=len(rows),
            vs_static=sum(r["dynamic"] != r["static"] for r in rows),
            vs_original=len(changes),
            complete=len(complete),
            changed_missing=sum(r not in complete for r in changes),
            comparable_full_mean_pp=round(
                sum(float(r["dynamic_pct"]) - float(r["standard_pct"]) for r in complete)
                / len(rows),
                5,
            )
            if len(complete) == len(rows)
            else None,
        )
    return dict(
        proxy_groups_pp=proxy,
        proxy_sd_pp=sd,
        research_n=n,
        scenarios=scenarios,
        historical_draws=replay,
    )


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, ensure_ascii=False, sort_keys=True))
