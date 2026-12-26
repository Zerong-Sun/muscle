"""Single-use anonymous decision worker. Only JSON from stdin. No model or data imports."""

import json
import math
import sys
import time
from bisect import bisect_right
from collections import Counter
from itertools import accumulate


def require(valid):
    if not valid:
        raise ValueError("invalid decision packet")


def score(packet):
    arm = packet["arm"]
    key = "original" if arm == "joint" else arm
    p = packet["input"]
    if p["source"] == "observed":
        pool = p["pools"][key]
    else:
        require(p["source"] == "distribution")
        masses = p["masses"][key]
        require(len(masses) == len(set(p["ids"])) == len(p["ids"]))
        require(all(math.isfinite(v) and v >= 0 for v in masses) and abs(sum(masses) - 1) < 1e-9)
        cdf = list(accumulate(masses))
        cdf[-1] = 1.0
        require(all(0 <= v < 1 for v in p["uniforms"]))
        pool = [p["ids"][bisect_right(cdf, v)] for v in p["uniforms"]]
    require(len(pool) == 32 and all(isinstance(v, str) and v for v in pool))
    count = Counter(pool)
    first = max(count, key=count.get)
    picked = first
    conflict = tied = None
    if arm == "joint":
        values = p["ordinal"]

        # Doubled midrank in descending order. Only IDs present in this packet enter.
        def rank2(k, metric):
            return 1 + sum((metric[j] >= metric[k]) + (metric[j] > metric[k]) for j in count)

        total = {k: rank2(k, count) + rank2(k, values) for k in count}
        tied = sum(v == min(total.values()) for v in total.values()) > 1
        conflict = values[first] < max(values[k] for k in count)
        picked = sorted(count, key=lambda j: (total[j], -count[j], pool.index(j)))[0]
    freq = sorted(count.values(), reverse=True) + [0]
    return dict(
        task=packet["task"],
        arm=arm,
        pool=pool,
        pick=picked,
        unique=len(count),
        top_gap=freq[0] - freq[1],
        conflict=conflict,
        rank_tie=tied,
    )


if __name__ == "__main__":
    payload = sys.stdin.buffer.read()
    start = time.perf_counter_ns()
    before = time.process_time_ns()
    raw = json.dumps(
        score(json.loads(payload)), sort_keys=True, separators=(",", ":"), allow_nan=False
    )
    cpu = time.process_time_ns() - before
    wall = time.perf_counter_ns() - start
    print(json.dumps(dict(receipt=raw, cpu_ns=cpu, wall_ns=wall)))
