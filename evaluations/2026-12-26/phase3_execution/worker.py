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


ARMS = ("original", "static", "dynamic", "joint")
BASE_ARMS = set(ARMS[:3])


def identifier(value):
    return isinstance(value, str) and bool(value) and value.strip() == value


def number(value):
    return type(value) in (int, float) and 0 <= value <= 1


def read_packet(payload):
    def unique(pairs):
        obj = dict(pairs)
        require(len(obj) == len(pairs))
        return obj

    return json.loads(payload, object_pairs_hook=unique)


def validated_pool(packet):
    require(isinstance(packet, dict) and set(packet) == {"task", "arm", "input"})
    arm = packet["arm"]
    require(identifier(packet["task"]) and arm in ARMS)
    key = "original" if arm == "joint" else arm
    p = packet["input"]
    require(isinstance(p, dict))
    if p.get("source") == "observed":
        require(set(p) == {"source", "pools", "ordinal"})
        pools = p["pools"]
        require(isinstance(pools, dict) and set(pools) == BASE_ARMS)
        for pool in pools.values():
            require(isinstance(pool, list) and len(pool) == 32 and all(map(identifier, pool)))
        ids = set(pools["original"])
        pool = pools[key]
    else:
        require(
            p.get("source") == "distribution"
            and set(p) == {"source", "masses", "ids", "uniforms", "ordinal"}
        )
        ids = p["ids"]
        require(isinstance(ids, list) and 0 < len(ids) <= 32 and all(map(identifier, ids)))
        require(len(set(ids)) == len(ids))
        streams = p["masses"]
        require(isinstance(streams, dict) and set(streams) == BASE_ARMS)
        for weights in streams.values():
            require(isinstance(weights, list) and len(weights) == len(ids))
            require(all(map(number, weights)) and abs(math.fsum(weights) - 1) < 1e-9)
        u = p["uniforms"]
        require(isinstance(u, list) and len(u) == 32 and all(number(x) and x < 1 for x in u))
        cdf = list(accumulate(streams[key]))
        # Scale the lookup to the actual total. Never give rounding residue to a zero bin.
        end = cdf[-1]
        cutoff = math.nextafter(end, 0)
        pool = [ids[bisect_right(cdf, min(v * end, cutoff))] for v in u]
    ranks = p["ordinal"]
    require(isinstance(ranks, dict) and set(ranks) == set(ids))
    require(all(type(x) is int and 0 <= x < len(ids) for x in ranks.values()))
    return pool


def score(packet):
    pool = validated_pool(packet)
    arm = packet["arm"]
    p = packet["input"]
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
        score(read_packet(payload)), sort_keys=True, separators=(",", ":"), allow_nan=False
    )
    cpu = time.process_time_ns() - before
    wall = time.perf_counter_ns() - start
    print(json.dumps(dict(receipt=raw, cpu_ns=cpu, wall_ns=wall)))
