"""Negative control. Read a public split on stdin and emit only submissions on stdout."""

import json
import sys
from time import perf_counter, process_time


def predict(split):
    rows = []
    for case in split["cases"]:
        start, cpu = perf_counter(), process_time()
        prediction = case["a_nm"]
        if case["task"] == "path":
            prediction = [prediction] * (case["length"] - 1) + [case["b_nm"]]
        size = len(json.dumps(prediction, separators=(",", ":")).encode())
        cost = dict.fromkeys(split["cost_fields"])
        cost.update(
            wall_s=perf_counter() - start,
            cpu_core_s=process_time() - cpu,
            gpu_device_s=0,
            storage_bytes=size,
            failures=0,
        )
        rows.append(
            dict(id=case["id"], condition=case["target"], prediction_nm=prediction, cost=cost)
        )
    return rows


if __name__ == "__main__":
    json.dump(predict(json.load(sys.stdin)), sys.stdout, allow_nan=False)
