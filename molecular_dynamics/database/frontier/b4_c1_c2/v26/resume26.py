"""One-time score-only continuation. Original propagation is never restarted."""

import json
import subprocess
import sys
from time import perf_counter

from study26 import HERE, sha


def main():
    out = HERE / "results"
    times = {}
    for line in (HERE / "initial/times.txt").read_text().splitlines()[1:4]:
        k, v = line.split()
        times[k] = float(v)
    d = sha(out / "allocation.json")
    assert all(
        json.loads((out / f"{a}.json").read_text())["decision"] == d for a in ["deep", "direct"]
    )
    for tag in ("score-deep", "score-direct"):
        assert not (out / (tag + ".csv")).exists()
        t = perf_counter()
        subprocess.run([sys.executable, HERE / "study26.py", out, tag], check=True)
        times[tag] = perf_counter() - t
    times.update(
        proposed_s=times["generate"] + times["deep"] + times["score-deep"],
        direct_s=times["direct"] + times["score-direct"],
        sum_stages_s=sum(times.values()),
        score_only_restart=True,
    )
    with (out / "timing.json").open("x") as f:
        json.dump(times, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
