"""End-to-end timing with allocation frozen before any new MD outcomes."""

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from time import perf_counter as now

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "v18"))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def evaluate(out, arm):
    import numpy as np
    import study18 as s
    from motion26 import b

    table, _ = s.score(out, arm)
    n = len(table)
    if not n:
        return [], dict(n=0)
    c = b.Joint()
    with np.load(out / (arm + ".npz")) as f:
        y = f["ends"]
        for j, row in enumerate(table):
            row["hydrogen"] = int(
                all(c.check(v)["h_heavy"] == c.check(v)["h_h"] == 0 for v in y[2 * j : 2 * j + 2])
            )
            row["strict"] = row["pass_1155"] * row["hydrogen"]
    sums = dict(n=n)
    for key in ("local", "pass_1185", "pass_1155", "strict"):
        sums[key] = sum(row[key] for row in table)
        if arm == "deep":
            sums["ht_" + key] = sum(row[key] / row["p"] for row in table) / 12
    return table, sums


def main(out, engine):
    t0 = now()
    out.mkdir(exist_ok=False)
    files = [HERE / x for x in ("PROTOCOL.md", "motion26.py", "physics26.py", "study26.py")] + [
        ROOT / x
        for x in (
            "v18/study18.py",
            "v18/physical18.py",
            "v22/branched22.py",
            "v23/pulse23.py",
            "v25/events25.py",
        )
    ]
    (out / "freeze.json").write_text(json.dumps({f.name: sha(f) for f in files}, indent=2) + "\n")
    frozen = None
    times = {}
    for stage in ("generate", "deep", "direct", "score-deep", "score-direct"):
        if stage == "generate":
            cmd = [sys.executable, HERE / "motion26.py", out]
        elif stage in ("deep", "direct"):
            cmd = [engine, HERE / "physics26.py", out, stage]
        else:
            cmd = [sys.executable, HERE / "study26.py", out, stage]
        if stage != "generate":
            assert frozen == sha(out / "allocation.json")
        t = now()
        subprocess.run(cmd, check=True)
        times[stage] = now() - t
        print(stage, times[stage], flush=True)
        if stage == "generate":
            frozen = sha(out / "allocation.json")
    times.update(
        total_s=now() - t0,
        proposed_s=times["generate"] + times["deep"] + times["score-deep"],
        direct_s=times["direct"] + times["score-direct"],
    )
    (out / "timing.json").write_text(json.dumps(times, indent=2) + "\n")


if __name__ == "__main__":
    path = Path(sys.argv[1]).resolve()
    if sys.argv[2] == "run":
        main(path, sys.argv[3])
    else:
        tag = sys.argv[2]
        rows, summary = evaluate(path, tag[6:])
        (path / (tag + ".json")).write_text(json.dumps(summary, indent=2) + "\n")
        if rows:
            with (path / (tag + ".csv")).open("x") as f:
                w = csv.DictWriter(f, rows[0], lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
