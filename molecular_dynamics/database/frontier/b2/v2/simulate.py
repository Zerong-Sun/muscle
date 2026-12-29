"""One trajectory per unique input slot, shared between all frozen selections."""

import sys
from pathlib import Path
from time import perf_counter, process_time

import numpy as np
from setup_b2 import INPUT, P, check, combinations, digest, read, stamp

# isort: split
from physical import correct


def combine(root, n, seed):
    choices = root / f"{n}_{seed}"
    folder = root / f"{n}_{seed}_paired"
    folder.mkdir()
    plans = []
    for arm in P["arms"]:
        plans.extend(dict(r, arm=arm) for r in read(choices / f"{arm}.json")["selected"])
    with np.load(INPUT / f"{n}_{seed}_mixed" / "pool.npz") as a:
        xyz = a["xyz"]
        ca = a["ca"]
    with np.load(choices / "updated.npz") as u:
        assert not set(u["ids"]).intersection(r["id"] for r in plans if r["arm"] == "fixed")
        xyz[u["ids"]] = u["xyz"]
    np.savez_compressed(folder / "pool.npz", xyz=xyz, ca=ca)
    stamp(dict(selected=plans), folder / "picks.json")
    stamp({f: digest(folder / f) for f in ("pool.npz", "picks.json")}, folder / "frozen.json")
    return folder


def run(root):
    t, c = perf_counter(), process_time()
    check(root / "frozen.json")
    assert read(root / "protocol.json") == P
    for n, s in combinations():
        correct(combine(root, n, s), n, s + 16000, "mixed")
    stamp(dict(wall_s=perf_counter() - t, cpu_s=process_time() - c), root / "clock.json")
    stamp(
        {str(f.relative_to(root)): digest(f) for f in sorted(root.glob("*_paired/*"))},
        root / "physical.json",
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
