"""Supply the archived V6 topology to the frozen V10 scorer for chirality checks."""

import argparse
import shutil
from pathlib import Path
from time import perf_counter

import paired as p


def evaluate(root, prior):
    for mode in p.MODES:
        start = perf_counter()
        saved = p.r.OUT / "initial.pdb"
        target = root / mode / "initial.pdb"
        expected = p.r.read(p.r.OUT / "wall.json")["files"]["initial.pdb"]
        assert p.r.digest(saved) == expected
        if not target.exists():
            shutil.copyfile(saved, target)
        assert p.r.digest(target) == expected
        setup = perf_counter() - start
        if prior:
            setup = p.r.read(prior / (mode + "-analysis") / "total.json")["topology_s"]
        p.score(root, mode, prior)
        path = root / (mode + "-analysis")
        d = p.r.read(path / "decision.json")
        p.r.dump(
            path / "total.json", dict(topology_s=setup, all_s=d["total_s"] + setup, sha256=expected)
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--root", type=Path, default=p.OUT)
    cli.add_argument("--previous", type=Path)
    a = cli.parse_args()
    evaluate(a.root, a.previous)
