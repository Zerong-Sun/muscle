"""Reuse the exact V6 OpenMM worker and scorer, substituting only the generator."""

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
V6 = HERE.parent / "v6"
sys.path.insert(1, str(V6))
import run as r  # noqa: E402

OUT = HERE / "results/2026-12-30"
MODES = ("open", "conditional")


def freeze():
    return {
        p: r.digest(HERE / p)
        for p in (
            "generate.py",
            "paired.py",
            "PROTOCOL.md",
            "protocol.sha256",
            "../v6/evaluate.py",
            "../v6/run.py",
        )
    }


def launch(root, mode):
    t = perf_counter()
    worker = root / mode
    worker.mkdir(parents=True)
    assert r.digest(HERE / "PROTOCOL.md") == (HERE / "protocol.sha256").read_text().split()[0]
    assert not os.environ.get("OPENMM_PLUGIN_DIR") and __debug__
    r.dump(worker / "paired.json", dict(mode=mode, sources=freeze()))
    old = r.read(r.OUT / "wall.json")
    for p in ["initial.npz", "freeze.json", "setup.json"]:
        assert r.digest(r.OUT / p) == old["files"][p]
        shutil.copyfile(r.OUT / p, worker / p)
    run_part(root, mode, "propagate")
    elapsed = perf_counter() - t
    wall = dict(
        elapsed=dict(prepare=old["elapsed"]["prepare"], jump=elapsed),
        files={f.name: r.digest(f) for f in worker.iterdir() if f.is_file()},
    )
    r.dump(worker / "wall.json", wall)


def run_part(root, mode, part):
    subprocess.run(
        [sys.executable, "-B", str(HERE / "paired.py"), part, "--root", str(root), "--mode", mode],
        check=True,
    )


def score(root, mode, prior):
    t = perf_counter()
    run_part(root, mode, "check")
    audit = perf_counter() - t
    if prior:
        audit = r.read(prior / (mode + "-analysis") / "decision.json")["audit_s"]
    dest = root / (mode + "-analysis")
    elapsed = r.read(root / mode / "wall.json")["elapsed"]
    costs = sum(elapsed.values()) + audit
    direct = r.read(r.OUT.parent / "Analysis/decision.json")["direct"]
    assert direct["first"] == 0
    decision = dict(
        **r.read(dest / "jump.json"),
        audit_s=audit,
        total_s=costs,
        previous_direct_s=direct["cost_s"],
        matched_ratio=None,
        supports_100x=False,
    )
    r.dump(dest / "decision.json", decision)
    print(mode, decision, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("part", choices=("run", "score", "check", "propagate"))
    cli.add_argument("--root", type=Path, default=OUT)
    cli.add_argument("--mode", choices=MODES)
    cli.add_argument("--previous", type=Path)
    args = cli.parse_args()
    if args.part == "run":
        for m in MODES:
            launch(args.root, m)
    elif args.part == "score":
        for m in MODES:
            score(args.root, m, args.previous)
    else:
        import generate

        assert Path(generate.__file__).resolve().parent == HERE
        os.environ["V10_MODE"] = args.mode
        path = args.root / args.mode
        assert r.read(path / "paired.json") == dict(mode=args.mode, sources=freeze())
        if args.part == "propagate":
            r.worker(path, "jump")
        else:
            import evaluate

            assert evaluate.g is generate
            dest = args.root / (args.mode + "-analysis")
            dest.mkdir()
            evaluate.assess(path, dest, "jump")
