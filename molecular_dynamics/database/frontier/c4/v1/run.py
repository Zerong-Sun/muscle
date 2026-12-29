"""Run in a fresh directory, or verify the frozen v1 archive without overwriting it."""

import argparse
import csv
import json
import tempfile
import time
from datetime import datetime
from pathlib import Path

import numpy as np

from .evaluate import arrays, evaluate, navigation, reference
from .fit import valid
from .grid import grid_diagnostics
from .model import CFG, HERE, process
from .predict import check_freeze, cost, digest, predict, write_json, write_table
from .score import score

ARCHIVE = HERE / "results" / "2026-12-29" / "C4-001"


def checksums(out):
    return {
        f.name: digest(f)
        for f in sorted(out.iterdir())
        if f.is_file() and f.name not in {"manifest.json", ".DS_Store"}
    }


def execute(out):
    t, c = time.perf_counter(), time.process_time()
    predict(out)
    evaluate(out)
    with cost(out, "score"):
        score(out, out)
    check_freeze(out)
    files = checksums(out)
    size = sum((out / k).stat().st_size for k in files)
    write_json(
        out / "manifest.json",
        dict(
            finished=datetime.now().astimezone().isoformat(),
            wall_s=time.perf_counter() - t,
            cpu_s=time.process_time() - c,
            gpu_s=0,
            fee="unknown",
            bytes_before_manifest=size,
            sha256=files,
        ),
    )


def check_models(out, dest):
    shortlist = []
    with (
        np.load(out / "operator.npz", allow_pickle=False) as op,
        np.load(out / "validation.npz", allow_pickle=False) as ref,
        np.load(out / "calibration.npz", allow_pickle=False) as cal,
    ):
        for name in CFG["systems"]:
            labels, p, mu = process(name)
            model = arrays(op, name + "_")
            data = arrays(ref, name + "_")
            for field, expected in (("p", p), ("mu", mu)):
                np.testing.assert_allclose(data[field], expected, atol=1e-12)
            np.testing.assert_allclose(reference(labels, p), [data["q"], data["m"]])
            shortlist.extend(navigation(name, model, arrays(cal, name + "_")))
            for method in labels.methods:
                fit = arrays(model, method + "_")
                for task in ("q", "m"):
                    coef = np.linalg.solve(fit[f"{task}_op"], fit[f"{task}_rhs"][..., None])
                    solved = (fit[f"{task}_basis"] @ coef)[..., 0]
                    if task == "q":
                        solved += labels.b
                    np.testing.assert_allclose(solved, fit[task], atol=1e-10)
                flags = [valid(labels, q, m) for q, m in zip(fit["q"], fit["m"], strict=True)]
                np.testing.assert_array_equal(flags, fit["valid"])
    write_table(dest / "navigation.csv", shortlist)
    write_table(dest / "grid.csv", list(grid_diagnostics()))


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def compare_tables(original, rebuilt):
    for f in original.glob("*.csv"):
        if f.name != "costs.csv":
            for a, b in zip(rows(f), rows(rebuilt / f.name), strict=True):
                if a.keys() != b.keys():
                    raise ValueError(f"column mismatch in {f.name}")
                for k in a:
                    if a[k] != b[k]:
                        np.testing.assert_allclose(float(a[k]), float(b[k]), rtol=1e-9, atol=1e-9)


def verify(out, replay=False):
    check_freeze(out)
    manifest = json.loads((out / "manifest.json").read_text())
    if manifest["sha256"] != checksums(out):
        raise ValueError("archive checksum mismatch")
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp)
        check_models(out, dest)
        score(out, dest)
        compare_tables(out, dest)
        if replay:
            fresh = dest / "replay"
            execute(fresh)
            compare_tables(out, fresh)
            for f in out.glob("*.npz"):
                with np.load(f) as a, np.load(fresh / f.name) as b:
                    if set(a.files) != set(b.files):
                        raise ValueError(f"key mismatch in {f.name}")
                    for key in a:
                        np.testing.assert_allclose(a[key], b[key], rtol=1e-9, atol=1e-9)
    n = CFG["fit_seeds"]
    costs = rows(out / "costs.csv")
    gaps, shuffle = rows(out / "gaps.csv"), rows(out / "shuffle.csv")
    if (
        len(gaps) != n
        or any(int(r["fragments_removed"]) <= 0 for r in gaps)
        or len(shuffle) != len(CFG["systems"])
        or any(r["rejected"] != "True" for r in shuffle)
        or sum(r["phase"] == "train" for r in costs) != len(CFG["systems"]) * n
        or any(r["status"] != "ok" for r in costs)
    ):
        raise ValueError("control or cost audit failed")
    print(f"Verified {len(manifest['sha256'])} files, {len(gaps)} gaps, {len(shuffle)} shuffles")
    for row in rows(out / "validation.csv"):
        print(row["system"], row["method"], row["decision"], row["failures"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="create a fresh run, never overwrite")
    parser.add_argument("--archive", type=Path, default=ARCHIVE, help="archive to verify")
    parser.add_argument("--replay", action="store_true", help="also regenerate all draws")
    args = parser.parse_args()
    if args.out:
        execute(args.out)
    verify(args.out or args.archive, args.replay)
