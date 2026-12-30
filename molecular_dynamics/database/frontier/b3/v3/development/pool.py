# ruff: noqa: E402
"""Diagnostics confined to development pairs. Never reads any v3 test input."""

import csv
import importlib
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OLD = ROOT.parent / "v1"
sys.path[:0] = [str(OLD), str(ROOT)]
from model import Geometry, rms
from panel.judge import squared_errors
from policy import SEEDS, select
from search import digest


def compare(module):
    path = (
        importlib.import_module(module + ".generator")
        if module != "base"
        else importlib.import_module("policy")
    )
    for group in ("v1/panel", "v1/midrange", "v2/heldout"):
        for f in sorted((ROOT.parent / group / "public").glob("*.npy")):
            g = Geometry(np.load(f))
            b = np.load(ROOT.parent / group / "sealed" / f.name)
            move = squared_errors(g.a[None], b)[0]
            mask = move >= 0.15**2
            pos = np.sqrt(move.mean()) >= 0.09 and mask.sum() >= 4
            for seed in SEEDS:
                tick = time.process_time()
                pool = path.proposals(g, np.random.default_rng([seed, 0]))
                seconds = time.process_time() - tick
                assert pool.shape == (64, *g.a.shape) and np.isfinite(pool).all()
                sel, feats = select(g, pool)
                good = (feats[:, 0] > 0) & (feats[:, 1] >= 0.7) & (feats[:, 3] <= 0.60)
                eligible = good & (feats[:, 2] >= 3) & (feats[:, 3] >= 0.15)
                sel = [i for i in sel if i >= 0]
                err = squared_errors(pool, b)
                hit = (
                    (np.sqrt(err.mean(1)) <= 0.14)
                    & (err.mean(1) < squared_errors(pool, g.a).mean(1))
                    & (err[:, mask].mean(1) <= 0.36 * move[mask].mean())
                    if pos
                    else np.zeros(64, bool)
                )
                close = [
                    float(rms(pool[j], pool[i]))
                    for idx, i in enumerate(sel)
                    for j in sel[idx + 1 :]
                ]
                yield dict(
                    code=digest(Path(path.__file__)),
                    method=module,
                    case=f.stem,
                    kind="positive" if pos else "control",
                    seed=seed,
                    raw=hit.sum(),
                    valid=int((good & hit).sum()),
                    eligible=int((eligible & hit).sum()),
                    chosen=int(hit[sel].sum()),
                    chosen_eligible=int(eligible[sel].sum()),
                    chosen_eligible_hits=int((eligible & hit)[sel].sum()),
                    eligible_total=eligible.sum(),
                    valid_total=good.sum(),
                    closest_nm=np.sqrt(err.mean(1).min()),
                    min_selected_spacing_nm=min(close, default=None),
                    selected_pairs_within_width=sum(d <= 0.1 for d in close),
                    gen_cpu_s=seconds,
                )


if __name__ == "__main__":
    with Path(sys.argv[2]).open("x") as f:
        for i, row in enumerate(compare(sys.argv[1])):
            if i == 0:
                w = csv.DictWriter(f, fieldnames=list(row))
                w.writeheader()
            w.writerow(row)
            f.flush()
