"""Development only. Group paired seeds by released case, never pool methods."""

from pathlib import Path
import sys, importlib.util
import numpy as np
from catalog import B, HERE, write
from design import variants

sys.path.insert(0, str(B / "v1"))
from model import Geometry
from policy import SEEDS, select


def load(path):
    spec = importlib.util.spec_from_file_location("loaded", path)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def probe():
    for name in sys.argv[2:] or ["compact", "opening", *variants]:
        folder = B / "v7" if name == "compact" else (B / "v8" if name == "opening" else HERE)
        propose = load(folder / name / "generator.py").proposals
        for panel, ids in [
            ("v6/exam", ["n01", "n02", "n05"]),
            ("v7/reserve", ["n02"]),
            ("v8/exam", ["p04", "p05", "p06", "p07"]),
        ]:
            judge = load(B / panel / "judge.py").judge
            for case in ids:
                a = np.load(B / panel / "public" / (case + ".npy"))
                g = Geometry(a)
                for seed in SEEDS:
                    x = propose(g, np.random.default_rng([seed, 0]))
                    assert x.shape == (64, *a.shape)
                    selected, features = select(g, x)
                    _, hit, err = judge(case, x)
                    valid = (
                        (features[:, 0] > 0) & (features[:, 1] >= 0.7) & (features[:, 3] <= 0.60)
                    )
                    eligible = valid & (features[:, 2] >= 3) & (features[:, 3] >= 0.15)
                    pick = np.zeros(64, bool)
                    pick[[k for k in selected if k >= 0]] = True
                    yield dict(
                        method=name,
                        case=panel[:2] + "_" + case,
                        seed=seed,
                        valid=valid.sum(),
                        geometric=(hit & valid).sum(),
                        selected=(hit & pick).sum(),
                        static=(hit & eligible).sum(),
                        selected_static=(hit & pick & eligible).sum(),
                        eligible=eligible.sum(),
                        picked_eligible=(eligible & pick).sum(),
                        best_nm=err[valid].min(),
                    )


if __name__ == "__main__":
    write(Path(sys.argv[1]), list(probe()))
