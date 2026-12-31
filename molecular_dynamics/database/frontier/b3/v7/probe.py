"""Development only. Score the raw pools on the three already released positives."""
import csv
import importlib.util
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
V6 = HERE.parent / "v6"
sys.path[:0] = [str(HERE.parent / "v1"), str(V6 / "exam")]
from judge import judge
from model import Geometry
from policy import SEEDS, select


def probe(generator, out):
    spec = importlib.util.spec_from_file_location("candidate", generator)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    with open(out, "x") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow("case seed valid within closer match selected best_nm".split())
        for case in ["n01", "n02", "n05"]:
            a = np.load(V6 / "exam/public" / (case + ".npy"))
            g = Geometry(a)
            for seed in SEEDS:
                x = module.proposals(g, np.random.default_rng([seed, 0]))
                assert x.shape == (64, *a.shape)
                selected, features = select(g, x)
                _, match, err = judge(case, x)
                valid = (features[:, 0] > 0) & (features[:, 1] >= .70) & (features[:, 3] <= .60)
                within = valid & (err <= .14)
                closer = within & (err < features[:, 3])
                ids = [k for k in selected if k >= 0]
                writer.writerow([case,seed,valid.sum(),within.sum(),closer.sum(),
                                 (valid & match).sum(),match[ids].sum(),min(err[valid])])


if __name__ == "__main__":
    probe(*sys.argv[1:])
