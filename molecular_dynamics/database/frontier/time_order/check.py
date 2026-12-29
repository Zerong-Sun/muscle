"""Negative control for temporal labels. Reuse the fixed mdCATH contact archive."""
import csv
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "sampling"))
from replay import TEMPS, read_all  # noqa: E402


def flips(trajectory):
    """Fraction of pairs changing status between adjacent saved frames."""
    return np.mean(trajectory[1:] != trajectory[:-1])


def expected_flips(trajectory):
    """Exact expectation under a uniform permutation of entire frames."""
    n = len(trajectory)
    counts = trajectory.sum(axis=0, dtype=np.float64)
    return np.mean(2 * counts * (n - counts) / (n * (n - 1)))


def check():
    rng = np.random.default_rng(20261229)
    for domain, (ref, _, series) in read_all().items():
        for temp, replicas in zip(TEMPS, series, strict=True):
            shuffled = [x[rng.permutation(len(x))] for x in replicas]
            # Identical counts for every individual contact in every replica.
            np.testing.assert_array_equal(replicas.sum(axis=1), np.sum(shuffled, axis=1))
            for kind, mask in (("native", ref < 8), ("near", ref >= 8)):
                if not mask.any():
                    raise ValueError(f"No {kind} pairs in {domain}")
                x = replicas[..., mask]
                y = np.asarray(shuffled)[..., mask]
                yield dict(domain=domain, temperature_K=temp, group=kind,
                           pairs=int(mask.sum()), replicas=len(x), frames=x.shape[1],
                           original_pct=100 * np.mean([flips(z) for z in x]),
                           expected_shuffle_pct=100 * np.mean([expected_flips(z) for z in x]),
                           one_shuffle_pct=100 * np.mean([flips(z) for z in y]))


if __name__ == "__main__":
    rows = list(check())
    with (HERE / "conditions.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for kind in ("native", "near"):
        group = [r for r in rows if r["group"] == kind]
        print(kind, {k: np.mean([r[k] for r in group]) for k in rows[0] if k.endswith("_pct")})
        print("Conditions with an expected increase:",
              sum(r["expected_shuffle_pct"] > r["original_pct"] for r in group), "/", len(group))
