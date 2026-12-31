"""Use two other domains for a frozen drive coefficient. One process per domain."""

import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v30"))
import run30 as run  # noqa: E402


def scale(domain):
    other = [
        np.genfromtxt(run.f.HERE / "results" / d / "shots.csv", names=True, delimiter=",")
        for d in run.f.DOMAINS
        if d != domain
    ]
    m = np.median(np.concatenate([z["work"][z["arm"] == 1] for z in other]))
    if m <= 0:
        raise ValueError("positive median needed")
    return min(1.0, np.sqrt(run.f.RT / m))


def launch(name, folder):
    f = run.f
    old, seed = f.waveform, f.SEED
    coeff = scale(name)
    try:
        f.SEED = 2026123136
        f.waveform = lambda: coeff * old()
        run.launch(name, folder)
    finally:
        f.SEED = seed
        f.waveform = old


if __name__ == "__main__":
    launch(sys.argv[1], Path(sys.argv[2]))
