"""Create independent synthetic observations and answer keys. Only score.py reads keys."""

import argparse
import json
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
N = 1200


def signals(rng, size):
    def switch(p, r):
        jumps = rng.random(size)
        s = np.zeros(size, dtype=int)
        for i in range(1, size[1]):
            last = s[:, i - 1]
            s[:, i] = last ^ (jumps[:, i] < np.where(last, r, p))
        return s

    def ou(rho):
        x = rng.normal(size=size)
        for i in range(1, size[1]):
            x[:, i] = rho * x[:, i - 1] + (1 - rho**2) ** 0.5 * x[:, i]
        return x

    even = switch(0.02, 0.02)
    rare = switch(1 / 120, 1 / 30)
    switches = rng.integers(N // 4, 3 * N // 4, (size[0], 1))
    yield "switch", 2 * even - 1, even, [0.02, 0.02]
    yield "asymmetric", 2 * rare - 1, rare, [1 / 120, 1 / 30]
    yield "continuous", ou(0.965), None, None
    yield "jitter", (-1.0) ** np.arange(N) + 0.05 * ou(0), None, None
    yield "one_way", np.where(np.arange(N) < switches, -1, 1), None, None
    yield "terminal", 2 * even - 1, None, None
    yield "duplicate", np.zeros(size), None, None


def prepare(dest, development):
    cfg = json.loads((BASE / "protocol.json").read_text())
    dest.mkdir(parents=True, exist_ok=False)
    n = cfg["n_train"] + cfg["n_check_synthetic"]
    truth, obs, key = {}, {}, {}
    for seed in [cfg["dev_seed"]] if development else cfg["check_seeds"]:
        rng = np.random.default_rng(seed)
        size = (n, N)
        for kind, signal, labels, p in signals(rng, size):
            # A common, high-variance but fast nuisance mode competes with the switch.
            common = rng.normal(size=(*size, 1))
            fast = common + 0.3 * rng.normal(size=(*size, 5))
            slow = signal[..., None] + 0.23 * rng.normal(size=(*size, 3))
            geometry = np.concatenate((slow, fast), axis=2)
            raw = signal[..., None] + 0.5 * rng.normal(size=(*size, 4))
            if kind == "terminal":
                raw = rng.normal(size=raw.shape)
            contacts = (raw > 0).astype(float)
            if kind == "duplicate":
                geometry.fill(0)
                contacts.fill(0)
            for scramble in [False, True] if kind == "switch" else [False]:
                if scramble:
                    order = np.stack([rng.permutation(N) for _ in range(n)])
                    geometry = np.take_along_axis(geometry, order[..., None], axis=1)
                    contacts = np.take_along_axis(contacts, order[..., None], axis=1)
                name = f"trace{len(key):03d}"
                obs[name + "_geometry"] = geometry
                obs[name + "_contacts"] = contacts
                positive = labels is not None and not scramble
                key[name] = dict(
                    kind="shuffled" if scramble else kind,
                    seed=seed,
                    positive=positive,
                    exit_probabilities=p if positive else None,
                )
                if positive:
                    truth[name] = labels[cfg["n_train"] :].astype(np.int8)

    np.savez(dest / "observations.npz", **obs)
    np.savez(dest / "truth.npz", **truth)
    (dest / "key.json").write_text(json.dumps(key, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--dev", action="store_true")
    args = parser.parse_args()
    prepare(args.directory, args.dev)
