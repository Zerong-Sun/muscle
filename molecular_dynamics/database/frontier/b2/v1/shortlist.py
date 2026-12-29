"""A-only selector, plus a separately costed historical replay."""

from time import perf_counter

from common import DESIGN

# isort: split
import moment
import numpy as np


def changes(z, base, pairs, margin=0.0):
    i, j = pairs
    d = np.linalg.norm(z[..., i, :] - z[..., j, :], axis=-1)
    d0 = np.linalg.norm(base[i] - base[j], axis=-1)
    c = DESIGN["contact_nm"]
    return ((d0 < c - margin) & (d >= c + margin)) | ((d0 >= c + margin) & (d < c - margin))


def interior(base):
    end = DESIGN["exclude_end"]
    return np.array(np.triu_indices(len(base) - 2 * end, DESIGN["separation"])) + end


def gaps_from_local(z, base, local):
    pairs = interior(base)
    mask = ~changes(z[local], base, pairs).any(0)
    return pairs[:, mask]


def representatives(z, r, bad, valid, initial=None):
    if valid.sum() < 8:
        raise ValueError("Cannot relax geometry gates to fill the quota")
    if initial is None:
        initial = np.flatnonzero(valid)[:8].tolist()
    return moment.exchange(z, r, bad, (~valid).astype(float), initial, penalty=1.5, hard=True)[0]


def choose(rep, change, valid, nrep, nexp):
    ids = rep[:nrep].copy()
    free = valid.copy()
    free[ids] = False
    covered = change[ids].any(0)
    for _ in range(nexp):
        if not free.any():
            raise ValueError("No eligible slot")
        gain = (change & ~covered).sum(1)
        i = int(np.argmax(np.where(free, gain, -1)))
        ids.append(i)
        free[i] = False
        covered |= change[i]
    return ids


def policies(rep, change, valid):
    selected, costs = [], {}
    for policy, (r, e) in DESIGN["policies"].items():
        start = perf_counter()
        ids = choose(rep, change, valid, r, e)
        costs[policy] = perf_counter() - start
        assert len(set(ids)) == r + e and valid[ids].all()
        for rank, i in enumerate(ids, 1):
            selected.append(
                dict(
                    policy=policy,
                    id=i,
                    rank=rank,
                    role="R" if rank <= r else "E",
                    steps=DESIGN["steps_total"] // (r + e),
                )
            )
    return selected, costs
