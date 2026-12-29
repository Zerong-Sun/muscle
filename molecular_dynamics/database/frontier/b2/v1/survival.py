"""Follow the *same* signed change through a single physical branch."""

import numpy as np
from common import DESIGN as D
from shortlist import changes, interior


def rg(z):
    return np.sqrt(np.sum((z - z.mean(-2, keepdims=True)) ** 2, axis=-1).mean(-1))


def group(base, z, pairs, mask):
    if (
        mask.sum() < D["min_contact_group"]
        or np.unique(pairs[:, mask]).size < D["min_distinct_sites"]
    ):
        return False
    return bool((abs(rg(z) / rg(base) - 1) <= D["max_rg_change"]).all())


def displacement(base, z):
    # Remove rigid motions using only the interior to avoid amplification by chain ends.
    e = D["exclude_end"]
    p, q = base[e:-e], z[..., e:-e, :]
    p = p - p.mean(0)
    q = q - q.mean(-2, keepdims=True)
    u, _, v = np.linalg.svd(np.swapaxes(q, -1, -2) @ p)
    u[..., :, -1] *= np.sign(np.linalg.det(u @ v))[..., None]
    delta = np.linalg.norm(q @ (u @ v) - p, axis=-1)
    return np.sqrt((delta**2).mean(-1)), delta.max(-1)


def indicators(base, z):
    """Crossing, large displacement and group gates are separate observations."""
    pairs = interior(base)
    flipped = changes(z, base, pairs, D["margin_nm"])
    rms, mx = displacement(base, z)
    return [
        dict(
            internal_rmsd_nm=float(r),
            interior_shift_nm=float(d),
            large=int(d > D["min_large_ca_nm"]),
            changed=int(mask.sum()),
            group=int(group(base, y, pairs, mask)),
        )
        for r, d, mask, y in zip(rms, mx, flipped, z, strict=True)
    ]


def contacts_string(pairs, mask):
    return " ".join(f"{i+1}-{j+1}" for i, j in pairs[:, mask].T)


def track(base, raw, placed, final, old, gaps, margin):
    pairs = interior(base)
    tail = final[-D["tail_frames"] :]
    stack = np.concatenate(([raw, placed], tail))
    row = {}
    for key, ix, m in [
        ("historical", old, 0.0),
        ("target", gaps, margin),
        ("internal", pairs, D["margin_nm"]),
    ]:
        mask = changes(stack, base, ix, m)
        raw_mask = mask[0]
        prepared = raw_mask & mask[1]
        kept = mask.all(0)
        row.update(
            {
                key + "_raw": int(raw_mask.sum()),
                key + "_prepared": int(prepared.sum()),
                key + "_kept": int(kept.sum()),
                key + "_kept_ids": contacts_string(ix, kept),
                key + "_md_only": int((~raw_mask & mask[2:].all(0)).sum()),
            }
        )
        if key == "historical":
            row["historical_prepared_ids"] = contacts_string(ix, prepared)
            row["historical_raw_ids"] = contacts_string(ix, raw_mask)
            row["historical_any_ids"] = contacts_string(ix, changes(final, base, ix).any(0))
    # The last loop entry always uses the buffered interior pairs.
    raw_pass = group(base, raw, pairs, raw_mask)
    placed_pass = raw_pass and group(base, placed, pairs, prepared)
    final_pass = placed_pass and group(base, tail, pairs, kept)
    rms, mx = displacement(base, stack)
    i, j = pairs
    r0 = np.linalg.norm(base[i] - base[j], axis=1)
    r = np.linalg.norm(tail[:, i] - tail[:, j], axis=-1)
    core = r0 < 0.77
    retention = (r[:, core] < 0.95).mean(1).min() if core.any() else 0.0
    row.update(
        raw_group=int(raw_pass),
        prepared_group=int(placed_pass),
        kept_group=int(final_pass),
        large_kept_group=int(final_pass and mx.min() > D["min_large_ca_nm"]),
        opens=int((kept & (r0 < 0.8)).sum()),
        closes=int((kept & (r0 >= 0.8)).sum()),
        both=int(final_pass and (r0[kept] < 0.8).any() and (r0[kept] >= 0.8).any()),
        min_core_fraction=float(retention),
        min_tail_rmsd_nm=float(rms[2:].min()),
        min_tail_shift_nm=float(mx[2:].min()),
        # An extra descriptive distance screen, not a B3 nomination.
        distant=int(final_pass and rms[2:].min() >= 0.15 and kept.sum() >= 3 and retention >= 0.70),
    )
    row["loss"] = (
        ""
        if final_pass
        else ("md" if placed_pass else "preparation" if raw_pass else "no_raw_group")
    )
    return row
