"""Frame-level V14 checks. Position arrays must use the public 799-atom order in nm."""

from pathlib import Path

import coordinates as c
import numpy as np

HA = np.array([[g[k] for k in ("N", "CA", "C", "HA")] for g in c.RES if "CB" in g])
STAGES = ["minimized", "settled", "observed", "observed", "observed", "observed"]
THRESHOLDS = dict(peptide=(0.115, 0.155), bond=(0.095, 0.190), clash=0.18)


def clocks(frame):
    if frame < 1:
        return ""
    return (frame - 1) * 0.25


def xyz(out, path, node, repeat=-1, frame=-1, stage="raw"):
    """Load one CSV row's observation without topology transformations or wrapping."""
    if not (0 <= path < 8 and 0 <= node < 5):
        raise ValueError("expected path 0..7 and node 0..4")
    if repeat == -1 and frame == -1:
        if stage not in ("raw", "seed", "condition") or (
            stage == "condition" and node not in (0, 4)
        ):
            raise ValueError("raw, seed or endpoint condition required")
        with np.load(Path(out) / "bridges.npz", allow_pickle=False) as z:
            return (
                z["conditions"][path, node // 4] if stage == "condition" else z[stage][path, node]
            )
    if repeat not in (0, 1) or not 0 <= frame < 6:
        raise ValueError("expected MD indices repeat 0..1 and frame 0..5")
    with np.load(Path(out) / f"path{path}.npz", allow_pickle=False) as z:
        return z["xyz"][node, repeat, frame]


def get(out, row):
    return xyz(
        out, *(int(row[key]) for key in ("path", "node", "repeat", "frame")), stage=row["stage"]
    )


def lengths(x, pairs):
    i, j = pairs.T
    return c.norm(x[i] - x[j])


def omega(x):
    """Absolute peptide dihedral. Zero denotes cis and 180 denotes trans."""
    axis = c.unit(x[c.N[1:]] - x[c.C[:-1]])
    n = c.unit(np.cross(axis, x[c.CA[:-1]] - x[c.C[:-1]]))
    m = c.unit(np.cross(axis, x[c.CA[1:]] - x[c.N[1:]]))
    return np.degrees(np.arccos(np.clip(np.sum(n * m, axis=-1), -1, 1)))


def inspect(x):
    if x.shape != (799, 3) or not np.isfinite(x).all():
        raise ValueError("invalid raw coordinate")
    x = x.astype(float)
    d = lengths(x, c.PEPTIDE)
    b = lengths(x, c.HBOND)
    ca = c.volume(x) * c.HAND
    extra = c.volume(x, c.EXTRA) * np.sign(c.volume(c.REF, c.EXTRA))
    i, j = c.neighborhood(x, 0.22)
    near = c.HEAVY[i] & c.HEAVY[j]
    sep = c.norm(x[i[near]] - x[j[near]])
    ha = -c.volume(x, HA) * c.HAND
    omega_deg = omega(x)
    bad_pep = (d < THRESHOLDS["peptide"][0]) | (d > THRESHOLDS["peptide"][1])
    bad_bond = (b < THRESHOLDS["bond"][0]) | (b > THRESHOLDS["bond"][1])
    clashes = sep < THRESHOLDS["clash"]
    reasons = []
    for key, bad in (
        ("peptide", bad_pep),
        ("heavy_bond", bad_bond),
        ("hand", ca <= 0),
        ("clash", clashes),
    ):
        if bad.any():
            reasons.append(key)
    return dict(
        geometry_ok=int(not reasons),
        ha_flips=int(np.sum(ha <= 0)),
        ha_cb_same_side=int(np.sum(ha * ca <= 0)),
        ca_flips=int(sum(ca <= 0)),
        peptide_min_nm=d.min(),
        peptide_max_nm=d.max(),
        clashes=int(sum(clashes)),
        all_heavy_min_nm=b.min(),
        all_heavy_max_nm=b.max(),
        bad_peptides=int(sum(bad_pep)),
        bad_bonds=int(sum(bad_bond)),
        near_022=len(sep),
        min_signed_nm3=ca.min(),
        thr_cb_flips=int(sum(extra <= 0)),
        omega_nonplanar=int(sum(np.minimum(omega_deg, 180 - omega_deg) > 30)),
        omega_cis=int(sum(omega_deg < 90)),
        reasons="|".join(reasons),
    )
