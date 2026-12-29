"""Functions appended to the pinned model module in an isolated staging directory."""

import numpy as np


def departure(g, x):
    """Three consecutive observations must implicate the same internal sites or blocks."""
    y = align(x, g.a)[:, 3:-3] - g.a[3:-3]  # noqa: F821
    shift = np.cumsum(np.pad(y, ((0, 0), (1, 0), (0, 0))), axis=1)
    mean4 = (shift[:, 4:] - shift[:, :-4]) / 4
    local = np.linalg.norm(mean4, axis=-1).min(0).max()
    inter = np.abs(g.pose(x) - g.pose0).min(0).max()
    return local >= 0.13 or inter >= 0.13
