"""Two-dimensional force oracle. Labels are used only in the post-freeze judge."""

from cmath import rect
from math import pi

A = 0j
CASES = ("u", "v", "w")


def roots(case):
    if case == "u":
        return (rect(2.6, 1.7),)
    if case == "v":
        return ()
    if case == "w":
        return (rect(2.6, -2.3), rect(2.6, -2.3 + pi / 3))
    raise KeyError(case)


def oracle(case):
    """Return -grad[15 log(1 + |P(z)|²)] as a complex vector."""
    factors = tuple(1 / r for r in roots(case))

    def force(z):
        p, dp = z, 1
        for inv in factors:
            term = 1 - z * inv
            p, dp = p * term, dp * term - inv * p
        return -30 * p * dp.conjugate() / (1 + abs(p) ** 2)

    return force
