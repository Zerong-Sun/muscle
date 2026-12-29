"""Backward equations and independent quadrature for 1D overdamped diffusion."""

import numpy as np

LEFT, A, B, RIGHT = -1.5, -0.75, 0.75, 1.5


def _potential(name, x):
    if name == "flat":
        return np.zeros_like(x)
    if name == "double":
        return 2 * (x * x - 1) ** 2
    if name == "triple":
        return 1.25 * (1 - np.cos(2 * np.pi * x)) + 0.4 * x
    raise ValueError(f"unknown potential {name!r}")


def generator(name, n):
    """Return nodes, potential, reflecting generator and initial law for D=1."""
    if not isinstance(n, (int, np.integer)) or n <= 0 or n % 4:
        raise ValueError("n must be a positive multiple of four")
    x = np.linspace(LEFT, RIGHT, n + 1)
    a, b = n // 4, 3 * n // 4
    x[a], x[b] = A, B
    dx = (RIGHT - LEFT) / n
    v = _potential(name, x)
    # Reflecting endpoints carry half the volume of an interior cell.
    half_jump = np.diff(v) / 2
    L = (np.diag(np.exp(-half_jump), 1) + np.diag(np.exp(half_jump), -1)) / dx**2
    L[[0, -1]] *= 2
    np.fill_diagonal(L, -L.sum(axis=1))

    mu = np.zeros_like(x)
    mu[: a + 1] = np.exp(-v[: a + 1])
    mu[[0, a]] *= 0.5
    mu /= mu.sum()
    return x, v, L, mu


def grid(name, n):
    """Solve the two Dirichlet problems and append q and m to the generator data."""
    x, v, L, mu = generator(name, n)
    a, b = n // 4, 3 * n // 4
    # Crossing A stops the committor but does not stop the clock to B.
    q = np.zeros_like(x)
    q[b:] = 1
    inside = slice(a + 1, b)
    q[inside] = np.linalg.solve(-L[inside, inside], L[inside, b])
    m = np.zeros_like(x)
    m[:b] = np.linalg.solve(-L[:b, :b], np.ones(b))
    return x, v, L, mu, q, m


def continuum(name, x):
    """Integrate the continuous equations independently of the mesh and its weights."""
    x = np.asarray(x, dtype=float)
    if not np.all(np.isfinite(x) & (x >= LEFT) & (x <= RIGHT)):
        raise ValueError("coordinates outside the reflecting interval")
    nodes, weights = np.polynomial.legendre.leggauss(80)

    def integrate(f, lo, hi):
        mid = np.asarray((lo + hi) / 2)
        half = np.asarray((hi - lo) / 2)
        y = mid[..., None] + half[..., None] * nodes
        return half * np.sum(weights * f(y), axis=-1)

    def scale(y):
        return np.exp(_potential(name, y))

    def mass(y):
        return integrate(lambda z: np.exp(-_potential(name, z)), LEFT, y)

    def slope(y):
        return scale(y) * mass(y)

    q = integrate(scale, A, np.clip(x, A, B)) / integrate(scale, A, B)
    m = integrate(slope, np.minimum(x, B), B)
    # Exchange x and y in the mean over starting points x <= A. For y >= A
    # the entire initial mass contributes. For y < A only mass through y does.
    mu_m = integrate(lambda y: slope(y) * mass(y), LEFT, A) / mass(A) + integrate(slope, A, B)
    return q, m, float(mu_m)


def grid_diagnostics():
    """Separate continuum discretization error from algebraic solve residuals."""
    for name in ("flat", "double", "triple"):
        for n in (24, 48, 96, 192):
            x, _, L, mu, q, m = grid(name, n)
            q_ref, m_ref, mean_ref = continuum(name, x)
            mean = float(mu @ m)
            a, b = x <= A, x >= B
            boundary = np.concatenate((q[a], q[b] - 1, m[b]))
            yield dict(
                system=name,
                n=n,
                dx=(RIGHT - LEFT) / n,
                q_max_abs=float(np.max(np.abs(q - q_ref))),
                m_max_abs=float(np.max(np.abs(m - m_ref))),
                mu_m=mean,
                mu_m_ref=mean_ref,
                mu_m_rel_abs=abs(mean / mean_ref - 1),
                q_residual=float(np.max(np.abs((L @ q)[~(a | b)]))),
                m_residual=float(np.max(np.abs((L @ m + 1)[~b]))),
                boundary_residual=float(np.max(np.abs(boundary))),
            )
