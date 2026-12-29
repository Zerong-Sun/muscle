"""B3 reduced dynamics and geometry. No data files or evaluation imports."""

import ctypes as ct

import numpy as np

STEPS = 160
STRIDE = 32
WIDTH = 0.10
MIN_A = 0.15
VEC = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")


def load_kernel(path):
    lib = ct.CDLL(str(path))
    lib.advance.argtypes = [ct.c_int, VEC, VEC, VEC, VEC, ct.c_int, ct.c_int, VEC]
    lib.advance.restype = None
    lib.potential.argtypes = [ct.c_int, VEC, VEC, VEC]
    lib.potential.restype = ct.c_double
    return lib


def propagate(lib, a, x, v, noise, stride=STRIDE):
    x, v = x.copy(), v.copy()
    if (
        not len(noise)
        or stride <= 0
        or len(noise) % stride
        or a.shape != (len(a), 3)
        or x.shape != a.shape
        or v.shape != a.shape
        or noise.shape != (len(noise), *a.shape)
    ):
        raise ValueError("bad phase point or step count")
    frames = np.empty((len(noise) // stride, *x.shape))
    lib.advance(len(a), a, x, v, noise, len(noise), stride, frames)
    if not (np.isfinite(frames).all() and np.isfinite(v).all()):
        raise FloatingPointError("divergent trajectory")
    return frames, v


def align(x, reference):
    """Kabsch fit on internal sites with no reflections."""
    xc = x - x[..., 3:-3, :].mean(axis=-2, keepdims=True)
    rc = reference[3:-3] - reference[3:-3].mean(axis=0)
    u, _, vt = np.linalg.svd(xc[..., 3:-3, :].swapaxes(-2, -1) @ rc)
    u[..., :, -1] *= np.linalg.det(u @ vt)[..., None]
    return xc @ (u @ vt) + reference[3:-3].mean(axis=0)


def rms(x, ref):
    dx = (align(x, ref) - ref)[..., 3:-3, :]
    return np.sqrt(np.sum(dx**2, axis=-1).mean(axis=-1))


def norm(x):
    return np.sqrt(np.sum(x * x, axis=-1))


def distances(x, pairs):
    i, j = pairs
    return norm(x[..., i, :] - x[..., j, :])


def normals(a):
    """A-only anisotropic network, six lowest nonzero modes."""
    i, j = np.triu_indices(len(a), 1)
    keep = norm(a[i] - a[j]) < 1.25
    i, j = i[keep], j[keep]
    unit = a[i] - a[j]
    unit /= norm(unit)[:, None]
    block = unit[:, :, None] * unit[:, None, :]
    h = np.zeros((len(a), 3, len(a), 3))
    h[i, :, j, :] = h[j, :, i, :] = -block
    k = np.arange(len(a))
    h[k, :, k, :] = -h.sum(axis=2)
    vals, vecs = np.linalg.eigh(h.reshape(a.size, a.size))
    modes = vecs[:, vals > 1e-7][:, :6].T.reshape(6, *a.shape)
    flat = modes.reshape(6, -1)
    modes *= np.sign(flat[np.arange(6), abs(flat).argmax(axis=1)])[:, None, None]
    return modes


class Geometry:
    def __init__(self, a):
        if (
            len(a) < 16
            or a.shape != (len(a), 3)
            or not np.isfinite(a).all()
            or not np.all((norm(np.diff(a, axis=0)) >= 0.27) & (norm(np.diff(a, axis=0)) <= 0.46))
        ):
            raise ValueError("require continuous A in nm")
        self.a = a
        self.long = np.triu_indices(len(a), 2)
        self.core = np.array(np.triu_indices(len(a) - 6, 4)) + 3
        self.d0 = distances(a, self.core)
        self.native = self.d0 <= 0.77
        if not self.native.any():
            raise ValueError("no internal contacts")
        self.modes = normals(a)
        self.parts = np.array_split(np.arange(3, len(a) - 3), 6)
        self.links = np.triu_indices(6, 1)
        self.pose0 = self.pose(a)

    def pose(self, x):
        centers = np.stack([x[..., p, :].mean(axis=-2) for p in self.parts], axis=-2)
        return distances(centers, self.links)

    def features(self, x):
        d = distances(x, self.core)
        change = (self.native & (d >= 0.83)) | ((self.d0 >= 0.83) & (d <= 0.77))
        retained = (d[..., self.native] <= 0.95).mean(axis=-1)
        bonds = norm(np.diff(x, axis=-2))
        legal = (
            (bonds.min(axis=-1) >= 0.27)
            & (bonds.max(axis=-1) <= 0.46)
            & (distances(x, self.long).min(axis=-1) > 0.25)
        )
        return legal, retained, change.sum(axis=-1), rms(x, self.a)

    def progress(self, x):
        legal, retained, changed, radius = self.features(x)
        pose = self.pose(x) - self.pose0
        modes = self.modes.reshape(6, -1) @ (align(x, self.a) - self.a).ravel()
        return (
            bool(legal and retained >= 0.70),
            float(radius),
            int(changed),
            float(norm(pose)),
            float(norm(modes)),
            modes,
        )

    def gate(self, tail, center):
        legal, retained, changed, radius = self.features(tail)
        if not legal.all():
            return "geometry"
        if retained.min() < 0.70:
            return "loss"
        if np.any(norm(np.diff(tail[:, 3:-3], axis=0)).max(axis=1) < 1e-6):
            return "repeat"
        if radius.min() < MIN_A:
            return "near_A"
        if changed.min() < 3:
            return "contacts"
        if rms(tail, center).max() > WIDTH:
            return "drift"
        return "pass"
