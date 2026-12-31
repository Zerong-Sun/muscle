"""Local nonlinear charts. Use the true log volume ratio and replay the inverse."""

import json
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np
from scipy.sparse import csr_matrix, eye
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v38"))
import frame38 as m  # noqa: E402


def logdet(fac):
    return np.log(abs(fac.U.diagonal())).sum()


class Chart:
    def __init__(self, anchor, heavy, scale, edges):
        self.base = anchor[heavy]
        self.scale = scale
        a, b, w = np.array(edges).T
        self.i, self.j = np.searchsorted(heavy, [a, b])
        self.w = w
        self.ind = np.concatenate([3 * k[:, None] + np.arange(3) for k in (self.i, self.j)], axis=1)
        self.n = self.base.size
        self.zero = self.dist(np.zeros(self.n))
        self.jt = self.jacobian(np.zeros(self.n)).T
        self.reg = 0.005 * eye(self.n, format="csc")
        self.mat = self.matrix(np.zeros(self.n))
        self.fac = splu(self.mat)
        self.ld = logdet(self.fac)

    def vectors(self, u):
        x = self.base + u.reshape(-1, 3) / self.scale
        return x[self.i] - x[self.j]

    def dist(self, u):
        return np.linalg.norm(self.vectors(u), axis=1) * self.w

    def jacobian(self, u):
        g = m.tr.unit(self.vectors(u)) * self.w[:, None]
        data = np.concatenate((g / self.scale[self.i], -g / self.scale[self.j]), axis=1)
        return csr_matrix(
            (data.ravel(), self.ind.ravel(), np.arange(len(data) + 1) * 6),
            shape=(len(data), self.n),
        )

    def rhs(self, u):
        return self.jt @ (self.dist(u) - self.zero) + 0.005 * u

    def matrix(self, u):
        return (self.jt @ self.jacobian(u) + self.reg).tocsc()

    def forward(self, u):
        return self.fac.solve(self.rhs(u)), logdet(splu(self.matrix(u))) - self.ld

    def inverse(self, z):
        goal = self.mat @ z
        v = z.copy()
        for it in range(13):
            f = self.rhs(v) - goal
            decomp = splu(self.matrix(v))
            if abs(f).max() <= 1e-12:
                return v, logdet(decomp) - self.ld, it
            if it < 12:
                v -= decomp.solve(f)
        raise ArithmeticError("no convergence")


class Operator(m.Local):
    def __init__(self, anchors, p, h, mass, bonds):
        super().__init__(anchors, p, h, mass, bonds)
        edges = m.graph_edges(self.heavy, bonds)[0]
        self.charts = [Chart(a, self.heavy, self.scale, edges) for a in anchors]

    def transform(self, x, s):
        assert s in (1, -1)
        first, last = self.charts[::s]
        a, b = self.anchors[::s]
        u = self.heavy
        q = self.q if s == 1 else self.q.T
        r = self.rot if s == 1 else self.rot.transpose(0, 2, 1)
        z, ld = first.forward(((x[u] - a[u]) * self.scale).ravel())
        v, lv, it = last.inverse(q @ z)
        y = np.empty_like(x)
        y[u] = b[u] + v.reshape(-1, 3) / self.scale
        local = m.product(r, self.local(x))
        y[self.h] = y[self.p] + m.product(m.basis(y, self.fixed).transpose(0, 2, 1), local)
        return y, ld - lv, it


def build(name):
    src = HERE.parent / "v38/results" / name
    with np.load(src / "shots.npz") as z:
        args = [z[k] for k in ("anchors", "p", "h", "mass")]
        x = z["x"]
    with np.load(HERE.parent / "v33/results" / name / "bank.npz") as z:
        op = Operator(*args, z["bonds"])
    a = np.genfromtxt(src / "shots.csv", names=True, delimiter=",")
    return op, x, a


def launch(name, root):
    start = now()
    out = root / name
    out.mkdir(parents=True, exist_ok=False)
    op, x, a = build(name)
    setup = now() - start
    begin = now()
    ys = []
    rows = []
    for i in np.flatnonzero(np.isin(a["fs"], [16, 64])):
        s = int(a["s"][i])
        rec = dict(
            i=int(i),
            fs=int(a["fs"][i]),
            s=s,
            ok=False,
            jac=0.0,
            rev_jac=0.0,
            back=0.0,
            it=0,
            rev_it=0,
        )
        y = x[i]
        if s:
            try:
                y, ld, it = op.transform(x[i], s)
                back, rev, reverse_it = op.transform(y, -s)
                err = float(abs(back - x[i]).max())
                rec.update(
                    ok=err < 1e-9,
                    jac=float(ld),
                    rev_jac=float(rev),
                    back=err,
                    it=it,
                    rev_it=reverse_it,
                )
            except (ArithmeticError, RuntimeError, ValueError) as exc:
                rec.update(failure=str(exc))
        ys.append(y if rec["ok"] else x[i])
        rows.append(rec)
    solve = now() - begin
    np.savez_compressed(out / "proposal.npz", y=ys)
    info = dict(domain=name, records=rows, setup_s=setup, solve_s=solve, total_s=now() - start)
    (out / "proposals.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
    print(name, setup, solve, sum(r["ok"] for r in rows), flush=True)


if __name__ == "__main__":
    for d in m.tr.f.DOMAINS:
        launch(d, Path(sys.argv[1]))
