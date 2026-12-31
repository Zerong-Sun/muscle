"""Build integer feature counts with fixed column divisors from archived C-alpha data."""

import csv
import json
import sys
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "v30"))
import field30 as ref  # noqa: E402

DOMAINS = ref.DOMAINS
LAYERS = ("states", "regions", "pairs")
PRIMARY = "combined"
MAIN = "regions"


class Features:
    def __init__(self, domain):
        self.domain = domain
        a, ca, local = ref.geometry(domain)
        self.a = a[ca].astype(float)
        self.ca = ca
        self.local = local
        n = len(ca)
        i, j = np.triu_indices(n, 4)
        keep = ~np.isin(i, local) & ~np.isin(j, local)
        self.pairs = np.column_stack([i[keep], j[keep]])
        original = ref.distances(self.a, self.pairs) < 0.8
        self.native = original
        self.blocks = np.zeros(n, dtype=int)
        for k, b in enumerate(np.array_split(np.arange(n), 4)):
            self.blocks[b] = k + 1
        ids = self.blocks[self.pairs] @ np.array([10, 1])
        self.groups = {
            f"B{v//10}-{v%10}": np.flatnonzero((ids == v) & original)
            for v in sorted(set(ids[original]))
        }
        assert sum(map(len, self.groups.values())) == original.sum()
        self.divisor = np.array(
            [1, 1, 1] + [len(p) for p in self.groups.values()] + [1] * len(self.pairs),
            dtype=np.int64,
        )
        self.names = [
            "closed",
            "middle",
            "open",
            *self.groups,
            *(f"C{i+1}-{j+1}" for i, j in self.pairs),
        ]
        self.cut = dict(zip(LAYERS, [3, 3 + len(self.groups), len(self.names)], strict=True))

    def counts(self, x):
        assert x.ndim == 3 and x.shape[1:] == self.a.shape and np.isfinite(x).all()
        values = ref.label(ref.distances(x, self.local))
        state = (values[:, None] == np.array([-1, 0, 1])).astype(np.int64)
        contacts = (ref.distances(x, self.pairs) < 0.8).astype(np.int64)
        region = np.column_stack([contacts[:, ids].sum(1) for ids in self.groups.values()])
        return np.column_stack([state, region, contacts])

    def references(self, first, end):
        file = ref.INTERNAL / "data" / (self.domain + ".npz")
        with zipfile.ZipFile(file) as z, z.open("refs.npy") as stream:
            assert np.lib.format.read_magic(stream) == (1, 0)
            dim, order, dtype = np.lib.format.read_array_header_1_0(stream)
            assert dim == (5, 400, len(self.ca), 3) and not order and dtype.kind == "f"
            step = 400 * len(self.ca) * 3 * dtype.itemsize
            stream.read(step * first)
            data = stream.read(step * (end - first))
        frames = np.frombuffer(data, dtype=dtype).astype(float).reshape(-1, len(self.ca), 3)
        return self.counts(frames).reshape(end - first, 400, -1).sum(1)

    def trajectories(self, arm):
        if arm == "v35":
            path = ROOT / "v35/checks/results/deep.npz"
            assert self.domain == "1ha8A00"
            n = 8
        else:
            path = ROOT / "v31/results" / self.domain / (arm + ".npz")
            n = 16
        with np.load(path) as z:
            paths = z["paths"]
            assert paths.shape == (n, 6, len(self.ca), 3)
            np.testing.assert_allclose(paths[:, -1], z["ends"][:, self.ca], atol=1.0e-10, rtol=0.0)
            x = paths[:, 1:].reshape(n * 5, len(self.ca), 3)
            ids = z["ids"]
        names = [f"{arm}/{i}/{v}/{step}" for i in ids for v in (1, 2) for step in range(1, 6)]
        return self.counts(x), names

    def retained(self, v):
        d = ROOT / v / "results" / self.domain
        with (d / "shots.csv").open() as f:
            shots = list(csv.DictReader(f))
        names = []
        with np.load(d / "states.npz") as z:
            np.testing.assert_array_equal(z["ca"], self.ca)
            x = z["retained"]
            end = z["ends"]
            start = z["starts"]
            ids = z["ids"].tolist()
            assert len(shots) == len(x) == 16
            for i, row in enumerate(shots):
                idx = ids.index(int(row["id"]))
                accepted = int(row["accept"])
                np.testing.assert_array_equal(x[i], end[i] if accepted else start[idx])
                names.append(f"{v}/{row['id']}/{row['arm']}/{accepted}")
        return self.counts(x[:, self.ca]), names

    def pools(self):
        direct = self.trajectories("direct")
        deep = self.trajectories("deep")

        def join(*items):
            values, names = zip(*items, strict=True)
            return np.vstack(values), sum(names, [])

        combined = join(direct, deep)
        expanded = join(combined, self.retained("v30"), self.retained("v36"))
        result = dict(direct=direct, deep=deep, combined=combined, expanded=expanded)
        if self.domain == "1ha8A00":
            result["plus35"] = join(expanded, self.trajectories("v35"))
        for values, names in result.values():
            assert len(values) == len(set(names))
        return result

    def metadata(self):
        return dict(
            labels=self.names,
            divisors=self.divisor.tolist(),
            local=(self.local + 1).tolist(),
            blocks=self.blocks.tolist(),
            group_members={k: (self.pairs[p] + 1).tolist() for k, p in self.groups.items()},
            cut=self.cut,
        )


def write(path, record):
    with path.open("x") as f:
        json.dump(record, f, indent=1, allow_nan=False)
        f.write("\n")


def read(path):
    return json.loads(path.read_text())


def table(path, rows):
    with path.open("x") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def digests(path):
    for line in path.read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        assert ref.sha(HERE / name) == expected, name
