"""Compare soft components across development examples."""

from project import ROOT, Geometry, align, csv, extract, np, sys


def components(folder, key):
    a = np.load(folder / "public" / f"{key}.npy")
    b = np.load(folder / "sealed" / f"{key}.npy")
    info = extract(Geometry(a))
    m = info["basis"]
    vals, u = np.linalg.eigh(m @ m.T)
    ev = (u.T @ m)[::-1]
    ev /= np.linalg.norm(ev, axis=1)[:, None]
    r = info["response"]
    ev *= np.sign(ev @ r)[:, None]

    def rep(tag, d):
        d = d[3:-3].ravel()
        z = ev @ d / np.linalg.norm(d)
        return dict(
            case=key,
            label=tag,
            rms=np.linalg.norm(d) / np.sqrt(len(a) - 6),
            **{f"mode{i + 1}": v for i, v in enumerate(z[:6])},
        )

    yield rep("target", align(b, a) - a)
    yield rep("opening", np.pad(r.reshape(-1, 3), ((3, 3), (0, 0))))
    if key == "h02":
        base = ROOT.parent / "v3/results/2026-12-29/extension/domains-selective/predictions"
        path = base / "h02_31903_hybrid_1.npz"
        with np.load(path) as data:
            for i in data["selected"]:
                yield rep(f"pool{i}", data["pool"][i] - a)
        with np.load(base / "h02_31903_hybrid_3.npz") as d:
            for i in [0, 6, 7]:
                yield rep(f"node{i + 16}", d["traces"][i, -1] / 1e4)


if __name__ == "__main__":
    pairs = [
        ("v3/domains", "h02"),
        ("v3/domains", "h04"),
        ("v2/heldout", "t10"),
        ("v1/panel", "q04"),
        ("v3/experimental", "e04"),
    ]
    rows = [r for p, k in pairs for r in components(ROOT.parent / p, k)]
    w = csv.DictWriter(sys.stdout, list(rows[0]))
    w.writeheader()
    w.writerows(rows)
