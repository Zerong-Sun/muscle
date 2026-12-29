"""Freeze site nominations on replicas 0 and 1 before reading held coordinates."""

import argparse
import csv
import sys
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from panels import check, exp, features, modes, read, run  # noqa:E402


def candidates(data):
    lines = [
        s
        for s in data["pdbProteinAtoms"][()].decode().splitlines()
        if s.startswith(("ATOM", "HETATM"))
    ]
    rows = {}
    for k, s in enumerate(lines):
        rows.setdefault(int(s[22:26]), {})[s[12:16].strip()] = k
    residue = list(rows)
    blocks = list(rows.values())
    check(len(blocks) == int(data.attrs["numResidues"]), "residue count")
    for j in range(3, len(blocks) - 3):
        b = blocks[j]
        aa = lines[b["CA"]][17:21].strip()
        gamma = next((a for a in ("CG", "OG", "SG", "OG1", "CG1") if a in b), None)
        if gamma is None or aa == "PRO":
            continue
        ref = [blocks[j + o]["CA"] for o in (-2, -1, 1, 2)]
        ref.extend([blocks[j - 1]["O"], b["O"], blocks[j + 1]["N"]])
        yield dict(
            site=f"{aa}{residue[j]}",
            ordinal=j + 1,
            gamma=gamma,
            atoms=[b[a] for a in ("N", "CA", "CB", gamma)],
            ref=ref,
        )


def descriptor(x, s):
    n, ca, cb, g = [x[..., k, :] for k in s["atoms"]]
    axis = cb - ca
    axis = axis / np.linalg.norm(axis, axis=-1, keepdims=True)

    def perp(d):
        v = d - axis * np.sum(axis * d, axis=-1, keepdims=True)
        return v / np.linalg.norm(v, axis=-1, keepdims=True)

    v, w = perp(n - ca), perp(g - cb)
    sin = (np.cross(axis, v) * w).sum(-1)
    cos = (v * w).sum(-1)
    distances = np.linalg.norm(x[..., s["ref"], :] - g[..., None, :], axis=-1) / 10
    return np.concatenate([sin[..., None], cos[..., None], distances], axis=-1)


def rank(x):
    check(x.shape == (2, 400, 9), "only training coordinates permitted")
    z = x[:, :, :2]
    q = modes.project(z, modes.fit(z, "tica", 4, 12, 0.001))
    rho = [modes.autocorrelation(row, 4) for row in q]
    frac = min((q <= -0.60).mean(), (q >= 0.60).mean())
    returned = [any(r["revisit"] for r in exp.visits.label(row, 0.6, 0.1, 3, 1)[1]) for row in q]
    if None in rho or not all(returned) or not frac:
        return None
    return float(min(rho) * np.sqrt(frac))


def batch(roots, dest, test):
    t = exp.clock()
    p = read(HERE / "plan.json")
    manifest = {r["domain"]: r for r in features.manifest()}
    with (HERE.parents[2] / "d1/v2/transfer/external.csv").open() as f:
        manifest.update({r["domain"]: r for r in csv.DictReader(f)})
    lock = dest / "nominations.json"
    file = dest / ("held.npz" if test else "train.npz")
    if test:
        check(run.digest(lock) == (dest / "lock.txt").read_text().strip(), "nominations")
        frozen = read(lock)
        check(
            frozen["plan"] == run.digest(HERE / "plan.json")
            and frozen["code"] == run.digest(Path(__file__)),
            "freeze",
        )
    else:
        dest.mkdir(parents=True, exist_ok=False)
    check(not file.exists(), file)
    all_rows, chosen, values, ledger = [], [], {}, []
    for domain in p["domains"]:
        start = exp.clock()
        src = next(root / (domain + ".h5") for root in roots if (root / (domain + ".h5")).exists())
        check(features.checksum(src) == manifest[domain]["sha256"], domain)
        with h5py.File(src) as h:
            data = h[domain]
            for temp in p["temperatures_K"]:
                case = f"{domain}_{temp}K"
                idx = p["held_out" if test else "fit"]
                frames = np.stack([data[f"{temp}/{r}/coords"][:400] for r in idx]).astype(float)
                check(frames.shape[1] == 400 and np.isfinite(frames).all(), case)
                if test:
                    for s in frozen["sites"]:
                        if s["case"] == case:
                            values[s["name"]] = descriptor(frames, s)
                    continue
                ranked = []
                for s in candidates(data):
                    name = case + "_" + s["site"]
                    x = descriptor(frames, s)
                    score = rank(x)
                    item = dict(name=name, case=case, score=score, **s)
                    all_rows.append(dict(name=name, score=score))
                    if score is not None:
                        ranked.append((score, name, item, x))
                for _, name, item, x in sorted(ranked, key=lambda a: (-a[0], a[1]))[:2]:
                    chosen.append(item)
                    values[name] = x
        ledger.append(dict(domain=domain, sha256=manifest[domain]["sha256"], **exp.duration(start)))
    np.savez_compressed(file, **values)
    report = dict(
        plan=run.digest(HERE / "plan.json"),
        code=run.digest(Path(__file__)),
        sha256=run.digest(file),
        inputs=ledger,
        gpu_hours=0,
        **exp.duration(t),
    )
    if test:
        check(set(values) == {s["name"] for s in frozen["sites"]}, "site set")
        run.write_json(dest / "held.json", dict(**report, nominations=run.digest(lock)))
    else:
        run.write_csv(dest / "screen.csv", all_rows)
        run.write_json(lock, dict(**report, sites=chosen, screen=run.digest(dest / "screen.csv")))
        (dest / "lock.txt").write_text(run.digest(lock) + "\n")
    print(file, len(values))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("output", type=Path)
    p.add_argument("roots", type=Path, nargs="+")
    p.add_argument("--test", action="store_true")
    args = p.parse_args()
    batch(args.roots, args.output, args.test)
