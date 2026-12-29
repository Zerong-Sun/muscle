"""Form connected components before assigning any samples to train or test."""

from datetime import date
from hashlib import sha256
from itertools import combinations

import numpy as np

from .prepare import HERE, rows

CUTOFF = date(2002, 12, 31)
INPUT = HERE / "inputs"


def identity(a, b):
    """Gapless alignments spanning at least four fifths of the shorter chain."""
    minimum = (4 * min(len(a), len(b)) + 4) // 5
    best = (0, 0)
    for offset in range(minimum - len(b), len(a) - minimum + 1):
        x, y = a[max(0, offset) :], b[max(0, -offset) :]
        n = min(len(x), len(y))
        best = max(best, (sum(i == j for i, j in zip(x[:n], y[:n], strict=True)) / n, n))
    return best


def reasons(a, b, tm, seq):
    tests = {
        "parent": a["parent"] == b["parent"],
        "protein": bool(set(a["uniprot"].split("|")) & set(b["uniprot"].split("|"))),
        "sequence": a["sequence"] == b["sequence"],
        "fragment": a["sequence"] in b["sequence"] or b["sequence"] in a["sequence"],
        "family": a["family"] == b["family"],
        "identity": seq >= 0.30,
        "structure": tm >= 0.50,
    }
    return "|".join(k for k, v in tests.items() if v)


def components(names, edges):
    labels = {d: d for d in names}
    for x, y in edges:
        i, j = labels[x], labels[y]
        if i != j:
            labels = {d: min(i, j) if v in (i, j) else v for d, v in labels.items()}
    return labels


def split(panel, labels):
    if set(panel) != set(labels):
        raise ValueError("incomplete components")
    roles = {}
    for d, row in panel.items():
        if (
            not row["uniprot"]
            or not row["family"]
            or not row["topology"]
            or not row["parent"]
            or not row["family"].startswith(row["topology"] + ".")
        ):
            raise ValueError("unknown classification")
        actual = "train" if date.fromisoformat(row["first_release"]) <= CUTOFF else "test"
        if actual != row["role"]:
            raise ValueError("post-cutoff template or inconsistent role")
        if roles.setdefault(labels[d], actual) != actual:
            raise ValueError("connected component leakage")
    return {d for d in panel if roles[labels[d]] == "train"}


def graph(panel, align):
    if list(combinations(sorted(panel), 2)) != [(r["a"], r["b"]) for r in align]:
        raise ValueError("missing or duplicate structural alignment")
    all_pairs, edges = [], []
    for r in align:
        a, b = r["a"], r["b"]
        x, y = panel[a], panel[b]
        scores = [float(r["tm_a"]), float(r["tm_b"])]
        if not all(0 < s <= 1 for s in scores):
            raise ValueError("invalid TM score")
        if (
            r["alignment_a"].replace("-", "") != x["sequence"]
            or r["alignment_b"].replace("-", "") != y["sequence"]
            or len(r["alignment_a"]) != len(r["alignment_b"])
        ):
            raise ValueError("sequence and alignment disagree")
        tm = max(scores)
        seq, n = identity(x["sequence"], y["sequence"])
        links = reasons(x, y, tm, seq)
        if links:
            edges.append((a, b))
        all_pairs.append(
            dict(
                a=a,
                b=b,
                identity=seq,
                overlap_residues=n,
                tm_a=scores[0],
                tm_b=scores[1],
                tm_max=tm,
                alignment_length=int(r["aligned"]),
                reasons=links,
            )
        )
    labels = components(panel, edges)
    train = split(panel, labels)
    for p in all_pairs:
        a, b = p["a"], p["b"]
        p.update(
            component_a=labels[a], component_b=labels[b], cross_split=(a in train) != (b in train)
        )
    return train, labels, all_pairs


def validate_simulations(sim, train, domains):
    keys = set()
    for r in sim:
        d = r["domain"]
        if d not in domains:
            raise ValueError("unknown simulation parent")
        temp, seed = int(r["temperature_K"]), int(r["seed"])
        expected = (
            "fit" if d in train and seed == 21901 else "velocity" if d in train else "external"
        )
        i = seed - (21900 if d in train else 31900)
        if (
            r["role"] != expected
            or r["key"] != f"{d}_{temp}_{i}"
            or r["key"] in keys
            or (r["protocol"], r["unit"], float(r["saved_ps"]), int(r["frames"]))
            != ("ff14SB/OBC2", "nm", 0.2, 50)
        ):
            raise ValueError("trajectory, protocol, temperature or seed leakage")
        keys.add(r["key"])
    expected_keys = {
        f"{d}_{k}_{i}"
        for d in domains
        for k in ((320,) if d in train else (320, 348))
        for i in (1, 2)
    }
    if keys != expected_keys:
        raise ValueError("incomplete run ledger")


def audit():
    panel = {}
    ids = {r["domain"]: r["uniprot"] for r in rows(INPUT / "accessions.csv")}
    for r in rows(INPUT / "panel.csv"):
        d = r["domain"]
        if d in panel or sha256(r["sequence"].encode()).hexdigest() != r["sequence_sha256"]:
            raise ValueError("duplicate domain or incorrect sequence")
        panel[d] = dict(r, uniprot=ids[d])
    align = rows(INPUT / "alignment.csv")
    train, labels, overlap = graph(panel, align)
    train_families = {panel[d]["family"] for d in train}
    seen = {panel[d]["topology"] for d in train}
    if len(train) != 5 or len(panel) != 9:
        raise ValueError("unexpected data size")
    index = []
    for d, row in panel.items():
        axis = "velocity" if d in train else "family" if row["topology"] in seen else "topology"
        if d not in train and row["family"] in train_families:
            raise ValueError("family leakage")
        candidates = [
            (p["tm_max"], p["b"] if p["a"] == d else p["a"])
            for p in overlap
            if d in (p["a"], p["b"]) and p["cross_split"]
        ]
        score, neighbor = (1.0, d) if d in train else max(candidates)
        index.append(
            dict(
                domain=d,
                component=labels[d],
                role=row["role"],
                axis=axis,
                nearest=neighbor,
                tm_max=score,
                topology=row["topology"],
                family=row["family"],
                first_release=row["first_release"],
                after_cutoff=d not in train,
            )
        )
    sim = rows(INPUT / "simulations.csv")
    validate_simulations(sim, train, panel)
    return train, index, overlap, sim, align


def load_features(train, sim):
    allowed = {r["key"]: r["domain"] for r in sim if r["role"] == "fit"}
    if set(allowed.values()) != train or len(allowed) != len(train):
        raise ValueError("unauthorized training root")
    n = {r["domain"]: len(r["sequence"]) for r in rows(INPUT / "panel.csv")}

    def arrays(file, expected):
        with np.load(INPUT / file, allow_pickle=False) as f:
            if sorted(f.files) != sorted(expected):
                raise ValueError("unexpected training membership")
            data = {k: f[k].astype(float) for k in sorted(expected)}
            if any(x.shape != expected[k] or not np.isfinite(x).all() for k, x in data.items()):
                raise ValueError("invalid data shape")
            return data

    fit = arrays("fit.npz", {k: (50, n[d], 3) for k, d in allowed.items()})
    return (
        arrays("starts.npz", {d: (m, 3) for d, m in n.items()}),
        arrays("esm.npz", {d: (m, 320) for d, m in n.items()}),
        {allowed[k]: x for k, x in fit.items()},
    )
