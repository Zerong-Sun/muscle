"""Rebuild nine-domain graph and screen all exposed B3 starts for structural neighbors."""

import sys
from itertools import combinations

import numpy as np
import tmtools
from records import ROOT, read, save, sha

sys.path[:0] = [str(ROOT.parents[2]), str(ROOT / "b3/v4")]
from stage import PANELS  # noqa: E402

from molecular_dynamics.database.frontier.a4.v1 import groups  # noqa: E402

assert tmtools.__version__ == "0.3.0"
_, index, overlap, _, _ = groups.audit()
save("a4_domains", index)
save("a4_overlap", overlap)
domains = {r["domain"]: r for r in index}
rows, coords = {}, {}
for panel, path in PANELS.items():
    for r in read(path / "cases.csv"):
        case = r["case"]
        kind = r.get("kind", r.get("label", r.get("expected")))
        d = r.get("domain")
        family = domains[d]["family"] if d else r.get("family", "unknown")
        if d and "a_rep" in r:
            source = "long" if kind == "positive" else "short"
            start = f"{d}/{source}/{r['K']}/{r['a_rep']}/{r['a_frame']}"
            target = f"{d}/{source}/{r['K']}/{r['b_rep']}/{r['b_frame']}"
        elif d:
            start, target = d + "/" + r["a"], d + "/" + r["b"]
        elif "pdb" in r:
            start, target = r["pdb"] + r["start"], r["pdb"] + r["target"]
        else:
            start, target = r["A"], r["B"]
        a = path / "public" / (case + ".npy")
        b = path / "sealed" / (case + ".npy")
        coords[case] = np.ascontiguousarray(np.load(a) * 10, dtype=float)
        rows[case] = dict(
            case=case,
            panel=panel,
            kind=kind,
            source=str((path / "cases.csv").relative_to(ROOT)),
            start=start,
            target=target,
            family=family,
            seq_sha=r.get("seq_sha256", "unknown"),
            start_sha=sha(a),
            target_sha=sha(b),
            use="regression_only",
            training_exposure="unknown",
        )
assert len(rows) == 44
pairs, edges = [], []
for a, b in combinations(sorted(rows), 2):
    u, v = coords[a], coords[b]
    # Placeholder strings supply length only. No sequence identity inferred.
    fit = tmtools.tm_align(u, v, "X" * len(u), "X" * len(v))
    tm = max(fit.tm_norm_chain1, fit.tm_norm_chain2)
    x, y = rows[a], rows[b]
    match = [
        k
        for k in ("family", "seq_sha", "start_sha", "target_sha")
        if x[k] != "unknown" and x[k] == y[k]
    ]
    if {x[k][:4] for k in ("start", "target")} & {y[k][:4] for k in ("start", "target")}:
        match.append("pdb")
    if tm >= 0.50:
        match.append("structure")
    if match:
        edges.append((a, b))
    pairs.append(
        dict(
            a=a,
            b=b,
            tm_a=fit.tm_norm_chain1,
            tm_b=fit.tm_norm_chain2,
            tm_max=tm,
            reason=" ".join(match),
        )
    )
components = groups.components(rows, edges)
for case, r in rows.items():
    best = max(
        (p["tm_max"], p["b"] if p["a"] == case else p["a"])
        for p in pairs
        if case in (p["a"], p["b"])
    )
    r.update(component=components[case], nearest=best[1], max_tm=best[0])
save("a4_b3_neighbors", pairs)
save("a1_exposed", list(rows.values()))
