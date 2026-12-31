"""Offline paired-state audit for V37-format proposals. No OpenMM or fitting to outcomes."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "v31"))
import score31 as ref  # noqa: E402

DOMAINS = ref.r.DOMAINS
RT = 0.00831446261815324 * 320
TIMES = (1, 4, 16, 64, 500)
SIDES = {1: "open", -1: "closed", 0: "middle"}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


def save(path, table):
    with path.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=table[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)


def log_metric(x, p, h, mass):
    """Half log det Gram, including the singletons that cancel in all ratios."""
    vectors = x[:, h] - x[:, p]
    vectors /= np.linalg.norm(vectors, axis=-1, keepdims=True)
    total = np.zeros(len(x))
    for heavy in np.unique(p):
        i = np.flatnonzero(p == heavy)
        block = np.einsum("tij,tkj->tik", vectors[:, i], vectors[:, i]) / mass[heavy]
        block += np.diag(1.0 / mass[h[i]])
        # Independent Cholesky reference for the production slogdet implementation.
        total += np.log(np.diagonal(np.linalg.cholesky(block), axis1=-2, axis2=-1)).sum(1)
    return total


def labels_and_axes(domain, coordinates):
    """Same frozen V31 contact pairs and independent axes, oriented towards each label."""
    geometry = ref.Geometry(domain)
    pairs = np.asarray(read(ROOT / "v31/results" / domain / "plan.json")["pairs"]) - 1
    other = ref.contact_pairs(len(geometry.ca), pairs)
    models = [ref.axis(x, pairs, other)[1] for x in ref.load_held(domain)]
    if any(axis is None for axis in models):
        raise ValueError("both core labels required in all three reference replicas")
    ca = coordinates[:, geometry.ca]
    labels = ref.states(ca, pairs)
    q = (ref.dist(ca, other) < 0.8).astype(float)
    raw = np.column_stack([(q - c) @ w for c, w in models])
    oriented = np.where(
        labels[:, None] == 1, raw, np.where(labels[:, None] == -1, 1.0 - raw, np.nan)
    )
    return labels, oriented


def domain_audit(root, name):
    src = root / name
    ledger = read(src / "ledger.json")
    records = rows(src / "shots.csv")
    with np.load(src / "shots.npz") as z:
        x, y, p, h, mass, length = (z[k] for k in ("x", "y", "p", "h", "mass", "length"))
    n = len(x)
    if n != 68 or len(records) != n or x.shape != y.shape or x.shape[1:] != (len(mass), 3):
        raise ValueError("expected 2 x (8 x 4 + 2) proposals for each domain")
    if not np.isfinite(x).all() or not np.isfinite(y).all() or not np.all(mass > 0):
        raise ValueError("nonfinite coordinates or invalid masses")
    if len(set(h)) != len(h) or set(h) & set(p) or set(h) != set(np.flatnonzero(mass < 2)):
        raise ValueError("unexpected constraint topology")
    values = np.concatenate([x, y])
    labels, axes = labels_and_axes(name, values)
    metric = log_metric(values, p, h, mass)
    lengths = np.linalg.norm(values[:, h] - values[:, p], axis=-1)
    details = []
    keys = set()
    for i, row in enumerate(records):
        k, j, t = map(int, (row["k"], row["trial"], row["fs"]))
        if not (k in (0, 1) and ((0 <= j < 8 and t in TIMES[:4]) or (j in (8, 9) and t == 500))):
            raise ValueError("unexpected perturbation")
        keys.add((k, j, t))
        if int(row["id"]) != ledger["ids"][k]:
            raise ValueError("template index mismatch")
        s, end = int(labels[i]), int(labels[n + i])
        if (int(row["s"]), int(row["end"])) != (s, end):
            raise ValueError("saved labels differ from V31")
        e0, e1, ratio, u, back = map(
            float, (row["e0"], row["e1"], row["ratio"], row["u"], row["back"])
        )
        if (
            not np.isfinite([e0, e1, ratio, u, back]).all()
            or not 0 < u < 1
            or not 0 <= back < 1.0e-9
        ):
            raise ValueError("invalid probability input or round-trip failure")
        supported = s * end == -1
        volume = metric[n + i] - metric[i]
        predicted = (e0 - e1) / RT + volume
        np.testing.assert_allclose(volume, float(row["metric"]), rtol=0, atol=1e-10)
        np.testing.assert_allclose(predicted, ratio, rtol=1e-13, atol=1e-10)
        log_a = min(0.0, ratio)
        log_b = min(0.0, (e1 - e0) / RT - volume)
        accept = bool(supported and np.log(u) < log_a)
        if accept != bool(int(row["accept"])):
            raise ValueError("acceptance replay mismatch")
        forward = -e0 / RT + metric[i] + log_a
        backward = -e1 / RT + metric[n + i] + log_b
        residual = abs(forward - backward) / max(1.0, abs(forward), abs(backward))
        if supported and residual >= 1e-10:
            raise ValueError("paired log flux mismatch")
        before = bool(s and (axes[i] >= 0.5).all())
        after = bool(end and (axes[n + i] >= 0.5).all())
        diff = lengths[n + i] - lengths[i]
        if abs(diff).max() >= 1.0e-9:
            raise ValueError("constraint length changed")
        record = dict(
            domain=name,
            frame=i,
            k=k,
            id=int(row["id"]),
            trial=j,
            fs=t,
            start=SIDES[1 - 2 * k],
            source=SIDES[s],
            destination=SIDES[end],
            supported=int(supported),
            delta_kj_mol=e1 - e0,
            log_metric=volume,
            effective_kj_mol=-RT * ratio,
            extra_log_ratio=ratio - predicted,
            log_accept=log_a if supported else None,
            log_reverse=log_b if supported else None,
            log_flow_residual=residual if supported else None,
            back_nm=back,
            constraint_change_nm=abs(diff).max(),
            max_constraint_residual_nm=max(
                abs(lengths[i] - length).max(), abs(lengths[n + i] - length).max()
            ),
            u=u,
            accepted=int(accept),
            without_metric=int(supported and np.log(u) < (e0 - e1) / RT),
            before_axes=int(before),
            after_axes=int(after),
            both_axes=int(before and after),
            accepted_axes=int(accept and before and after),
        )
        for label, pos in (("before", i), ("after", i + n)):
            for a, v in enumerate(axes[pos], 2):
                record[f"{label}_{a}"] = float(v) if np.isfinite(v) else None
        details.append(record)
    if len(keys) != n:
        raise ValueError("duplicate perturbation")
    ledger = dict(ledger)
    ledger.update(
        md_s=sum(float(r["md_s"]) for r in records),
        move_s=sum(float(r["move_s"]) for r in records),
        source_sha256={
            name: digest(src / name) for name in ("shots.csv", "shots.npz", "ledger.json")
        },
    )
    return details, ledger


def aggregate(group):
    valid = [r for r in group if r["supported"]]
    loga = [r["log_accept"] for r in valid]
    de = [r["delta_kj_mol"] for r in valid]
    return dict(
        n=len(group),
        open_inputs=sum(r["source"] == "open" for r in group),
        closed_inputs=sum(r["source"] == "closed" for r in group),
        middle_inputs=sum(r["source"] == "middle" for r in group),
        supported=len(valid),
        accepted=sum(r["accepted"] for r in group),
        accepted_axes=sum(r["accepted_axes"] for r in group),
        axes_before=sum(r["before_axes"] for r in group),
        axes_after=sum(r["after_axes"] for r in group),
        supported_axes=sum(r["both_axes"] for r in valid),
        accept_changed=sum(r["without_metric"] != r["accepted"] for r in group),
        median_delta_kj_mol=np.median(de) if de else None,
        min_delta_kj_mol=min(de, default=None),
        max_delta_kj_mol=max(de, default=None),
        best_log_accept=max(loga, default=None),
        log10_mean_probability=(logsumexp(loga) - np.log(len(group))) / np.log(10)
        if loga
        else None,
        max_abs_log_metric=max(abs(r["log_metric"]) for r in group),
        max_back_nm=max(r["back_nm"] for r in group),
        max_constraint_change_nm=max(r["constraint_change_nm"] for r in group),
        max_constraint_residual_nm=max(r["max_constraint_residual_nm"] for r in group),
        max_log_flow_residual=max((r["log_flow_residual"] for r in valid), default=None),
    )


def gate(group):
    """One accepted edge per actual direction. Separate the stricter two-sided axis check."""
    counts = {}
    for name, source in (("open_to_closed", "open"), ("closed_to_open", "closed")):
        rows = [r for r in group if r["source"] == source]
        for key in ("supported", "accepted", "accepted_axes"):
            counts[name + "_" + key] = sum(r[key] for r in rows)
    for key in ("supported", "accepted", "accepted_axes"):
        counts["both_" + key] = int(
            all(counts[d + "_" + key] > 0 for d in ("open_to_closed", "closed_to_open"))
        )
    return counts


def run(root, out):
    tic = perf_counter()
    root, out = Path(root), Path(out)
    tables = {name: [] for name in ("shots_audit", "by_start", "by_state", "domains", "summary")}
    costs = {}
    for name in DOMAINS:
        details, ledger = domain_audit(root, name)
        costs[name] = ledger
        tables["shots_audit"].extend(details)
        for t in TIMES:
            group = [r for r in details if r["fs"] == t]
            tables["domains"].append(dict(domain=name, fs=t, **aggregate(group), **gate(group)))
            for label, column in (("start", "by_start"), ("source", "by_state")):
                for side in ("open", "closed", "middle"):
                    subset = [r for r in group if r[label] == side]
                    if subset:
                        tables[column].append(
                            dict(domain=name, fs=t, side=side, **aggregate(subset))
                        )
    for t in TIMES:
        group = [r for r in tables["shots_audit"] if r["fs"] == t]
        domains = [r for r in tables["domains"] if r["fs"] == t]
        tables["summary"].append(
            dict(
                fs=t,
                **aggregate(group),
                **{
                    "domains_both_" + metric: sum(r["both_" + metric] for r in domains)
                    for metric in ("supported", "accepted", "accepted_axes")
                },
            )
        )
    out.mkdir(exist_ok=False, parents=True)
    for name, table in tables.items():
        save(out / (name + ".csv"), table)
    totals = {
        key: sum(float(d[key]) for d in costs.values())
        for key in ("setup_s", "md_s", "move_s", "total_s")
    }
    report = dict(domains=costs, worker_totals_s=totals, scoring_s=perf_counter() - tic)
    (out / "costs.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return tables


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    run(args.root, args.out)
