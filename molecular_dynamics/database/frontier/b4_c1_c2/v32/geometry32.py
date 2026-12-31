"""External continuous-distance support and frozen binary-axis attribution."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from time import perf_counter

import numpy as np

if __package__:
    from . import forecast32 as study
else:
    import forecast32 as study

ROOT = Path(__file__).resolve().parents[1]
ROLES = (2, 3, 4)
POOL = ("1e8rA00", "1ha8A00", "1kwgA03")
FOCUS = "1gcyA02"


def eligible_pairs(domain, x, markers):
    i, j = np.triu_indices(x.shape[-2], 4)
    skip = np.asarray(markers).ravel() - 1
    keep = ~np.isin(i, skip) & ~np.isin(j, skip)
    pairs = np.column_stack((i[keep], j[keep]))
    if domain == FOCUS:
        prev = json.loads((ROOT / "v11/results/1gcyA02/edges.json").read_text())
        ban = {(r["i"], r["j"]) for r in prev}
        pairs = np.array([ij for ij in pairs if tuple(ij) not in ban])
        assert len(pairs) == 1155
    return pairs


def continuous(y, pairs):
    i, j = pairs.T
    return np.linalg.norm(np.asarray(y[..., i, :], float) - y[..., j, :], axis=-1)


def metric(a, b):
    """RMS difference in continuous pair distances. No coordinate alignment."""
    d = (a * a).sum(1)[:, None] + (b * b).sum(1)[None] - 2 * a @ b.T
    if a is b:
        np.fill_diagonal(d, 0.0)
    return np.sqrt(np.maximum(0.0, d) / a.shape[1])


def quantile(groups):
    values = np.concatenate(groups)
    # Exact integer mass avoids missing the 95% boundary for 133 out of 140.
    common = int(np.lcm.reduce([len(g) for g in groups]))
    weights = np.concatenate([np.full(len(g), common // len(g), dtype=int) for g in groups])
    threshold = (95 * common * len(groups) + 99) // 100
    order = values.argsort()
    return float(values[order[np.searchsorted(weights[order].cumsum(), threshold)]])


class Reference:
    """Scores held-out frames only against other replicas or independent candidates."""

    def __init__(self, domain):
        self.domain = domain
        self.markers = study.e.load_model(domain)["pairs"]
        x = study.e.load_refs(domain)
        self.pairs = eligible_pairs(domain, x, self.markers)
        self.groups = {}
        self.offset = {}
        self.axis = {}
        self.count = {}
        self.roles = []
        all_frames = []
        offset = 0
        for rep in ROLES:
            labels = study.e.labels(study.e.distances(x[rep], self.markers))
            for side in (-1, 1):
                f = continuous(x[rep][labels == side], self.pairs)
                self.groups[rep, side] = f
                self.offset[rep, side] = slice(offset, offset + len(f))
                self.count[rep, side] = len(f)
                offset += len(f)
                all_frames.append(f)
            if min(self.count[rep, s] for s in (-1, 1)) >= 5:
                self.roles.append(rep)
                c, o = [(self.groups[rep, s] < 0.8).mean(0) for s in (-1, 1)]
                diff = o - c
                if diff @ diff > 0:
                    self.axis[rep] = (c, diff / (diff @ diff))
        self.all = np.concatenate(all_frames)
        internal = metric(self.all, self.all)
        self.half = {
            k: 0.5 * float(internal[sl, sl].mean())
            for k, sl in self.offset.items()
            if self.count[k]
        }
        self.reference_scores = self.scores(self.all, internal)

    def scores(self, y, pair_distances=None):
        distances = metric(y, self.all) if pair_distances is None else pair_distances
        result = {}
        for r in self.roles:
            row = {}
            for s in (-1, 1):
                row[s] = distances[:, self.offset[r, s]].mean(1) - self.half[r, s]
            if r in self.axis:
                c, w = self.axis[r]
                row["axis"] = ((y < 0.8) - c) @ w
            result[r] = row
        return result

    def assess(self, scores, target, rep, heldout=None):
        if rep == heldout or rep not in self.roles:
            return None
        others = [r for r in ROLES if r not in (rep, heldout)]
        if not others or min(self.count[r, target] for r in others) < 5:
            return None
        cutoff = quantile(
            [self.reference_scores[rep][target][self.offset[r, target]] for r in others]
        )
        s = scores[rep]
        margin = s[-target] - s[target]
        dist = s[target]
        binary = (s["axis"] - 0.5) * target if "axis" in s else None
        return dict(cutoff=cutoff, margin=margin, slack=cutoff - dist, binary=binary)

    def validate(self):
        records = []
        for held in ROLES:
            for side in (-1, 1):
                sl = self.offset[held, side]
                n = self.count[held, side]
                for ref in ROLES:
                    if ref == held:
                        continue
                    r = self.assess(self.reference_scores, side, ref, held)
                    row = dict(
                        domain=self.domain,
                        held=held,
                        reference=ref,
                        target=side,
                        n=n,
                        train_closed=self.count[ref, -1],
                        train_open=self.count[ref, 1],
                        p_binary=None,
                        p_closer=None,
                        p_cut=None,
                        p_both=None,
                    )
                    if r is not None and n:
                        closer = r["margin"][sl] > 0
                        within = r["slack"][sl] >= 0
                        row.update(
                            p_binary=np.mean(r["binary"][sl] >= 0)
                            if r["binary"] is not None
                            else None,
                            p_closer=closer.mean(),
                            p_cut=within.mean(),
                            p_both=(closer & within).mean(),
                        )
                    records.append(row)
        return records

    def candidates(self, items):
        records = []
        detail = []
        worst = []
        contributions = []
        for arm, idx, target, paths in items:
            key = dict(domain=self.domain, arm=arm, id=idx, target=target)
            x = paths.reshape((-1, paths.shape[-2], 3))
            local = study.e.labels(study.e.distances(x, self.markers)) == target
            y = continuous(x, self.pairs)
            scores = self.scores(y)
            passing = []
            binary = []
            closer_all = []
            for ref in ROLES:
                r = self.assess(scores, target, ref)
                info = dict(
                    **key,
                    reference=ref,
                    available=r is not None,
                    n=len(x),
                    local=int(local.sum()),
                    cutoff_nm=None,
                    worst_slack_nm=None,
                    worst_margin_nm=None,
                    passed=None,
                    nearer=None,
                    binary_min=None,
                    binary_pass=None,
                )
                if r is not None:
                    closer = r["margin"] > 0
                    ok = closer & (r["slack"] >= 0)
                    passing.append(bool(ok.all()))
                    closer_all.append(bool(closer.all()))
                    info.update(
                        cutoff_nm=r["cutoff"],
                        worst_slack_nm=r["slack"].min(),
                        worst_margin_nm=r["margin"].min(),
                        passed=int(ok.sum()),
                        nearer=int(closer.sum()),
                    )
                    if r["binary"] is not None:
                        binary.append(bool((r["binary"] >= 0).all()))
                        info.update(
                            binary_min=r["binary"].min(), binary_pass=int((r["binary"] >= 0).sum())
                        )
                detail.append(info)
                if self.domain == FOCUS and arm == "joint":
                    # Explain the worst original V28 binary projection on the same candidate frame.
                    at = int(np.argmin(scores[ref]["axis"]))
                    single = (y[at] < 0.8).astype(float)
                    terms = {k: (single - c) * w for k, (c, w) in self.axis.items()}
                    alt = np.mean([v for k, v in terms.items() if k != ref], axis=0)
                    contrast = terms[ref] - alt
                    assert np.isclose(terms[ref].sum(), scores[ref]["axis"][at])
                    group = dict(
                        **key,
                        reference=ref,
                        shot=1 + at // paths.shape[1],
                        time_ps=round(5.0 - 0.1 * (paths.shape[1] - 1 - at % paths.shape[1]), 1),
                    )
                    worst.append(
                        dict(
                            **group,
                            single_min=terms[ref].sum(),
                            other_axes_same_frame=alt.sum(),
                            difference=contrast.sum(),
                            negative=contrast[contrast < 0].sum(),
                            positive=contrast[contrast > 0].sum(),
                        )
                    )
                    for rank, index in enumerate(np.argsort(contrast)[:5], 1):
                        c, w = self.axis[ref]
                        i, j = self.pairs[index] + 1
                        contributions.append(
                            dict(
                                **group,
                                rank=rank,
                                i=i,
                                j=j,
                                distance_nm=y[at, index],
                                contact=int(single[index]),
                                closed_frequency=c[index],
                                open_frequency=(self.groups[ref, 1][:, index] < 0.8).mean(),
                                contribution=terms[ref][index],
                                other_axes=alt[index],
                                difference=contrast[index],
                            )
                        )
            records.append(
                dict(
                    **key,
                    n=len(local),
                    local=bool(local.all()),
                    valid_refs=len(passing),
                    binary_all=len(binary) == 3 and all(binary),
                    nearer_all=len(closer_all) == 3 and all(closer_all),
                    support_all=len(passing) == 3 and all(passing),
                    local_and_support=bool(local.all()) and len(passing) == 3 and all(passing),
                )
            )
        return dict(candidates=records, details=detail, weakest=worst, pairs=contributions)


def v28():
    root = ROOT / "v28/results"
    jobs = json.loads((root / "timing.json").read_text())["shots"]
    with np.load(root / "shots.npz") as z:
        paths = z["paths"]
    assert len(jobs) == len(paths) == 12
    items = []
    for arm in ("direct", "joint"):
        for idx in (3, 7, 11):
            m = [i for i, r in enumerate(jobs) if r["arm"] == arm and r["id"] == idx]
            assert [jobs[i]["rep"] for i in m] == [1, 2]
            items.append((arm, idx, 1, paths[m, -10:]))
    return items


def v31(root, domain):
    items = []
    hashes = {}
    n = study.e.load_model(domain)["size"]
    for arm in ("deep", "direct"):
        path = root / domain / f"{arm}.npz"
        hashes[str(path.relative_to(root))] = hashlib.sha256(path.read_bytes()).hexdigest()
        with np.load(path) as z:
            ids, targets, paths = z["ids"], z["target"], z["paths"]
        assert paths.shape == (2 * len(ids), 6, n, 3) and np.isfinite(paths).all()
        assert set(ids) <= set(range(8)) and len(set(ids)) == len(ids)
        if arm == "direct":
            assert set(ids) == set(range(8))
        for j, (idx, target) in enumerate(zip(ids, targets, strict=True)):
            assert target == (1 if idx < 4 else -1)
            items.append((arm, int(idx), int(target), paths[2 * j : 2 * j + 2, -3:]))
    return items, hashes


def run(output, pool=None):
    start = perf_counter()
    study.verify()
    output.mkdir(exist_ok=False, parents=True)
    tables = {}
    hashes = {}
    for domain in POOL if pool is not None else study.DOMAINS:
        references = Reference(domain)
        if pool is None:
            tables.setdefault("ref_validation", []).extend(references.validate())
            if domain != FOCUS:
                continue
            items = v28()
        else:
            items, digests = v31(pool, domain)
            hashes.update(digests)
        for name, rows in references.candidates(items).items():
            if rows:
                tables.setdefault(name, []).extend(rows)
    for name, rows in tables.items():
        study.save(output / (name + ".csv"), rows)
    study.dump(output / "timing.json", dict(elapsed_s=perf_counter() - start, v31_hashes=hashes))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--pool", type=Path)
    args = p.parse_args()
    run(args.output, args.pool)
