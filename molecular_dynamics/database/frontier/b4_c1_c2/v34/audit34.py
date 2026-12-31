"""Check all integer certificates, then summarize coverage and reference disagreement."""

import sys
from fractions import Fraction
from pathlib import Path
from time import perf_counter

import certificate34 as cert
import features34 as f
import numpy as np


def validate(solution, x, divisor, mu, n):
    actual = cert.verify(x, divisor, mu, n, solution)
    for key, val in actual.items():
        if solution[key] != val:
            raise ValueError(f"discrepancy in {key}")
    return float(Fraction(actual["primal"]))


def bounds(x, divisor, counts):
    n = 1200
    low = x.min(0)
    high = x.max(0)
    gaps = (np.maximum(0, np.maximum(low * n - counts, counts - high * n))) / (divisor * n)
    return low / divisor, high / divisor, gaps


def terms(evidence, names):
    sign = cert.vector(evidence["u"], len(names))
    total = sum(abs(int(x)) for x in sign)
    return [(names[i], float(sign[i] / total)) for i in np.flatnonzero(sign)]


def audit(folder, out):
    begin = perf_counter()
    f.digests(f.HERE / "protocol.sha256")
    f.digests(f.HERE / "sources.sha256")
    out.mkdir(exist_ok=False)
    timing = f.read(folder / "timing.json")
    assert timing["protocol"] == f.ref.sha(f.HERE / "protocol.sha256")
    assert timing["sources"] == f.ref.sha(f.HERE / "sources.sha256")
    locked = f.read(folder / "locked.json")
    summary = []
    disagreement = []
    coverage = []
    coefficients = []
    gaps = []
    for dm in f.DOMAINS:
        h = f.Features(dm)
        p = h.pools()
        d = folder / dm
        assert f.read(d / "features.json") == h.metadata()
        assert f.read(d / "rows.json") == {key: v[1] for key, v in p.items()}
        assert f.ref.sha(d / "development.json") == locked[dm]
        dev = f.read(d / "development.json")
        opt = f.read(d / "oracle.json")
        assert set(dev) == set(opt) == set(p)
        train = h.references(0, 2).sum(0)
        held = h.references(2, 5)
        target = held.sum(0)
        means = target / (1200 * h.divisor)
        refs = held / (400 * h.divisor)
        source = train / (800 * h.divisor)
        half = np.ptp(refs, axis=0) / 2
        for j, name in enumerate(h.names):
            disagreement.append(
                dict(
                    domain=dm,
                    item=name,
                    divisor=int(h.divisor[j]),
                    dev=source[j],
                    rep2=refs[0, j],
                    rep3=refs[1, j],
                    rep4=refs[2, j],
                    held_mean=means[j],
                    half_range=half[j],
                )
            )
        for pool, (x, frames) in p.items():
            low, high, missing = bounds(x, h.divisor, target)
            for j in sorted(np.flatnonzero(missing > 0.0), key=lambda k: (-missing[k], k)):
                coverage.append(
                    dict(
                        domain=dm,
                        pool=pool,
                        item=h.names[j],
                        pool_low=low[j],
                        pool_high=high[j],
                        dev=source[j],
                        rep2=refs[0, j],
                        rep3=refs[1, j],
                        rep4=refs[2, j],
                        mean=means[j],
                        lower=missing[j],
                    )
                )
            for layer, cut in h.cut.items():
                pair = dict(domain=dm, pool=pool, layer=layer)
                values = x[:, :cut]
                num = h.divisor[:cut]
                names = h.names[:cut]
                a = dev[pool][layer]
                b = opt[pool][layer]
                fitted = validate(a, values, num, train[:cut], 800)
                best = validate(b, values, num, target[:cut], 1200)
                assert best + 1e-9 >= max(missing[:cut])
                w = cert.vector(a["w"], len(x))
                transfer, least = cert.upper(values, num, target[:cut], 1200, w)
                assert float(transfer) + 1e-9 >= best
                gap = max(a["gap"], b["gap"])
                gaps.extend([a["gap"], b["gap"]])
                worst = half[:cut].argmax()
                j = missing[:cut].argmax()
                delta = abs(source - means)
                dw = delta[:cut].argmax()
                for evidence_key, evidence in [("dev", a), ("oracle", b)]:
                    for name, weight in terms(evidence, names):
                        i = names.index(name)
                        coefficients.append(
                            dict(
                                **pair,
                                fit=evidence_key,
                                item=name,
                                coefficient=weight,
                                pool_low=low[i],
                                pool_high=high[i],
                                dev=source[i],
                                held=means[i],
                            )
                        )
                summary.append(
                    dict(
                        **pair,
                        frames=len(frames),
                        features=cut,
                        dev=fitted,
                        transfer=float(transfer),
                        oracle=best,
                        transfer_feature=names[least],
                        transfer_minus_oracle=float(transfer) - best,
                        reference_floor=half[worst],
                        reference_feature=names[worst],
                        dev_to_held=delta[dw],
                        shift_feature=names[dw],
                        singleton=missing[j],
                        witness=names[j] if missing[j] > 0.0 else "",
                        impossible_at_005=int((missing[:cut] > 0.05 + 1e-12).sum()),
                        certificate_gap=gap,
                    )
                )
    f.table(out / "summary.csv", summary)
    f.table(out / "reference.csv", disagreement)
    f.table(out / "missing.csv", coverage)
    f.table(out / "dual.csv", coefficients)
    f.write(
        out / "audit.json",
        dict(
            total_s=perf_counter() - begin,
            certificate_count=len(gaps),
            largest_gap=max(gaps),
            nonzero_gaps=int(np.count_nonzero(gaps)),
            summary_rows=len(summary),
            solver_free=True,
            program=f.ref.sha(Path(__file__)),
        ),
    )
    print("Certified", len(gaps), "LP optima. Largest exact gap", max(gaps))


if __name__ == "__main__":
    audit(Path(sys.argv[1]), Path(sys.argv[2]))
