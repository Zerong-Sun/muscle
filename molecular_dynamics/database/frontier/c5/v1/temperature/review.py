"""mdCATH temperature contrasts using whole-replica summaries only."""

import argparse
import csv
import hashlib
import io
import json
import platform
import time
from datetime import datetime
from itertools import product
from pathlib import Path

import numpy as np

from molecular_dynamics.database.frontier.sampling.replay import FRAMES, HERE, TEMPS, read_all

ROOT = Path(__file__).resolve().parent
ARCHIVE = ROOT / "results/2026-12-29/C5-temperature-001"
# Exactly enumerate the 5^5 draws conditional on an observed set of five replicas.
DRAWS = np.array(list(product(range(5), repeat=5)))


def distribution(values):
    values = np.sort(np.asarray(values))
    if values.shape != (5,) or not np.isfinite(values).all():
        raise ValueError("expected five complete replica summaries")
    # Sum sorted values for each multiset in the same order, irrespective of labels.
    return np.unique(values[np.sort(DRAWS, axis=1)].mean(axis=1), return_counts=True)


def interval(values, reference=None):
    """Percentile interval of the mean, or an unpaired difference of means."""
    x, nx = distribution(values)
    if reference is not None:
        y, ny = distribution(reference)
        x, nx = np.subtract.outer(x, y).ravel(), np.multiply.outer(nx, ny).ravel()
    order = np.argsort(x)
    cum = nx[order].cumsum()
    return x[order[np.searchsorted(cum, [0.025 * cum[-1], 0.975 * cum[-1]])]]


def analyze():
    if TEMPS != (320, 348, 379, 413, 450) or FRAMES != 400:
        raise ValueError("observation protocol changed")
    with (HERE / "conditions.csv").open() as f:
        check = {
            (r["domain"], int(r["temp_K"]), r["scope"]): r
            for r in csv.DictReader(f)
            if r["method"] == "static"
        }
    data = read_all()
    if len(data) != 5:
        raise ValueError("all five domains required")
    samples, summaries = [], []
    for name, (dist, _, observed) in data.items():
        for scope, mask in (("native", dist < 8), ("near_new", (dist >= 8) & (dist < 9.5))):
            # The same domain-specific PDB mask is used at every temperature.
            values = 100 * observed[..., mask].mean(axis=(2, 3))
            for temp, group in zip(TEMPS, values, strict=True):
                source = check[name, temp, scope]
                if int(source["pairs"]) != mask.sum():
                    raise ValueError("contact mask mismatch")
                expected = 100 * (int(scope == "native") - float(source["mae"]))
                np.testing.assert_allclose(group.mean(), abs(expected), rtol=0, atol=1e-10)
                meta = dict(
                    system=name, temp_K=temp, scope=scope, pairs=int(mask.sum()), frames=FRAMES
                )
                samples.extend(dict(**meta, replica=j, contact_pct=v) for j, v in enumerate(group))
                low, high = interval(group)
                diff, lo, hi = None, None, None
                if temp != 320:
                    diff = group.mean() - values[0].mean()
                    lo, hi = interval(group, values[0])
                summaries.append(
                    dict(
                        **meta,
                        replicas=5,
                        mean_pct=group.mean(),
                        min_pct=group.min(),
                        max_pct=group.max(),
                        mean_low95_pct=low,
                        mean_high95_pct=high,
                        delta_vs_320_pp=diff,
                        delta_low95_pp=lo,
                        delta_high95_pp=hi,
                        paired_seeds=False,
                    )
                )
    by_temp = []
    for scope in ("native", "near_new"):
        for temp in TEMPS:
            group = [r for r in summaries if r["temp_K"] == temp and r["scope"] == scope]
            delta = [r["delta_vs_320_pp"] for r in group] if temp != 320 else []
            by_temp.append(
                dict(
                    temp_K=temp,
                    scope=scope,
                    domains=len(group),
                    mean_pct=np.mean([r["mean_pct"] for r in group]),
                    delta_vs_320_pp=np.mean(delta) if delta else None,
                    min_delta_pp=min(delta, default=None),
                    max_delta_pp=max(delta, default=None),
                    lower_count=sum(v < 0 for v in delta) if delta else None,
                )
            )
    return {"replicas.csv": samples, "conditions.csv": summaries, "temperatures.csv": by_temp}


def encode(rows):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode()


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def run(out=None):
    t, cpu = time.perf_counter(), time.process_time()
    sources = ("observations.npz", "source.csv", "conditions.csv", "replay.py", "extract.py")
    tables = {k: encode(v) for k, v in analyze().items()}
    meta = dict(
        run=ARCHIVE.name,
        inputs={k: digest((HERE / k).read_bytes()) for k in sources},
        script=digest(Path(__file__).read_bytes()),
        outputs={k: digest(v) for k, v in tables.items()},
        table_bytes=sum(map(len, tables.values())),
        replicas=125,
        frames=50000,
    )
    if out is None:
        saved = json.loads((ARCHIVE / "meta.json").read_text())
        if any(saved[k] != v for k, v in meta.items()) or any(
            (ARCHIVE / k).read_bytes() != v for k, v in tables.items()
        ):
            raise ValueError("inputs or archived temperature contrasts changed")
    else:
        out.mkdir(parents=True, exist_ok=False)
        for k, v in tables.items():
            (out / k).write_bytes(v)
        meta.update(
            completed=datetime.now().astimezone().isoformat(),
            python=platform.python_version(),
            numpy=np.__version__,
            wall_s=time.perf_counter() - t,
            cpu_s=time.process_time() - cpu,
            gpu_s=0,
            fee=None,
        )
        (out / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(ARCHIVE.name, "verified", len(tables), "tables")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="write a fresh directory instead of checking")
    run(parser.parse_args().out)
