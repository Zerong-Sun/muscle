"""Offline A4 release and reproducibility check, from the repository root."""

import argparse
import json
import platform
import tempfile
from pathlib import Path
from time import perf_counter, process_time

import numpy as np

from . import evaluate as ev
from . import groups as group
from . import lineage, models
from .prepare import HERE, rows, save, sha

EXTRACTED = "2026-12-29"


def dump(file, data):
    with file.open("x") as h:
        json.dump(data, h, indent=2, allow_nan=False)
        h.write("\n")


def entries(path):
    return {
        f.name: sha(f) for f in sorted(path.iterdir()) if f.is_file() and not f.name.startswith(".")
    }


def source_hashes():
    return {p.name: sha(p) for p in [*sorted(HERE.glob("*.py")), HERE / "protocol.md"]}


def input_hashes():
    manifest = group.INPUT / "SHA256SUMS"
    checks = {line.split()[1]: line.split()[0] for line in manifest.read_text().splitlines()}
    if set(checks) != {
        p.name
        for p in group.INPUT.iterdir()
        if p.is_file() and p.name != "SHA256SUMS" and not p.name.startswith(".")
    }:
        raise ValueError("missing or unregistered input")
    return checks


def check(path, checks):
    for file, expected in checks.items():
        if sha(path / file) != expected:
            raise ValueError(f"changed input: {file}")


def probes(train, sim, index):
    results = []

    def expect(title, op):
        try:
            op()
        except ValueError as exc:
            results.append(dict(probe=title, outcome="blocked", reason=str(exc)))
        else:
            raise ValueError("undetected corruption: " + title)

    domains = {r["domain"] for r in index}
    for title, change in [
        ("velocity_reuse", dict(seed=21902)),
        ("wrong_temperature", dict(temperature_K=348)),
        ("training_role_change", dict(role="external")),
        ("unregistered_parent", dict(domain="unknown")),
    ]:
        expect(
            title,
            lambda change=change: group.validate_simulations(
                [dict(sim[0], **change), *sim[1:]], train, domains
            ),
        )
    expect(
        "external_in_fit",
        lambda: group.validate_simulations([*sim[:-1], dict(sim[-1], role="fit")], train, domains),
    )
    a, b = (
        {"role": "train", "first_release": "2000-01-01"},
        {"role": "test", "first_release": "2004-01-01"},
    )
    shared = dict(family="1.1.1.1", topology="1.1.1", uniprot="X", parent="X")
    pair = {"a": dict(a, **shared), "b": dict(b, **shared)}
    expect("future_template", lambda: group.split({"a": dict(pair["b"], role="train")}, {"a": "a"}))
    expect("cross_component", lambda: group.split(pair, {"a": "a", "b": "a"}))
    expect("unknown_family", lambda: group.split({"a": dict(pair["a"], family="")}, {"a": "a"}))
    return results


def exposure(train, index, weights, checks):
    model = json.loads((group.INPUT / "pretraining.json").read_text())
    roots = "|".join(sorted(train))
    latest = max(r["first_release"] for r in index if r["domain"] in train)
    info = [
        (
            "templates",
            roots,
            "PDB_first_release_max",
            latest,
            "starts.npz",
            checks["starts.npz"],
            "filter_to_train",
        ),
        (
            "retrieval",
            roots,
            "index_extracted",
            EXTRACTED,
            "alignment.csv",
            checks["alignment.csv"],
            "train_neighbors_only",
        ),
        (
            "simulation_labels",
            roots,
            "local_snapshot",
            EXTRACTED,
            "fit.npz",
            checks["fit.npz"],
            "velocity_21901_only",
        ),
        ("local_model", roots, "fit_date", EXTRACTED, "weights.json", weights, "no_external_fit"),
        (
            "pretraining",
            "unknown",
            "corpus_version",
            "2021-04",
            model["source_corpus"],
            "",
            "unknown",
        ),
        (
            "ESM-2",
            "unknown",
            "revision_last_modified",
            model["revision_last_modified_utc"],
            model["commit"],
            model["snapshot_sha256"]["model.safetensors"],
            "unknown",
        ),
    ]
    return [
        dict(resource=x, domains=d, date_field=k, date=t, source=s, sha256=h, exposure=state)
        for x, d, k, t, s, h, state in info
    ]


def run(out):
    start, cpu = perf_counter(), process_time()
    checks = input_hashes()
    check(group.INPUT, {k: v for k, v in checks.items() if k != "score.npz"})
    train, index, overlap, sim, align = group.audit()
    fixtures = probes(train, sim, index)
    starts, esm, fit = group.load_features(train, sim)
    if out.exists():
        raise FileExistsError(out)
    out.mkdir(parents=True)
    save(out / "overlap.csv", overlap)
    save(out / "groups.csv", index)
    save(out / "lineage.csv", lineage.summarize(index))
    save(out / "faults.csv", fixtures)
    save(
        out / "conditions.csv",
        [
            dict(domain=r["domain"], paired_seed=k, base_K=320, test_K=348)
            for r in index
            if r["role"] == "test"
            for k in (31901, 31902)
        ],
    )
    weights, predicted, costs = models.generate(index, align, starts, esm, fit)
    dump(out / "weights.json", weights)
    dump(out / "predictions.json", predicted)
    save(out / "costs.csv", costs)
    save(out / "exposure.csv", exposure(train, index, sha(out / "weights.json"), checks))
    frozen = {
        p: sha(out / p)
        for p in ("weights.json", "predictions.json", "groups.csv", "overlap.csv", "conditions.csv")
    }
    dump(
        out / "freeze.json",
        dict(
            input_hashes=checks,
            scripts=source_hashes(),
            files=frozen,
            seeds=models.SEEDS,
            frames=models.FRAMES,
        ),
    )
    check(out, frozen)
    check(group.INPUT, {"score.npz": checks["score.npz"]})
    pred = json.loads((out / "predictions.json").read_text())
    with np.load(group.INPUT / "score.npz", allow_pickle=False) as ref:
        if sorted(ref.files) != sorted(r["key"] for r in sim if r["role"] != "fit"):
            raise ValueError("reference membership changed")
        first, a = ev.evaluate(index, pred, starts, ref, False)
        save(out / "screen.csv", ev.shortlist(first))
        review_hash = sha(out / "screen.csv")
        second, b = ev.evaluate(index, pred, starts, ref, True)
    check(out, {"screen.csv": review_hash})
    pairs = ev.shortlist(first)
    review = ev.confirm(pairs, first, second)
    save(out / "review.csv", review)
    save(out / "scores.csv", first + second)
    means = ev.combine(first, second)
    save(out / "domains.csv", means)
    save(out / "strata.csv", ev.strata(means))
    save(out / "paired.csv", ev.comparisons(means))
    save(out / "response.csv", ev.temperature_shift(pred, a, b))
    alerts = [r for r in review if r["triggered"]]
    queries = {(r["far"], r["temperature_K"], r["method"]) for r in alerts}
    confirmed = {(r["far"], r["temperature_K"], r["method"]) for r in alerts if r["reproduced"]}
    result = dict(
        domains=len(index),
        components=len({r["component"] for r in index}),
        pairs=len(overlap),
        cross_pairs=sum(r["cross_split"] for r in overlap),
        cross_edges=sum(r["cross_split"] and bool(r["reasons"]) for r in overlap),
        simulations=len(sim),
        fit=len(train),
        protocol="retrospective",
        cutoff=group.CUTOFF.isoformat(),
        after_cutoff=sorted(r["domain"] for r in index if r["after_cutoff"]),
        pretraining_exposure="unknown",
        queries=len(pred),
        attempts=len(pred) * models.FRAMES * len(models.SEEDS),
        accepted=sum(not p["refusal"] for p in pred),
        reviewed_pairs=len(review),
        alerts=len(alerts),
        confirmed_pairs=sum(r["reproduced"] for r in alerts),
        alert_queries=len(queries),
        confirmed_queries=len(confirmed),
        failed_controls=sum(f["outcome"] != "blocked" for f in fixtures),
        blocked_probes=len(fixtures),
    )
    report = dict(
        results=result,
        files=entries(out),
        cpu_s=process_time() - cpu,
        wall_s=perf_counter() - start,
        python=platform.python_version(),
        numpy=np.__version__,
        platform=platform.platform(),
    )
    dump(out / "audit.json", report)
    return result


def compare(a, b):
    if isinstance(a, dict):
        if a.keys() != b.keys():
            raise ValueError("keys changed")
        for k in a:
            compare(a[k], b[k])
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            compare(x, y)
    elif a != b:
        try:
            close = np.isclose(float(a), float(b), atol=1e-9, rtol=1e-8)
        except (TypeError, ValueError):
            close = False
        if not close:
            raise ValueError(f"replay mismatch: {a} vs {b}")


def verify(out):
    report = json.loads((out / "audit.json").read_text())
    check(out, report["files"])
    freeze = json.loads((out / "freeze.json").read_text())
    check(out, freeze["files"])
    if freeze["scripts"] != source_hashes() or freeze["input_hashes"] != input_hashes():
        raise ValueError("changed code or input manifest")
    with tempfile.TemporaryDirectory() as tmp:
        fresh = Path(tmp) / "replay"
        compare(report["results"], run(fresh))
        if entries(out).keys() != entries(fresh).keys():
            raise ValueError("missing artifact")
        for p in sorted(fresh.glob("*.csv")):
            if p.name == "costs.csv":
                continue
            if p.name == "exposure.csv":

                def normalize(path):
                    data = rows(path)
                    for rec in data:
                        if rec["resource"] == "local_model":
                            if rec["sha256"] != sha(path.parent / "weights.json"):
                                raise ValueError("weight digest mismatch")
                            rec["sha256"] = ""
                    return data

                compare(normalize(p), normalize(out / p.name))
            else:
                compare(rows(p), rows(out / p.name))
        for name in ("predictions.json", "weights.json"):
            compare(json.loads((fresh / name).read_text()), json.loads((out / name).read_text()))
    return report["results"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--verify", action="store_true")
    options = parser.parse_args()
    print(json.dumps((verify if options.verify else run)(options.output), indent=2))
