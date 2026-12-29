"""Generate D1 submissions from A1's public packet. No evaluator calls."""

import argparse
import csv
import hashlib
import json
import platform
from datetime import datetime
from pathlib import Path
from time import perf_counter, process_time

import numpy as np

from ...v1 import model

HERE = Path(__file__).resolve().parent
FRONT = HERE.parents[2]
PUBLIC = FRONT / "a1/v1/results/2026-12-29/run-01/public"
V1 = FRONT / "d1/v1"
LEARNED = V1 / "runs/2026-12-29-D1-001"
ARMS = ("G0", "G1", "G2", "G5-raw")
SEEDS = (17, 29, 43)
DEFAULT = HERE / "runs/2026-12-29-D1-B02"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def encode(item):
    return json.dumps(item, sort_keys=True, allow_nan=False, separators=(",", ":"))


def dump(path, item):
    with path.open("x") as f:
        print(encode(item), file=f)


def load(path):
    return json.loads(path.read_text())


def inputs():
    files = [
        HERE / "submit.py",
        HERE / "protocol.md",
        PUBLIC / "split.json",
        PUBLIC / "template.json",
        V1 / "classification.csv",
        V1 / "model.py",
        LEARNED / "weights.npz",
        LEARNED / "freeze.json",
        LEARNED / "split.json",
    ]
    return {str(p.relative_to(FRONT)): digest(p) for p in files}


def models():
    frozen = load(LEARNED / "freeze.json")
    for file in ("weights.npz", "split.json"):
        if digest(LEARNED / file) != frozen["files"][file]:
            raise ValueError("changed training archive")
    for file in ("model.py", "classification.csv"):
        if (
            digest(V1 / file)
            != frozen["code_and_inputs"]["molecular_dynamics/database/frontier/d1/v1/" + file]
        ):
            raise ValueError("changed training source")
    parts = load(LEARNED / "split.json")
    names = {d for p in parts.values() for d in p["train"]}
    with (V1 / "classification.csv").open() as f:
        trained = {
            r["sequence_sha256"]: r["root_id"] for r in csv.DictReader(f) if r["root_id"] in names
        }
    if set(trained.values()) != names or len(names) != 5 or len(parts) != 4:
        raise ValueError("wrong training manifest")
    with np.load(LEARNED / "weights.npz") as z:
        means = {
            (arm, seed): np.mean([z[f"{fold}__{arm}__{seed}"] for fold in sorted(parts)], 0)
            for arm in ARMS
            for seed in SEEDS
        }
    return means, trained


def read_public():
    public = load(PUBLIC / "split.json")
    template = load(PUBLIC / "template.json")
    if public["unit"] != "nm" or public["representation"] != "CA" or public["version"] != "A1.v1":
        raise ValueError("unexpected representation")
    cases = []
    for case, row in zip(public["cases"], template, strict=True):
        if case["id"] != row["id"] or case["target"] != row["condition"]:
            raise ValueError("template mismatch")
        fields = ["id", "sequence", "task", "target"]
        if case["task"] == "discovery":
            fields.extend(["a_nm", "residue_ids"])
        elif case["task"] != "path":
            raise ValueError("unknown task")
        cases.append({k: case[k] for k in fields})
    if len(cases) != 18 or len({r["id"] for r in cases}) != 18:
        raise ValueError("incomplete public cases")
    return cases


def generate(a, sequence, ids, w, seed):
    if a.shape != (len(ids), 3) or not np.isfinite(a).all() or not len(ids):
        raise ValueError("shape")
    if ids[0] < 1 or ids[-1] > len(sequence) or np.any(np.diff(ids) <= 0):
        raise ValueError("mapping")
    segments = np.split(np.arange(len(ids)), np.flatnonzero(np.diff(ids) != 1) + 1)
    noise = np.random.default_rng(seed + 10000).normal(size=(model.N, len(a), 3))
    result = np.empty_like(noise)
    for idx in segments:
        if len(idx) < 3:
            raise ValueError("short_segment")
        seq = "".join(sequence[j - 1] for j in ids[idx])
        features = model.encode(a[idx], seq)
        mean, second = np.split(features @ w, 2, axis=1)
        delta = mean + np.sqrt(np.maximum(second - mean**2, 0)) * noise[:, idx]
        result[:, idx] = model.project(a[idx], delta)
    return result


def choose(a, ids, samples):
    i, j = np.triu_indices(len(a), 1)
    sep = ids[j] - ids[i]
    local = sep == 1
    inside = (i >= 3) & (j < len(a) - 3) & (sep >= 4)
    d = np.linalg.norm(a[i] - a[j], axis=1)
    best, idx, valid = -1, None, 0
    for k, x in enumerate(samples):
        r = np.linalg.norm(x[i] - x[j], axis=1)
        if not (
            np.isfinite(r).all()
            and ((r[local] >= 0.27) & (r[local] <= 0.46)).all()
            and (r[~local] > 0.25).all()
        ):
            continue
        valid += 1
        count = int(
            np.count_nonzero(inside & (((d < 0.77) & (r > 0.83)) | ((d > 0.83) & (r < 0.77))))
        )
        if count > best:
            best, idx = count, k
    return (idx if best >= 3 else None), best, valid


def attempt(case, w, seed, trained):
    start, cpu = perf_counter(), process_time()
    seq = case["sequence"]
    sequence_hash = hashlib.sha256(seq.encode()).hexdigest()
    overlap = trained.get(sequence_hash, "")
    prediction = None
    idx, count, valid, attempted = None, None, None, 0
    failure = 0
    missing = cuts = None
    if case["task"] == "path":
        reason = "path_training_overlap" if overlap else "path_different_protocol"
    elif overlap:
        reason = "training_overlap"
    else:
        ids = np.asarray(case["residue_ids"], int)
        missing = len(seq) - len(ids)
        cuts = int(np.count_nonzero(np.diff(ids) != 1))
        a = np.asarray(case["a_nm"], float)
        try:
            sample = generate(a, seq, ids, w, seed)
            attempted = len(sample)
            idx, count, valid = choose(a, ids, sample)
            if idx is not None:
                prediction = sample[idx].round(8).tolist()
                reason = "submitted"
            else:
                reason = "insufficient_changes" if valid else "geometry"
        except ValueError as exc:
            reason = "input_error_" + str(exc)
            failure = 1
    size = len(encode(prediction).encode())
    cost = dict(
        wall_s=perf_counter() - start,
        cpu_core_s=process_time() - cpu,
        gpu_device_s=0.0,
        failures=failure,
        storage_bytes=size,
        amount=None,
        currency=None,
    )
    identity = dict(id=case["id"], condition=case["target"])
    row = dict(**identity, prediction_nm=prediction, cost=cost)
    audit = dict(
        **identity,
        task=case["task"],
        sequence_hash=sequence_hash,
        training_overlap=overlap,
        missing=missing,
        chain_breaks=cuts,
        sampled=attempted,
        valid=valid,
        max_changes=count,
        index=idx,
        status=reason,
        condition_response_modeled=0,
        **cost,
    )
    return row, audit


def run(out):
    start, cpu = perf_counter(), process_time()
    out.mkdir(exist_ok=False, parents=True)
    sub = out / "submissions"
    sub.mkdir()
    before = inputs()
    means, trained = models()
    public = read_public()
    dump(out / "training_hashes.json", sorted(trained))
    logs = []
    for (arm, seed), w in means.items():
        results = []
        for case in public:
            row, audit = attempt(case, w, seed, trained)
            results.append(row)
            logs.append(dict(arm=arm, seed=seed, **audit))
        dump(sub / f"{arm}_{seed}.json", results)
    with (out / "audit.csv").open("x") as f:
        writer = csv.DictWriter(f, fieldnames=list(logs[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(logs)
    if before != inputs():
        raise ValueError("source drift")
    outputs = {str(p.relative_to(out)): digest(p) for p in sorted(out.rglob("*")) if p.is_file()}
    dump(
        out / "manifest.json",
        dict(
            inputs=before,
            files=outputs,
            created=datetime.now().astimezone().isoformat(),
            python=platform.python_version(),
            numpy=np.__version__,
            system=platform.platform(),
            wall_s=perf_counter() - start,
            cpu_core_s=process_time() - cpu,
            bytes_before_manifest=sum(p.stat().st_size for p in out.rglob("*") if p.is_file()),
        ),
    )


def verify(out):
    meta = load(out / "manifest.json")
    if inputs() != meta["inputs"]:
        raise ValueError("changed input")
    for name, expected in meta["files"].items():
        if digest(out / name) != expected:
            raise ValueError("changed submission")
    template = load(PUBLIC / "template.json")
    public = read_public()
    with (out / "audit.csv").open() as f:
        audit = {(r["arm"], int(r["seed"]), r["id"]): r for r in csv.DictReader(f)}
    for arm in ARMS:
        for seed in SEEDS:
            results = load(out / "submissions" / f"{arm}_{seed}.json")
            for case, ref, row in zip(public, template, results, strict=True):
                if (
                    set(row) != set(ref)
                    or set(row["cost"]) != set(ref["cost"])
                    or row["condition"] != ref["condition"]
                    or row["id"] != ref["id"]
                ):
                    raise ValueError("bad submission row")
                logged = audit[arm, seed, case["id"]]
                if row["prediction_nm"] is None:
                    if logged["status"] == "submitted":
                        raise ValueError("missing coordinate")
                else:
                    if case["task"] != "discovery" or logged["training_overlap"]:
                        raise ValueError("invalid prediction scope")
                    a = np.array(case["a_nm"])
                    x = np.asarray(row["prediction_nm"])
                    if a.shape != x.shape or choose(a, np.array(case["residue_ids"]), [x])[0] != 0:
                        raise ValueError("invalid geometry")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "verify"))
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    (run if args.action == "run" else verify)(args.dest)
