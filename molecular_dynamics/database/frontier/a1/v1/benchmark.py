"""Prepare an A-only bundle, lock a submission, and score it on the reviewer side."""

import argparse
import base64
import csv
import json
import os
from collections import Counter
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from . import panel, scoring

HERE = Path(__file__).resolve().parent
FRONTIER = HERE.parents[1]
ROOT = FRONTIER.parents[2]
PATH_DATA = FRONTIER / "internal/results/conformations.npz"
COST = ["wall_s", "cpu_core_s", "gpu_device_s", "storage_bytes", "failures", "amount", "currency"]
EVIDENCE = ("manifest.json", "ca.json.gz")
SCRIPTS = (
    "scoring.py",
    "benchmark.py",
    "panel.py",
    "controls.py",
    "run.py",
    "copy_start.py",
    "exclusions.csv",
)


def encode(value):
    return (
        json.dumps(
            value, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":")
        )
        + "\n"
    ).encode()


def checksum(data):
    return sha256(data).hexdigest()


def save(path, data, mode=0o444):
    """Exclusive create. A rerun must go into a fresh directory."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with os.fdopen(os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, mode), "wb") as stream:
        stream.write(data)


def check_panel_overlap(manifest):
    with (HERE / "exclusions.csv").open() as stream:
        previous = list(csv.DictReader(stream))
    ids = {r["pdb"].upper() for r in previous}
    hashes = {r["structure_sha256"] for r in previous}
    if not ids or any(
        k.upper() in ids or v["sha256"] in hashes for k, v in manifest["sources"].items()
    ):
        raise ValueError("prior panel overlap")


def prepare(evidence):
    manifest, cache = panel._read(evidence)
    check_panel_overlap(manifest)
    cases, truth = [], {}
    panel_rows = panel.load_panel(evidence)
    strata = Counter((r["condition_relation"], r["kind"]) for r in panel_rows)
    if Counter(r["kind"] for r in panel_rows) != {"positive": 8, "control": 4} or not all(
        strata["same_dataset", k] for k in ("positive", "control")
    ):
        raise ValueError("need positive and negative shared-experiment examples")
    seen = set()
    for record in panel_rows:
        cid = record["id"]
        # Publish every observed site of A. Even B's missing-residue mask stays private.
        raw = cache[cid]["a"]
        cid = "A-" + checksum(raw["sequence"].encode())[:16]
        if raw["sequence"] in seen:
            raise ValueError("repeated sequence across blind tasks")
        seen.add(raw["sequence"])
        table = np.array(raw["ca_1e_4_nm"])
        sites = table[:, 0]
        xyz = table[:, 1:] / 1e4
        xyz -= xyz.mean(axis=0)
        idx = np.searchsorted(sites, record["residue_ids"])
        np.testing.assert_allclose(xyz[idx] - xyz[idx].mean(axis=0), record["a"], atol=1e-9)
        a, b = record["a"], record["b"]
        pairs = scoring.signature(a, b, record["residue_ids"])
        if not all(scoring.geometry(x, record["residue_ids"]) for x in (a, b)):
            raise ValueError("invalid experimental geometry")
        if (pairs.shape[1] >= scoring.MIN_PAIRS) != (record["kind"] == "positive"):
            raise ValueError("panel annotation does not match frozen contact rule")
        cases.append(
            dict(
                id=cid,
                task="discovery",
                sequence=raw["sequence"],
                residue_ids=sites.tolist(),
                a_nm=xyz.round(8).tolist(),
                initial=record["condition_a"].split(" | ")[0],
                target=record["condition_b"].split(" | ")[0],
            )
        )
        truth[cid] = dict(
            index=idx.tolist(),
            b=b.tolist(),
            pairs=pairs.tolist(),
            kind=record["kind"],
            relation=record["condition_relation"],
        )
    # Independent endpoint-visible development tasks, never taken from the blind panel.
    from ...a2.v1 import sources

    with np.load(PATH_DATA, allow_pickle=False) as archive:
        for key in sorted(k for k in archive if k.endswith("_refs")):
            domain = key.removesuffix("_refs")
            seq = sources._identity(domain)["sequence"]
            if seq in seen:
                raise ValueError("overlap between discovery and development")
            seen.add(seq)
            frames = archive[key][0].astype(float).round(8).tolist()
            villin = domain == "villin"
            cid = "path_" + domain
            cases.append(
                dict(
                    id=cid,
                    task="path",
                    sequence=seq,
                    a_nm=frames[0],
                    b_nm=frames[-1],
                    length=len(frames),
                    interval_ps=50 if villin else 0.2,
                    target="NVE_300K_initial_velocity" if villin else "Langevin_320K",
                )
            )
            truth[cid] = dict(frames=frames)
    if len(cases) != len(truth) or len(cases) != 18:
        raise ValueError("incomplete or duplicate tasks")
    return {
        "version": "A1.v1",
        "unit": "nm",
        "representation": "CA",
        "cost_fields": COST,
        "cases": sorted(cases, key=lambda c: c["id"]),
    }, truth


def template(split):
    return [
        dict(id=c["id"], condition=c["target"], prediction_nm=None, cost=dict.fromkeys(COST))
        for c in split["cases"]
    ]


def seal(out, evidence, key):
    from cryptography.fernet import Fernet

    split, truth = prepare(evidence)
    if out.exists() or key.exists() or key.resolve().is_relative_to(out.resolve()):
        raise ValueError("use a fresh run and a separate new key outside the run")
    public = encode(split)
    payload = dict(
        split_sha256=checksum(public),
        truth=truth,
        scripts={s: (HERE / s).read_text() for s in SCRIPTS},
        evidence={s: base64.b64encode((evidence / s).read_bytes()).decode() for s in EVIDENCE},
    )
    secret = Fernet.generate_key()
    sealed = Fernet(secret).encrypt(encode(payload))
    save(key, secret, 0o600)
    save(out / "answers.fernet", sealed)
    save(out / "public/split.json", public)
    save(out / "public/template.json", encode(template(split)))


def unlock(out, key):
    from cryptography.fernet import Fernet

    payload = json.loads(Fernet(key.read_bytes()).decrypt((out / "answers.fernet").read_bytes()))
    public = (out / "public/split.json").read_bytes()
    if checksum(public) != payload["split_sha256"] or any(
        payload["scripts"][s] != (HERE / s).read_text() for s in SCRIPTS
    ):
        raise ValueError("frozen input or evaluator changed")
    return json.loads(public), payload


def check_exposure(split, hashes):
    """Only exact matches can be ruled out from the submitted manifest."""
    if hashes is None:
        return "not_declared"
    if not isinstance(hashes, list) or not all(
        isinstance(h, str) and len(h) == 64 and set(h) <= set("0123456789abcdef") for h in hashes
    ):
        raise ValueError("expected a JSON list of sequence SHA-256 hashes")
    blind = {checksum(c["sequence"].encode()) for c in split["cases"] if c["task"] == "discovery"}
    if blind.intersection(hashes):
        raise ValueError("training overlap")
    return "no_declared_exact_overlap"


def freeze(out, submission, frozen, training_hashes=None):
    """The reviewer records this receipt before any access to hidden evidence."""
    public = (out / "public/split.json").read_bytes()
    rows = json.loads(submission.read_bytes())
    split = json.loads(public)
    scoring.validate_submission(split, rows)
    check_exposure(split, training_hashes)
    data = encode(
        dict(split_sha256=checksum(public), predictions=rows, training_hashes=training_hashes)
    )
    save(frozen, data)
    return checksum(data)


def score(out, key, frozen, receipt):
    data = frozen.read_bytes()
    if checksum(data) != receipt:
        raise ValueError("prediction changed")
    record = json.loads(data)
    split, payload = unlock(out, key)
    if record["split_sha256"] != payload["split_sha256"]:
        raise ValueError("different split")
    exposure = check_exposure(split, record["training_hashes"])
    report = scoring.evaluate(split, payload["truth"], record["predictions"])
    report["exposure"] = exposure
    return report


def selftest(out, key):
    """Reviewer-only positive controls are created in memory, never exported."""
    split, payload = unlock(out, key)
    truth = payload["truth"]
    checks = scoring.check_geometry()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name in EVIDENCE:
            save(folder / name, base64.b64decode(payload["evidence"][name]), 0o600)
        again, answers = prepare(folder)
        checks["public_rebuilt"] = encode(again) == encode(split)
        for cid, answer in answers.items():
            for k, v in answer.items():
                if k == "b":
                    np.testing.assert_allclose(v, truth[cid][k], atol=1e-9)
                elif v != truth[cid][k]:
                    raise ValueError("reconstructed truth changed")
        receipt = freeze(out, out / "public/template.json", folder / "frozen.json")
        empty = score(out, key, folder / "frozen.json", receipt)
        checks["abstain_in_denominator"] = empty["discovery"]["abstentions"] == 12
        try:
            score(out, key, folder / "frozen.json", "0" * 64)
        except ValueError as err:
            checks["receipt"] = str(err) == "prediction changed"
        else:
            checks["receipt"] = False
    ideal = template(split)
    copy_a = template(split)
    near_a = template(split)
    rng = np.random.default_rng(20261229)
    for case, row, copy, near in zip(split["cases"], ideal, copy_a, near_a, strict=True):
        ans = truth[row["id"]]
        if case["task"] == "path":
            row["prediction_nm"] = ans["frames"]
            continue
        a = np.array(case["a_nm"])
        copy["prediction_nm"] = a.tolist()
        near["prediction_nm"] = (a + rng.normal(0, 0.001, a.shape)).tolist()
        if ans["kind"] == "positive":
            a[ans["index"]] = ans["b"]
            row["prediction_nm"] = a.tolist()
    correct = scoring.evaluate(split, truth, ideal)
    checks["positive_recovery"] = correct["discovery"]["geometry_hits"] == 8
    checks["no_false_positive"] = correct["discovery"]["false_positives"] == 0
    checks["path_separate"] = correct["path"]["scored"] == 6 and all(
        x == 0 for x in correct["path"]["interior_mae_nm"].values()
    )
    for name, pred in (("all_copy", copy_a), ("all_near", near_a)):
        counts = scoring.evaluate(split, truth, pred)["discovery"]
        checks[name] = counts["geometry_hits"] == 0 and counts["false_positives"] == 4
    leaked = checksum(split["cases"][0]["sequence"].encode())
    try:
        check_exposure(split, [leaked])
    except ValueError as err:
        checks["training_leakage"] = str(err) == "training overlap"
    else:
        checks["training_leakage"] = False
    ideal[0]["condition"] = "wrong_condition"
    try:
        scoring.evaluate(split, truth, ideal)
    except ValueError as err:
        checks["wrong_condition"] = str(err) == "condition mismatch"
    else:
        checks["wrong_condition"] = False
    if not all(checks.values()):
        raise ValueError(f"failed controls: {[k for k, v in checks.items() if not v]}")
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    for name in ("freeze", "score", "verify"):
        cmd = commands.add_parser(name)
        cmd.add_argument("run", type=Path)
        if name == "freeze":
            cmd.add_argument("submission", type=Path)
            cmd.add_argument("--training-hashes", type=Path)
        else:
            cmd.add_argument("key", type=Path)
        if name != "verify":
            cmd.add_argument("frozen", type=Path)
        if name == "score":
            cmd.add_argument("receipt")
            cmd.add_argument("private_report", type=Path)
    args = parser.parse_args()
    if args.action == "freeze":
        training = json.loads(args.training_hashes.read_bytes()) if args.training_hashes else None
        print(freeze(args.run, args.submission, args.frozen, training))
    elif args.action == "verify":
        print(selftest(args.run, args.key))
    else:
        if args.private_report.resolve().is_relative_to((args.run / "public").resolve()):
            parser.error("reviewer report must remain private")
        report = score(args.run, args.key, args.frozen, args.receipt)
        save(args.private_report, encode(report), 0o600)
        print(json.dumps({k: v for k, v in report.items() if k != "rows"}))


if __name__ == "__main__":
    main()
