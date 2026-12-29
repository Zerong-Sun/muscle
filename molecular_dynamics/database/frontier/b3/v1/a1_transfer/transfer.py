"""Make A1 v1 public-format receipts. No score, panel, or reviewer import."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
B3 = HERE.parent
A1 = HERE.parents[2] / "a1/v1"
for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
sys.path.insert(0, str(B3))
sys.path.insert(0, str(A1))

import numpy as np  # noqa: E402
from model import STEPS, Geometry  # noqa: E402
from policy import ARMS, ROUNDS, SEEDS  # noqa: E402
from readback import decode, nominations, read, verify  # noqa: E402
from scoring import validate_submission  # noqa: E402
from search import FILES, digest, table  # noqa: E402


def checksum(data):
    return hashlib.sha256(data).hexdigest()


def encode(value):
    # A1 v1 benchmark.freeze wire format. training_hashes is intentionally undeclared.
    return (
        json.dumps(
            value, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":")
        )
        + "\n"
    ).encode()


def dump(path, value):
    with path.open("xb") as stream:
        stream.write(encode(value))
    path.chmod(0o444)


def sources():
    return {
        os.path.relpath(p, HERE): digest(p)
        for p in [
            Path(__file__).resolve(),
            A1 / "scoring.py",
            B3 / "readback.py",
            *(B3 / f for f in FILES),
        ]
    }


def prepare(split, public):
    # No target information, sequence, path tasks or A1 identifiers in the worker.
    tasks = []
    for i, case in enumerate(split["cases"]):
        slot = f"q{i:04}"
        task = dict(slot=slot, id=str(case["id"]), task=case["task"], status="path_abstain")
        if case["task"] == "discovery":
            try:
                a = np.asarray(case["a_nm"], dtype=np.float64)
                g = Geometry(a)
                if not g.features(a)[0]:
                    raise ValueError("initial geometry")
            except (ValueError, TypeError, np.linalg.LinAlgError) as exc:
                task["status"] = f"input_rejected: {exc}"
            else:
                np.save(public / (slot + ".npy"), a, allow_pickle=False)
                task["status"] = "searched"
        elif case["task"] != "path":
            raise ValueError("unrecognized task")
        tasks.append(task)
    return tasks


def recover(job, bundle, evidence, offers):
    a, xyz, nodes, *_ = bundle
    passing = []
    count = 0
    for k, pair, other in nominations(nodes, xyz):
        flags = [nodes[i]["gate"] for i in pair]
        held = all(x == "pass" for x in flags)
        count += held
        ready = max(k, min(other)) // 8 + 1 if held and other else None
        offers.append(
            dict(
                run=job,
                node=k,
                check1=pair[0],
                check2=pair[1],
                gate1=flags[0],
                gate2=flags[1],
                survived=int(held),
                first_other=min(other) if other else None,
                ready_round=ready,
            )
        )
        if ready:
            passing.append((ready, k, *pair, min(other)))
    chosen = None
    prediction = None
    if passing:
        # First completed round, then earliest exploration slot in that round's evidence.
        ready, k, c1, c2, j = min(passing)
        chosen = dict(ready=ready, nodes=[k, c1, c2, j])
        prediction = xyz[k, -1].tolist()
        subset = xyz[chosen["nodes"], -3:]
        evidence[job] = np.rint((subset - a) * 10000).astype(np.int16)
    return prediction, chosen, count


def experiment(stage, out, records):
    public, run = stage / "public", stage / "result"
    if not any(p["status"] == "searched" for p in records):
        return {}
    for name in FILES:
        shutil.copyfile(B3 / name, stage / name)
    subprocess.run(
        ["/usr/bin/python3", "-B", "search.py", "public", "result"], check=True, cwd=stage
    )
    lock = run / "freeze.json"
    stages = verify(run, public, digest(lock))
    for name in ("freeze.json", "costs.csv", "rounds.csv"):
        shutil.copyfile(run / name, out / name)
    (out / "segments.csv.gz").write_bytes(
        gzip.compress((run / "segments.csv").read_bytes(), mtime=0)
    )
    calls, evidence, offers = {}, {}, []
    for row in read(run / "costs.csv"):
        job = row["run"]
        prediction, chosen, held = recover(job, decode(run, public, stages[job]), evidence, offers)
        calls[job] = {
            "prediction": prediction,
            "chosen": chosen,
            "held": held,
            "cost": dict(
                wall_s=float(row["wall_s"]),
                cpu_core_s=float(row["cpu_s"]),
                gpu_device_s=0,
                storage_bytes=int(row["bytes"]),
                failures=0,
                amount=None,
                currency=None,
            ),
        }
    if offers:
        table(out / "nominations.csv", offers)
    if evidence:
        np.savez_compressed(out / "witnesses.npz", **evidence)
    return calls


def publish(out, split, split_sha, tasks, calls):
    receipts, decisions = [], []
    (out / "frozen").mkdir()
    for arm, seed in product(ARMS, SEEDS):
        rows = []
        for i, case in enumerate(split["cases"]):
            task = tasks[i]
            job = f"{task['slot']}_{seed}_{arm}"
            decision = dict(
                run=job,
                status=task["status"],
                held=None,
                ready=None,
                nominee=None,
                challenge1=None,
                challenge2=None,
                witness=None,
            )
            cost = dict.fromkeys(split["cost_fields"])
            prediction = None
            if task["status"] == "searched":
                pred = calls[job]
                prediction, cost = pred["prediction"], pred["cost"]
                decision["held"] = pred["held"]
                decision["status"] = "abstain"
                if pred["chosen"]:
                    k, c1, c2, j = pred["chosen"]["nodes"]
                    decision.update(
                        status="submitted",
                        ready=pred["chosen"]["ready"],
                        nominee=k,
                        challenge1=c1,
                        challenge2=c2,
                        witness=j,
                    )
            decisions.append(decision)
            rows.append(
                dict(id=case["id"], condition=case["target"], prediction_nm=prediction, cost=cost)
            )
        validate_submission(split, rows)
        target = out / "frozen" / f"{arm}_{seed}.json"
        dump(target, dict(split_sha256=split_sha, predictions=rows, training_hashes=None))
        receipts.append(
            dict(
                arm=arm,
                seed=seed,
                file=target.name,
                sha256=digest(target),
                submitted=sum(r["prediction_nm"] is not None for r in rows),
            )
        )
    table(out / "receipts.csv", receipts)
    table(out / "decisions.csv", decisions)


def generate(path, out):
    start = time.perf_counter()
    tick = time.process_time()
    code = sources()
    raw = path.read_bytes()
    split = json.loads(raw)
    out.mkdir(parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory() as d:
        stage = Path(d)
        (stage / "public").mkdir()
        tasks = prepare(split, stage / "public")
        table(out / "tasks.csv", tasks)
        calls = experiment(stage, out, tasks)
    publish(out, split, checksum(raw), tasks, calls)
    if code != sources() or checksum(raw) != digest(path):
        raise ValueError("Code or public input changed while processing")
    files = {str(p.relative_to(out)): digest(p) for p in sorted(out.rglob("*")) if p.is_file()}
    dump(
        out / "manifest.json",
        dict(
            split_sha256=checksum(raw),
            sources=code,
            files=files,
            wall_s=time.perf_counter() - start,
            adapter_cpu_s=time.process_time() - tick,
            ended=time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        ),
    )


def replay(path, original):
    """Full CPU replay including SHA checks for the regenerated transient traces."""
    with tempfile.TemporaryDirectory() as scratch:
        rebuilt = Path(scratch) / "out"
        generate(path, rebuilt)
        check(path, rebuilt)
        for name in (
            "tasks.csv",
            "nominations.csv",
            "decisions.csv",
            "segments.csv.gz",
            "witnesses.npz",
        ):
            left, right = original / name, rebuilt / name
            if left.exists() != right.exists() or (left.exists() and digest(left) != digest(right)):
                raise ValueError(f"Changed recovery result in {name}")
        if (original / "rounds.csv").exists():

            def hashes(folder):
                return [(r["path"], r["sha256"]) for r in read(folder / "rounds.csv")]

            if hashes(original) != hashes(rebuilt):
                raise ValueError("Rebuilt trajectory hashes differ")
        print("Matched original decisions and regenerated transient trajectory hashes.")


def check(path, out):
    lock = json.loads((out / "manifest.json").read_bytes())
    if digest(path) != lock["split_sha256"] or lock["sources"] != sources():
        raise ValueError("Public split or source changed")
    for name, sha in lock["files"].items():
        if digest(out / name) != sha:
            raise ValueError(f"Changed archive: {name}")
    split = json.loads(path.read_bytes())
    with tempfile.TemporaryDirectory() as d:
        tasks = prepare(split, Path(d))
        if tasks != read(out / "tasks.csv"):
            raise ValueError("Changed admission")
        active = {p.name: digest(p) for p in Path(d).glob("*.npy")}
    expected = {f"{Path(p).stem}_{s}_{a}" for p in active for a, s in product(ARMS, SEEDS)}
    costs, nodes, offers = {}, {}, {}
    if active:
        log = json.loads((out / "freeze.json").read_bytes())
        if log["inputs"] != active or log["code"] != {f: digest(B3 / f) for f in FILES}:
            raise ValueError("Wrong search inputs")
        for name, sha in log["tables"].items():
            data = (
                gzip.decompress((out / (name + ".gz")).read_bytes())
                if name == "segments.csv"
                else (out / name).read_bytes()
            )
            if checksum(data) != sha:
                raise ValueError("Search ledger changed")
        costs = {r["run"]: r for r in read(out / "costs.csv")}
        if set(costs) != expected or any(
            int(r["steps"]) != ROUNDS * 8 * STEPS for r in costs.values()
        ):
            raise ValueError("Missing or incomplete trials")
        with gzip.open(out / "segments.csv.gz", "rt") as f:
            nodes = {(r["run"], int(r["id"])): r for r in csv.DictReader(f)}
        if (out / "nominations.csv").exists():
            for r in read(out / "nominations.csv"):
                if r["ready_round"]:
                    offers.setdefault(r["run"], []).append(
                        tuple(
                            int(r[k])
                            for k in ("ready_round", "node", "check1", "check2", "first_other")
                        )
                    )
    receipts = read(out / "receipts.csv")
    if [(r["arm"], int(r["seed"])) for r in receipts] != list(product(ARMS, SEEDS)):
        raise ValueError("Incomplete receipt list")
    for item in receipts:
        f = out / "frozen" / item["file"]
        pkg = json.loads(f.read_bytes())
        if (
            digest(f) != item["sha256"]
            or pkg["split_sha256"] != digest(path)
            or pkg["training_hashes"] is not None
            or encode(pkg) != f.read_bytes()
        ):
            raise ValueError("Bad freeze receipt")
        rows = pkg["predictions"]
        validate_submission(split, rows)
        for i, case in enumerate(split["cases"]):
            task, row = tasks[i], rows[i]
            job = f"{task['slot']}_{item['seed']}_{item['arm']}"
            pred = row["prediction_nm"]
            if row["id"] != case["id"] or (pred is not None) != (job in offers):
                raise ValueError("Unexpected submission or omission")
            if job in costs and row["cost"]["cpu_core_s"] != float(costs[job]["cpu_s"]):
                raise ValueError("Cost mismatch")
            if pred is None:
                continue
            _, k, c1, c2, j = min(offers[job])
            if nodes[job, k]["root"] == nodes[job, j]["root"] or any(
                int(nodes[job, q]["parent"]) != k for q in (c1, c2)
            ):
                raise ValueError("Dependent witness or detached challenge")
            g = Geometry(np.asarray(case["a_nm"], float))
            with np.load(out / "witnesses.npz", allow_pickle=False) as z:
                tails = g.a + z[job] / 10000
            np.testing.assert_array_equal(tails[0, -1], pred)
            if any(g.gate(tail, tails[0, -1]) != "pass" for tail in tails):
                raise ValueError("Missing independent support")
    print(
        "A1 public-only receipts checked",
        len(receipts),
        "trials",
        len(costs),
        "submitted",
        len(offers),
        "manifest",
        digest(out / "manifest.json"),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "verify", "replay"))
    parser.add_argument("split", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    if args.split.name != "split.json" or args.split.parent.name != "public":
        parser.error("Expected public/split.json")
    if args.action == "run":
        generate(args.split, args.out)
    check(args.split, args.out)
    if args.action == "replay":
        replay(args.split, args.out)
