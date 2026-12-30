"""Separate prediction and assessment, with immutable run IDs and SHA-256 receipts."""

import csv
import hashlib
import importlib
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
ROOT = BASE.parents[2]


def write(path, rows):
    rows = list(rows)
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def record(path, obj):
    with path.open("x") as f:
        json.dump(obj, f, sort_keys=True, indent=2)
        f.write("\n")


def bootstrap(values, seed=562):
    v = np.asarray(values)
    m = np.random.default_rng(seed).choice(v, (10000, len(v))).mean(1)
    return dict(mean=v.mean(), lo=np.quantile(m, 0.025), hi=np.quantile(m, 0.975))


def main():
    track, phase, name = sys.argv[1:]
    assert (
        track in "d2 d3 d4 e2 e3 e4".split() and Path(name).name == name and name not in (".", "..")
    )
    mod = importlib.import_module(track + ".v1.run")
    src = BASE / track / "v1"
    out = src / "results" / "2026-12-30" / name
    freeze = out / "freeze.json"
    t = time.perf_counter()
    p = time.process_time()

    def cost():
        return dict(wall_s=time.perf_counter() - t, cpu_s=time.process_time() - p)

    def hashes(paths):
        return {str(x.relative_to(ROOT)): digest(x) for x in paths}

    def files():
        return {x.name: digest(x) for x in out.iterdir() if x.is_file()}

    code = hashes([BASE / "study.py", src / "run.py", src / "PLAN.md"])
    if phase == "predict":
        out.mkdir(parents=True, exist_ok=False)
        inputs = mod.predict(out)
        record(
            freeze,
            dict(
                code=code,
                inputs=hashes(inputs),
                files=files(),
                python=platform.python_version(),
                numpy=np.__version__,
                host=platform.machine(),
                system=platform.system(),
                **cost(),
            ),
        )
    else:
        f = json.loads(freeze.read_text())
        if code != f["code"] or any(digest(out / k) != v for k, v in f["files"].items()):
            raise ValueError("Prediction or code changed")
        if phase == "score":
            if set(files()) != set(f["files"]) | {"freeze.json"}:
                raise ValueError("Use a fresh run")
            refs = mod.score(out)
            record(out / "receipt.json", dict(references=hashes(refs), files=files(), **cost()))
        elif phase == "verify":
            r = json.loads((out / "receipt.json").read_text())
            assert files() == {**r["files"], "receipt.json": digest(out / "receipt.json")}
            for k, v in {**f["inputs"], **r["references"]}.items():
                assert digest(ROOT / k) == v, k
            print(track, len(r["files"]), "files checked")
        else:
            raise ValueError(phase)


if __name__ == "__main__":
    sys.modules["study"] = sys.modules[__name__]
    main()
