"""Rebuild the released A4 evaluation with disjoint files in three fresh interpreters."""

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

from .. import evaluate, run
from ..prepare import HERE, rows, save, sha

RELEASE = HERE / "results/2026-12-29/run-01"
FIT = {
    "accessions.csv",
    "alignment.csv",
    "panel.csv",
    "simulations.csv",
    "fit.npz",
    "starts.npz",
    "esm.npz",
}
# Workers receive only the listed local modules and inputs. No research paths or reference
# arrays are passed to the model, and the first reviewer has no second-velocity arrays.
PREFIX = """
import sys, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path.cwd()))
from panel.prepare import save
"""
FIT_WORKER = (
    PREFIX
    + """
from panel import groups,models
train,index,_,ledger,alignment=groups.audit()
starts,esm,fit=groups.load_features(train,ledger)
weights,predictions,_=models.generate(index,alignment,starts,esm,fit)
for file,data in [('weights',weights),('predictions',predictions),('index',index)]:
    Path(file+'.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\\n')
save(Path('groups.csv'),index)
"""
)
SCORE_WORKER = (
    PREFIX
    + """
from panel import evaluate
second=sys.argv[1]=='review'
index=json.loads(Path('index.json').read_text())
pred=json.loads(Path('predictions.json').read_text())
with np.load('starts.npz',allow_pickle=False) as s, np.load('refs.npz',allow_pickle=False) as refs:
    starts={k:s[k].astype(float) for k in s.files}
    data,_=evaluate.evaluate(index,pred,starts,refs,second)
if not second:
    save(Path('screen.csv'),evaluate.shortlist(data))
Path('scores.json').write_text(json.dumps(data,allow_nan=False))
"""
)


def worker(root, stage, code):
    for mod in ("models", "prepare", "groups" if stage == "predict" else "evaluate"):
        shutil.copyfile(HERE / f"{mod}.py", root / f"panel/{mod}.py")
    started = time.perf_counter()
    subprocess.run([sys.executable, "-I", "-B", "-c", code, stage], cwd=root, check=True)
    return round(time.perf_counter() - started, 6)


def split_refs(ledger):
    groups = {"predict": set(), "screen": set(), "review": set()}
    for r in ledger:
        stage = {"fit": "predict", "velocity": "screen", "external": "screen"}.get(r["role"])
        if stage is None:
            raise ValueError("unknown role")
        if r["role"] == "external" and int(r["seed"]) == 31902:
            stage = "review"
        if any(r["key"] in s for s in groups.values()):
            raise ValueError("reference repeated across stages")
        groups[stage].add(r["key"])
    if [len(g) for g in groups.values()] != [5, 13, 8]:
        raise ValueError("wrong stage budget")
    return groups


def isolated(root):
    manifest = json.loads((RELEASE / "freeze.json").read_text())
    audit = json.loads((RELEASE / "audit.json").read_text())
    if manifest["scripts"] != run.source_hashes():
        raise ValueError("unrecognized analysis code")
    inputs = HERE / "inputs"
    checks = manifest["input_hashes"]
    run.check(inputs, {p: checks[p] for p in FIT})
    keys = split_refs(rows(inputs / "simulations.csv"))
    model = root / "predict"
    copy = model / "panel/inputs"
    copy.mkdir(parents=True)
    for file in FIT:
        shutil.copyfile(inputs / file, copy / file)
    elapsed = {"predict": worker(model, "predict", FIT_WORKER)}
    for name in ("weights.json", "predictions.json", "groups.csv"):
        if sha(model / name) != manifest["files"][name]:
            raise ValueError(f"Reproduction differs: {name}")
    signatures = {k: sha(model / k) for k in ("index.json", "predictions.json")}
    run.check(inputs, {"score.npz": checks["score.npz"]})
    results = {}
    for stage in ("screen", "review"):
        work = root / stage
        (work / "panel").mkdir(parents=True)
        for file in signatures:
            shutil.copyfile(model / file, work / file)
        run.check(work, signatures)
        shutil.copyfile(inputs / "starts.npz", work / "starts.npz")
        with np.load(inputs / "score.npz", allow_pickle=False) as ref:
            if set(ref.files) != keys["screen"] | keys["review"]:
                raise ValueError("unexpected scoring references")
            np.savez(work / "refs.npz", **{k: ref[k] for k in sorted(keys[stage])})
        elapsed[stage] = worker(work, stage, SCORE_WORKER)
        run.check(work, signatures)
        results[stage] = json.loads((work / "scores.json").read_text())
        if stage == "screen":
            run.check(work, {"screen.csv": audit["files"]["screen.csv"]})
    first, second = results["screen"], results["review"]
    save(root / "scores.csv", first + second)
    save(root / "review.csv", evaluate.confirm(evaluate.shortlist(first), first, second))
    run.check(root, {n: audit["files"][n] for n in ("scores.csv", "review.csv")})
    records = {
        "script": sha(Path(__file__)),
        "frozen": sha(RELEASE / "freeze.json"),
        "inputs_to_predictor": sorted(FIT),
        "runs": {k: len(s) for k, s in keys.items()},
        "matches": {
            name: sha(path / name)
            for name, path in [
                ("groups.csv", model),
                ("weights.json", model),
                ("predictions.json", model),
                ("screen.csv", root / "screen"),
                ("scores.csv", root),
                ("review.csv", root),
            ]
        },
        "n_first": len(first),
        "n_second": len(second),
    }
    return records, elapsed


def replay():
    with tempfile.TemporaryDirectory() as d:
        return isolated(Path(d))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    evidence, wall = replay()
    if args.verify:
        if json.loads(args.output.read_text())["evidence"] != evidence:
            raise ValueError("different isolated replay")
    else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        run.dump(args.output, dict(evidence=evidence, process_wall_s=wall))
    print(json.dumps(evidence["runs"]))
