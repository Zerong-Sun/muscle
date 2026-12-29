"""Read-only replay of the paired noise and external experiments on the archived machine."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

from ..v1.endpoints import probe
from ..v1.panel import check, sha
from . import contrast, correlated
from .endpoints import predict as anonymous
from .inference import TRANSFER
from .transfer import audit, fit, predict, score, velocity

D2 = Path(__file__).resolve().parent / "runs/2026-12-29-D1-002"


def same(actual, reference, files):
    check(actual, {k: sha(reference / k) for k in files})


def verify(tmp):
    e = TRANSFER
    anonymous.predict(tmp / "anonymous")
    probe.predict(tmp / "probe")
    same(tmp / "anonymous", anonymous.HERE / anonymous.ID, ["predictions.npz"])
    same(tmp / "probe", probe.HERE / "endpoints/2026-12-29-D1-B01", ["predictions.npz"])
    audit.audit(e, tmp / "crossed")
    same(tmp / "crossed", e / "audit", ["crossed.csv", "long_domains.csv"])
    # Training cannot see the external queries. Rebuild in an empty, independent directory.
    fit.fit(tmp / "fit")
    same(tmp / "fit", e / "fit", ["weights.npz", "loss.csv"])
    for mode in ["sequence", "start"]:
        predict.emit(
            tmp / "fit",
            e / "input/sequences.json",
            tmp / mode,
            e / "input/prepared.npz" if mode == "start" else None,
        )
        same(tmp / mode, e / mode, ["predictions.npz"])
        manifest = json.loads((e / mode / "freeze.json").read_text())
        check(e / mode, manifest["files"])
        check(e.parents[1], {"predict.py": manifest["code"]})
    # Evaluate sealed outputs, never allow training to read a score.
    receipt = json.loads((e / "receipt.json").read_text())
    check(e.parents[1], {"score.py": receipt["code"]})
    check(e / "results", receipt["files"])
    score.summary(e, tmp / "results")
    check(tmp / "results", receipt["files"])
    velocity.run(tmp, tmp / "velocity")
    same(tmp / "velocity", e / "velocity", ["predictions.npz"])
    velocity.evaluate(e / "velocity", tmp / "velocity")
    same(tmp / "velocity", e / "velocity", ["domains.csv", "scores.csv"])
    correlated.sample(tmp / "noise")
    same(tmp / "noise", D2, ["predictions.npz"])
    contrast.compare(D2, tmp / "noise/results")
    same(tmp / "noise/results", D2 / "results", [p.name for p in (D2 / "results").glob("*.csv")])
    print("D1-002 and E02 verification OK")


if __name__ == "__main__":
    with TemporaryDirectory() as target:
        verify(Path(target))
