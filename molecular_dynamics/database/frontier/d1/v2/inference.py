"""Evidence-specific inference. No evaluator, hidden endpoint or reference trajectory is read."""

import json

import numpy as np

from ..v1 import panel
from .correlated import HERE, OLD
from .dynamics.predict import predict_exit
from .experimental import model as nmr
from .joint import model as wells
from .transfer.predict import DEVELOPMENT, predict

TRANSFER = HERE / "transfer/runs/2026-12-29-D1-E02"
EXPERIMENT = HERE / "joint/2026-12-29-D1-J01"
LOCAL = {"force_field": "ff14SB", "solvent": "OBC2", "unit": "nm"}


def empty():
    return dict(
        population=None,
        coordinates_nm=None,
        transition=None,
        equilibrium_valid=False,
        state_clock_valid=False,
    )


def protein(
    domain,
    sequence,
    kelvin,
    protocol,
    *,
    start=None,
    prefix=None,
    pair=None,
    stride=1,
    seed=17,
    arm="G2",
):
    """Replay a model on a registered test root. A prefix is a verified contiguous segment."""
    if (
        arm not in panel.ARMS
        or seed not in panel.SEEDS
        or protocol != {"force_field": "ff14SB", "solvent": "OBC2", "unit": "nm"}
    ):
        raise ValueError("unsupported arm, seed or physical protocol")
    if kelvin not in (320, 348):
        raise ValueError("unsupported temperature")
    result = empty()
    if domain in DEVELOPMENT:
        if start is None or kelvin != 320:
            raise ValueError("v1 cross-validation needs the 320 K prepared input")
        frozen = json.loads((OLD / "freeze.json").read_text())
        panel.check(
            OLD, {k: frozen["files"][k] for k in ("weights.npz", "split.json", "panel.npz")}
        )
        folds = json.loads((OLD / "split.json").read_text())
        fold = next(k for k, r in folds.items() if domain in r["test"])
        with np.load(OLD / "panel.npz") as p:
            if str(p[domain + "_seq"]) != sequence or not np.array_equal(start, p[domain + "_A"]):
                raise ValueError("mismatched query")
        key = f"{fold}__{arm}__{seed}"
        fit = OLD
    else:
        if prefix is not None:
            raise ValueError("no registered held-out transition fit")
        fit = TRANSFER / "fit"
        query = TRANSFER / "input/sequences.json"
        mode = "start" if start is not None else "sequence"
        meta = json.loads((TRANSFER / mode / "freeze.json").read_text())
        if (
            meta["sequences"] != panel.sha(query)
            or meta["fit"] != panel.sha(fit / "freeze.json")
            or json.loads(query.read_text()).get(domain) != sequence
        ):
            raise ValueError("unregistered external input")
        if start is not None:
            path = TRANSFER / "input/prepared.npz"
            with np.load(path) as starts:
                if panel.sha(path) != meta["prepared"] or not np.array_equal(starts[domain], start):
                    raise ValueError("wrong starting structure")
        panel.check(fit, json.loads((fit / "freeze.json").read_text())["files"])
        key = f"{arm}__{seed}"
    with np.load(fit / "weights.npz") as w:
        result["coordinates_nm"] = predict(sequence, kelvin, w[key], seed, start=start)
    if prefix is not None:
        if pair is None:
            raise ValueError("supply an observed pair")
        result["transition"] = predict_exit(domain, start, prefix, *pair, stride=stride, seed=seed)
    result.update(model=key, scope="local proposals" if start is not None else "template control")
    return result


def apparent_population(kelvin, protocol):
    """A protocol-specific diagnostic kept separate from equilibrium labels."""
    return dict(empty(), apparent=nmr.predict(kelvin, protocol))


def synthetic(condition, key="count/G4/1021", seed=1021):
    """The synthetic unit test has complete ground truth. Never use it for a protein."""
    path = EXPERIMENT / "models.json"
    freeze = json.loads((EXPERIMENT / "freeze.json").read_text())
    panel.check(EXPERIMENT, {"models.json": freeze["files"]["models.json"]})
    return wells.predict(json.loads(path.read_text())[key], condition, seed)
