"""Export same-condition score differences, without shipping the local training data."""

import csv
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
repo = here.parents[2]
sys.path.insert(0, str(here.parent))
import audit_condition_preferences as audit  # noqa: E402
import mac_training_baselines as base  # noqa: E402
import mac_training_embeddings as enc  # noqa: E402


def temperature_gate(rows):
    # Match alkali_weighting/validate.py:probs, slope penalty 1, intercept .25.
    pairs = Counter(r["pair"] for r in rows)
    papers = {r["paper"] for r in rows}
    counts = {p: len({r["pair"] for r in rows if r["paper"] == p}) for p in papers}
    w = np.array([1 / pairs[r["pair"]] / counts[r["paper"]] for r in rows])
    t = np.array([float(r["temperature"]) for r in rows])
    mu = np.average(t, weights=w)
    sd = np.sqrt(np.average((t - mu) ** 2, weights=w))
    x = np.column_stack([np.ones(len(w)), (t - mu) / sd])
    y = np.array([float(r["ESM"]) for r in rows])
    beta = np.zeros(2)
    reg = np.diag([0.25, 1.0])
    for _ in range(50):
        prob = 1 / (1 + np.exp(-x @ beta))
        grad = x.T @ (w * (prob - y)) + reg @ beta
        beta -= np.linalg.solve(x.T @ ((w * prob * (1 - prob))[:, None] * x) + reg, grad)
        if max(abs(grad)) < 1e-10:
            break
    return [float(beta[0] - beta[1] * mu / sd), float(beta[1] / sd)]


def main():
    root = repo / "outputs/alkali-mac-training"
    train = list(audit._read_inputs(root.parent)[0].values())
    assert len(train) == 62
    with (root / "views/constructs.csv").open() as f:
        chains = {r["construct_id"]: json.loads(r["chains_json"]) for r in csv.DictReader(f)}
    archive = np.load(root / "embeddings/esm2_150m.npz")
    cache = dict(zip(archive["sequence_sha256"].astype(str), archive["embeddings"], strict=True))
    parts = [chains[r["construct_id"]] for r in train]
    assert all(len(c) == 1 for c in parts)
    numeric, categories = zip(*(base.conditions(r) for r in train), strict=True)
    exposure = base.fold_transform(np.array(numeric), np.array(numeric), categories, categories)[0]

    def coefficients(data):
        values = np.asarray(data)
        state = base.fit_transform_state(values, None)
        design = base.transform(values, None, state)
        x = np.column_stack([exposure, design])
        coef, _, scale = base.fit_linear_parameters(
            x,
            np.array([base.label_interval(r) for r in train]),
            base.group_weights(train),
            "percent",
        )
        slopes = np.zeros(values.shape[1])
        slopes[state["keep"]] = coef[1 + exposure.shape[1] :] * scale / state["divisor"]
        assert np.allclose(
            (values - values[0]) @ slopes,
            (design - design[0]) @ coef[1 + exposure.shape[1] :] * scale,
            atol=1e-10,
        )
        return slopes

    seq = coefficients([base.sequence_features(c) for c in parts])
    aa = {
        a: float(
            seq
            @ base.sequence_features([dict(sequence=a, copy_number=1, chain_role="assayed_enzyme")])
        )
        for a in base.AMINO_ACIDS
    }
    # Length, role and copy intercepts are constant in every substitution contrast.
    motifs = dict(zip(base.LOCAL_MOTIFS, seq[-len(base.LOCAL_MOTIFS) :].tolist(), strict=True))
    esm = coefficients([cache[c[0]["sequence_sha256"]] for c in parts])
    with (repo / "evaluations/2026-12-25/alkali_weighting/folds.csv").open() as f:
        cases = [r for r in csv.DictReader(f) if r["mode"] == "paper" and r["disagree"] == "1"]
    assert len(cases) == 47
    data = dict(
        schema=1,
        amino=aa,
        motifs=motifs,
        esm=esm.tolist(),
        gate=temperature_gate(cases),
        checkpoint_sha256=enc.CHECKPOINTS["150m"].weights_sha256,
    )
    (here / "weights.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print("gate", data["gate"])


if __name__ == "__main__":
    main()
