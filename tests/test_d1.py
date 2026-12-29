"""Independent checks on the D1 frozen retrospective and leakage boundaries."""

import json
from collections import Counter

import numpy as np
import pytest

from molecular_dynamics.database.frontier.d1.replay_check import compare_outputs
from molecular_dynamics.database.frontier.d1.v1 import model, panel, review, score, train
from molecular_dynamics.database.frontier.internal import assess

RUN = panel.HERE / "runs/2026-12-29-D1-001"
FOLDS = json.loads((RUN / "split.json").read_text())


def test_ancestry_and_heldout_families():
    classes = {
        r["root_id"]: r
        for r in panel.read(panel.HERE / "classification.csv")
        if r["root_id"] != "villin"
    }
    assert panel.split(classes) == FOLDS
    assert FOLDS["2.60.40"]["test"] == ["1gcyA02", "1kwgA03"]
    assert Counter(d for f in FOLDS.values() for d in f["test"]) == Counter(classes.keys())
    for f in FOLDS.values():
        for k in ("topology", "superfamily", "sequence_sha256"):
            assert not {classes[d][k] for d in f["train"]} & {classes[d][k] for d in f["test"]}
    with np.load(RUN / "panel.npz") as z:
        assert not any("refs" in k or "weight" in k for k in z.files)
    with pytest.raises(ValueError):
        panel.split({**classes, "1kloA01": classes["1gcyA02"]})


@pytest.mark.parametrize(
    ("field", "bad"),
    [
        ("temperature_K", 450),
        ("coordinate_unit", "angstrom"),
        ("valid_structure", False),
        ("valid_population", True),
        ("frame_steps", [200, 168, 136, 104, 72]),
    ],
)
def test_mask_fails_closed(field, bad):
    r = dict(
        record_id="d",
        root_id="d",
        sequence_hash="h",
        kind="segment",
        temperature_K=320,
        force_field="ff14SB",
        solvent="OBC2",
        valid_structure=True,
        coordinate_unit="nm",
        valid_population=False,
        valid_force=False,
        valid_time=True,
        frame_steps=[72, 104, 136, 168, 200],
        timestep_ps=0.002,
        save_interval_ps=0.064,
    )
    panel.allowed(r, "d", "segment", "h")
    r[field] = bad
    with pytest.raises(ValueError):
        panel.allowed(r, "d", "segment", "h")


@pytest.mark.parametrize("flow", [False, True])
def test_proper_rigid_motion_and_domain_guard(flow):
    with np.load(RUN / "panel.npz") as z:
        a, x = train.query(z, "1ha8A00", False)
        y = z["1ha8A00_plain"]
        seq = str(z["1ha8A00_seq"])
    q = np.linalg.qr(np.random.default_rng(77).normal(size=(3, 3)))[0]
    assert np.linalg.det(q) > 0
    np.testing.assert_allclose(model.local(a @ q + 1, y @ q + 1), model.local(a, y), atol=1e-6)
    w, _ = model.fit([(x, model.local(a, y))], 17, flow)
    pred = model.generate(a, x, w, 17, flow)
    rotated = model.generate(a @ q + 1, model.encode(a @ q + 1, seq), w, 17, flow)
    np.testing.assert_allclose(rotated, pred @ q + 1, atol=1e-6)
    with pytest.raises(ValueError):
        model.encode(a, seq, temperature=450)


def test_refit_without_any_heldout_targets():
    """Remove the whole held-out family from the training view, then compare all fits."""
    with (
        np.load(RUN / "panel.npz") as z,
        np.load(RUN / "weights.npz") as w,
        np.load(RUN / "predictions.npz") as pred,
    ):
        query = {k: z[k] for k in z.files if k.endswith(("_seq", "_esm", "_A"))}
        for f, part in FOLDS.items():
            allowed = {k: z[k] for k in z.files if k.split("_")[0] in part["train"]}
            for r in panel.read(RUN / "jobs.csv"):
                if r["fold"] != f:
                    continue
                name, seed = r["label"], int(r["seed"])
                modes = r["method"]
                extra = r["second_batch"].split("|")
                examples = list(
                    train.examples(allowed, part["train"], r["arm"], extra, modes == "esm")
                )
                if int(r["updates"]):
                    assert int(r["updates"]) == 128
                    learned, _ = model.fit(examples, seed, modes == "flow")
                    np.testing.assert_allclose(learned, w[r["job"]], atol=1e-9)
                for d in part["test"]:
                    a, x = train.query(query, d, modes == "esm")
                    if modes == "copy":
                        xyz = np.tile(a, (32, 1, 1))
                    elif modes == "nearest":
                        xyz = model.neighbor(a, x, examples, seed)
                    else:
                        xyz = model.generate(a, x, learned, seed, modes == "flow")
                    np.testing.assert_allclose(xyz, pred[f"{d}__{name}__{seed}"], atol=1e-6)


def test_scores_against_project_evaluator():
    with np.load(panel.ARCHIVE) as z, np.load(RUN / "predictions.npz") as pred:
        for d in (d for f in FOLDS.values() for d in f["test"]):
            a, refs = z[d + "_initial"], z[d + "_refs"]
            for arm in panel.ARMS:
                xyz = pred[f"{d}__{arm}__17"].astype(float)
                metrics, _, _ = assess.evaluate(a, xyz, np.ones(len(xyz)), refs)
                values, floor, detail, _ = score.measure(a, xyz, refs)
                for i, k in enumerate(assess.PRIMARY):
                    assert values[:, i].mean() == pytest.approx(metrics[k])
                    assert floor[i] == pytest.approx(metrics["ref_" + k])
                assert detail["pass_all"] == metrics["pass_all"]
                with pytest.raises(ValueError):
                    score.measure(a, xyz[:-1], refs)


def test_budget_and_bootstrap(tmp_path):
    review.audit(RUN, tmp_path / "review")
    proof = json.loads((RUN / "review/manifest.json").read_text())
    replay = tmp_path / "review"
    rebuilt = json.loads((replay / "manifest.json").read_text())
    for key in ("source", "program"):
        assert proof[key] == rebuilt[key]
    compare_outputs(
        RUN / "review",
        replay,
        proof["files"],
        {
            "budgets.csv": {"expected_s", "prob_over"},
            "shared_seeds.csv": {"lo95", "hi95", "upper95"},
        },
        manifests={"manifest.json"},
    )
    rows = panel.read(RUN / "results/ablation.csv")
    actual = [float(r["acquisition_s"]) for r in rows if r["label"].endswith("-matched")]
    assert len(actual) == 3
    np.testing.assert_allclose(actual, actual[0], atol=1e-12)
    w = score.draws(FOLDS)
    np.testing.assert_allclose(w.sum(1), 1.0)
    np.testing.assert_allclose(
        w.reshape(len(w), 5, -1).sum(2).mean(0), [0.25, 0.25, 0.25, 0.125, 0.125], atol=0.008
    )


def test_refuse_modified_prediction_and_overwrite(tmp_path):
    from molecular_dynamics.database.frontier.d1.v1 import experiment

    with pytest.raises(FileExistsError):
        experiment.fit(tmp_path)
    (tmp_path / "predictions.npz").write_bytes(b"corrupt")
    panel.dump(
        tmp_path / "freeze.json", {"files": {"predictions.npz": panel.sha(RUN / "predictions.npz")}}
    )
    with pytest.raises(ValueError, match="changed input"):
        score.collect(tmp_path, tmp_path)
