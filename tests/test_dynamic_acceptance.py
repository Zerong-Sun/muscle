"""Independent checks for the A3/A4 release. All inputs are public."""

import json
import shutil
import subprocess
import sys

import numpy as np
import pytest

from molecular_dynamics.database.frontier.a4.v1.prepare import HERE, rows
from molecular_dynamics.database.frontier.a4.v1.validation import isolate

A3 = HERE.parents[1] / "a3/v1"


def test_absent_experiment_files_reproduce_frozen_predictions(tmp_path):
    pytest.importorskip("scipy")
    src = tmp_path / "panel"
    for file in (
        "inputs/guinier.csv",
        "nmr/sources/hsqc.csv",
        "nmr/freeze.py",
        "predict.py",
        "extract.py",
        "score.py",
        "forward.py",
    ):
        target = src / file
        target.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(A3 / file, target)
    assert not (src / "inputs/efficiency.csv").exists()
    assert not (src / "nmr/sources/peaks.csv").exists()
    subprocess.run(
        [
            sys.executable,
            "-I",
            "-B",
            "-c",
            """
from pathlib import Path
import sys
sys.path.insert(0,str(Path.cwd()))
from panel import predict
from panel.nmr import freeze
predict.predict(Path("fret"))
freeze.freeze(Path("nmr"))
""",
        ],
        cwd=tmp_path,
        check=True,
    )
    for name, base in [("fret", A3), ("nmr", A3 / "nmr")]:
        release = base / "results/2026-12-29/run-01"
        for file in (
            ["predictions.csv"]
            if name == "nmr"
            else ["predictions.csv", "weights.csv", "distances.csv"]
        ):
            original = rows(release / file)
            rebuilt = rows(tmp_path / name / file)
            for a, b in zip(original, rebuilt, strict=True):
                assert a.keys() == b.keys()
                for field, v in a.items():
                    if v != b[field]:
                        assert float(b[field]) == pytest.approx(float(v), abs=1e-8, rel=0)
        if name == "nmr":
            choice = json.loads((tmp_path / name / "lock.json").read_text())
            assert choice["largest_predicted_separation_K"] == 288
        else:
            assert json.loads((tmp_path / name / "choice.json").read_text())["priority"] == "N01"


def test_independent_nmr_extrema():
    pytest.importorskip("scipy")
    from molecular_dynamics.database.frontier.a3.v1.validation import nmr_lp

    # A fixed peak scale and a fixed first population imply the second population.
    box = np.array([[0.5, 0.5], [0.1, 0.9]])
    y = np.array([[10.0], [16.0]])
    for sign in (-1, 1):
        solution = nmr_lp.solve(box, y, 0, 1, sign)
        assert solution == pytest.approx([0.5, 0.8])
    assert nmr_lp.solve(box, np.array([[10.0], [20.0]]), 0) is None
    with pytest.raises(ValueError):
        nmr_lp.solve(box, np.array([[10.0], [np.nan]]), 1)


def test_no_single_deletion_restores_nmr_fit():
    pytest.importorskip("scipy")
    from molecular_dynamics.database.frontier.a3.v1.validation import nmr_lp

    data = nmr_lp.execute(A3 / "results/2026-12-29/acceptance-01", True)
    dropped = [r for r in data if r["omitted"] != "none"]
    assert len(dropped) == 9 and all(not r["compatible_at_2px"] for r in dropped)
    assert min(r["min_width_px"] for r in dropped) == pytest.approx(5.50911, abs=2e-5)


def test_score_files_never_in_model_stage():
    ledger = rows(HERE / "inputs/simulations.csv")
    stages = isolate.split_refs(ledger)
    assert not (stages["screen"] & stages["review"])
    assert set.union(*stages.values()) == {r["key"] for r in ledger}
    assert "score.npz" not in isolate.FIT
    with pytest.raises(ValueError, match="repeated"):
        isolate.split_refs(ledger + [ledger[0]])
    with pytest.raises(ValueError, match="budget"):
        isolate.split_refs(ledger[:-1])


def test_replay_rejects_mutated_forecast_before_scoring(tmp_path, monkeypatch):
    calls = []
    real_worker = isolate.worker

    def mutate(work, stage, code):
        calls.append(stage)
        assert not (work / "panel/inputs/score.npz").exists()
        elapsed = real_worker(work, stage, code)
        (work / "predictions.json").write_text("[]")
        return elapsed

    monkeypatch.setattr(isolate, "worker", mutate)
    with pytest.raises(ValueError, match="Reproduction differs"):
        isolate.isolated(tmp_path)
    assert calls == ["predict"]
    assert not (tmp_path / "screen").exists()


def test_full_timing_replay_checks_every_bin():
    pytest.importorskip("scipy")
    from molecular_dynamics.database.frontier.a3.v1.validation import timing

    data = timing.p.read(A3 / "results/2026-12-29/acceptance-01/costs.csv")
    timing.verify(data)
    with pytest.raises(ValueError, match="paired"):
        timing.verify(data[:-1])
    data[-1]["from_15_nm"] = 2.0
    with pytest.raises(AssertionError):
        timing.verify(data)


def test_two_level_paired_results_match_archive():
    from molecular_dynamics.database.frontier.a4.v1.validation import paired

    out = HERE / "results/2026-12-29/acceptance-01/paired_velocity.csv"
    assert paired.report() == out.read_text()
    table = rows(out)
    assert len(table) == 40
    assert {row["both_upper_nonpositive"] for row in table} == {"False"}
    by_axis = {
        "velocity": 256,
        "family": 64,
        "topology": 64,
        "post_cutoff": 65536,
        "temperature": 65536,
    }
    for axis, n in by_axis.items():
        subset = [row for row in table if row["axis"] == axis]
        assert len(subset) == 8
        assert {int(row["draws"]) for row in subset} == {n}
    contact = [r for r in table if r["axis"] == "post_cutoff" and r["metric"] == "contact_mae"]
    assert len(contact) == 4 and all(float(r["lo"]) < 0 < float(r["hi"]) for r in contact)


def test_missing_reference_is_not_silently_excluded():
    from molecular_dynamics.database.frontier.a4.v1.validation import paired

    scores = paired.read("scores.csv")
    missing = next(r for r in scores if r["velocity"] == "31902" and r["temperature_K"] == "320")
    with pytest.raises(ValueError, match="unpaired"):
        list(paired.analyze([r for r in scores if r is not missing], "post_cutoff"))
    with pytest.raises(ValueError, match="incorrect reference"):
        list(
            paired.analyze(
                [r for r in scores if r["domain"] != missing["domain"] or r["velocity"] != "31902"],
                "post_cutoff",
            )
        )
