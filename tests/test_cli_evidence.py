from __future__ import annotations

import json
import shutil
from pathlib import Path

from typer.testing import CliRunner

from muscle_p0.cli import app
from muscle_p0.evidence import write_evidence_index, write_supporting_evidence
from muscle_p0.io import load_jsonl, write_json, write_jsonl, write_yaml
from muscle_p0.models import BenchmarkCondition

runner = CliRunner()


def _gate_root(tmp_path: Path) -> Path:
    root = tmp_path / "gate-root"
    shutil.copytree(Path("p0/model_cards"), root / "p0/model_cards")
    shutil.copytree(Path("p0/adapters"), root / "p0/adapters")
    (root / "p0/evidence").mkdir(parents=True)
    write_json(
        root / "p0/evidence/benchmark-source-report.json",
        {"condition_count": 74, "by_source": {}, "by_task": {}},
    )
    return root


def test_registry_doctor_and_schema_cli(tmp_path: Path) -> None:
    validation = runner.invoke(app, ["registry", "validate", "--cards-dir", "p0/model_cards"])
    assert validation.exit_code == 0
    assert json.loads(validation.stdout)["card_count"] == 7

    schema_dir = tmp_path / "schemas"
    exported = runner.invoke(
        app, ["registry", "export-schema", "--output-dir", str(schema_dir)]
    )
    assert exported.exit_code == 0
    assert (schema_dir / "GateDecision.schema.json").exists()

    doctor = runner.invoke(app, ["doctor", "--root", "."])
    assert doctor.exit_code == 0
    assert len(json.loads(doctor.stdout)["adapters"]) == 7


def test_pilot_cli_rejects_missing_required_files(tmp_path: Path) -> None:
    missing = tmp_path / "missing.jsonl"
    output = tmp_path / "plan.jsonl"
    planned = runner.invoke(
        app, ["pilot", "plan", "--conditions", str(missing), "--output", str(output)]
    )
    assert planned.exit_code == 2
    assert "does not exist" in planned.output
    assert not output.exists()

    conditions = "p0/pilot/smoke-conditions.jsonl"
    for command in ("run", "resume"):
        executed = runner.invoke(
            app, ["pilot", command, "--conditions", conditions, "--plan", str(missing)]
        )
        assert executed.exit_code == 2
        assert "does not exist" in executed.output


def test_benchmark_pilot_resume_and_ledger_cli(tmp_path: Path) -> None:
    conditions = [
        value
        for value in load_jsonl(Path("p0/pilot/smoke-conditions.jsonl"), BenchmarkCondition)
        if isinstance(value, BenchmarkCondition) and value.task_type.value == "monomer"
    ][:1]
    conditions_path = tmp_path / "conditions.jsonl"
    write_jsonl(conditions_path, conditions)

    built_path = tmp_path / "built.jsonl"
    build_report = tmp_path / "build-report.json"
    built = runner.invoke(
        app,
        [
            "benchmark",
            "build",
            "--input",
            str(conditions_path),
            "--output",
            str(built_path),
            "--report",
            str(build_report),
        ],
    )
    assert built.exit_code == 0
    assert json.loads(built.stdout)["conditions"] == 1

    matrix_path = tmp_path / "matrix.yaml"
    write_yaml(
        matrix_path,
        {
            "models": ["rfd3"],
            "task_types": ["monomer"],
            "batch_sizes": [1],
            "seeds": [11],
            "cache_modes": ["cold"],
            "gpu_count": 1,
        },
    )
    plan_path = tmp_path / "plan.jsonl"
    planned = runner.invoke(
        app,
        [
            "pilot",
            "plan",
            "--conditions",
            str(conditions_path),
            "--matrix-path",
            str(matrix_path),
            "--output",
            str(plan_path),
        ],
    )
    assert planned.exit_code == 0
    assert json.loads(planned.stdout)["cases"] == 1

    runs_dir = tmp_path / "runs"
    ledger = tmp_path / "runs.jsonl"
    candidates = tmp_path / "candidates.jsonl"
    trajectories = tmp_path / "trajectories.jsonl"
    common = [
        "--plan",
        str(plan_path),
        "--conditions",
        str(conditions_path),
        "--runs-dir",
        str(runs_dir),
        "--ledger-path",
        str(ledger),
        "--candidates-path",
        str(candidates),
        "--trajectories-path",
        str(trajectories),
        "--mock",
    ]
    executed = runner.invoke(app, ["pilot", "run", *common])
    assert executed.exit_code == 0
    assert json.loads(executed.stdout)["executed"] == 1
    resumed = runner.invoke(app, ["pilot", "resume", *common])
    assert resumed.exit_code == 0
    assert json.loads(resumed.stdout)["executed"] == 0

    summary = tmp_path / "summary.json"
    parquet = tmp_path / "runs.parquet"
    ledger_result = runner.invoke(
        app,
        [
            "ledger",
            "summarize",
            "--runs",
            str(ledger),
            "--summary-path",
            str(summary),
            "--parquet-path",
            str(parquet),
        ],
    )
    assert ledger_result.exit_code == 0
    assert json.loads(ledger_result.stdout)["mock_run_count"] == 1


def test_gate_report_cli_generates_complete_hashed_evidence_pack(tmp_path: Path) -> None:
    root = _gate_root(tmp_path)
    result = runner.invoke(app, ["gate", "report", "--root", str(root)])
    assert result.exit_code == 2
    assert "Status: **FAIL**" in result.stdout
    evidence_dir = root / "p0/evidence"
    assert (evidence_dir / "gate-t.json").exists()
    assert (evidence_dir / "license-matrix.json").exists()
    index = json.loads((evidence_dir / "index.json").read_text())
    assert len(index["artifacts"]) >= 8
    assert all(item["path"] != "p0/evidence/index.json" for item in index["artifacts"])


def test_supporting_evidence_functions_are_repeatable(tmp_path: Path) -> None:
    root = _gate_root(tmp_path)
    first = write_supporting_evidence(root)
    second = write_supporting_evidence(root)
    assert [path.name for path in first] == [path.name for path in second]
    index_path = write_evidence_index(root)
    assert index_path.exists()
