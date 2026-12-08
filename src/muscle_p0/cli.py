from __future__ import annotations

import json
import platform
import shutil
import subprocess
from pathlib import Path
from typing import Annotated, Literal

import typer

from .adapters import adapter_doctor, load_adapter_spec, make_adapter
from .benchmark import (
    audit_benchmark,
    build_conditions,
    build_conditions_from_memory,
    freeze_benchmark,
    write_build_report,
)
from .evidence import write_evidence_index, write_supporting_evidence
from .gate import evaluate_gate, render_markdown, write_gate_outputs
from .io import load_jsonl, load_yaml, write_json, write_jsonl
from .ledger import write_ledger_outputs
from .materials import (
    acquisition_plan,
    checkpoint_inventory,
    fetch_material_code,
    validate_material_catalog,
)
from .models import BenchmarkCondition, GateDecision
from .pilot import expand_matrix, read_plan, run_plan, write_plan
from .preflight import load_runtime_profile, run_preflight
from .registry import export_schemas, load_cards, validate_registry
from .sources import fetch_git_sources, ingest_sources, load_source_specs, write_fetch_report

app = typer.Typer(help="Muscle P0 Teacher Readiness and Gate T tooling", no_args_is_help=True)
registry_app = typer.Typer(help="Model card and schema registry")
benchmark_app = typer.Typer(help="Benchmark v1 build, freeze and audit")
pilot_app = typer.Typer(help="Pilot planning and execution")
ledger_app = typer.Typer(help="Cost and throughput ledger")
gate_app = typer.Typer(help="Gate T evaluation and reporting")
materials_app = typer.Typer(help="Pinned model code and checkpoint acquisition catalog")
runtime_app = typer.Typer(help="GPU handoff profile and strict preflight checks")
app.add_typer(registry_app, name="registry")
app.add_typer(benchmark_app, name="benchmark")
app.add_typer(pilot_app, name="pilot")
app.add_typer(ledger_app, name="ledger")
app.add_typer(gate_app, name="gate")
app.add_typer(materials_app, name="materials")
app.add_typer(runtime_app, name="runtime")

PilotConditionsPath = Annotated[Path, typer.Option("--conditions", exists=True, dir_okay=False)]
PilotPlanPath = Annotated[Path, typer.Option("--plan", exists=True, dir_okay=False)]


def _root() -> Path:
    return Path.cwd()


def _print(value: object) -> None:
    typer.echo(json.dumps(value, indent=2, ensure_ascii=False, sort_keys=True, default=str))


@app.command()
def doctor(root: Annotated[Path, typer.Option()] = Path(".")) -> None:
    """Inspect the host and adapter freeze state without changing it."""
    root = root.resolve()
    cards_dir = root / "p0/model_cards"
    specs_dir = root / "p0/adapters"
    cards = load_cards(cards_dir)
    adapters = []
    for card in cards:
        spec_path = specs_dir / f"{card.model_name}.yaml"
        if not spec_path.exists():
            adapters.append(
                {"model_name": card.model_name, "ready": False, "issues": ["missing spec"]}
            )
            continue
        adapters.append(adapter_doctor(card, load_adapter_spec(spec_path)))
    nvidia = None
    if shutil.which("nvidia-smi"):
        result = subprocess.run(
            ["nvidia-smi", "--query-gpu=name,memory.total,driver_version", "--format=csv,noheader"],
            capture_output=True,
            text=True,
            check=False,
        )
        nvidia = result.stdout.strip() if result.returncode == 0 else result.stderr.strip()
    _print(
        {
            "platform": platform.platform(),
            "machine": platform.machine(),
            "python": platform.python_version(),
            "docker": shutil.which("docker"),
            "nvidia": nvidia,
            "registry": validate_registry(cards_dir),
            "adapters": adapters,
        }
    )


@materials_app.command("validate")
def materials_validate(
    catalog: Annotated[Path, typer.Option()] = Path("p0/materials/models.yaml"),
    cards_dir: Annotated[Path, typer.Option()] = Path("p0/model_cards"),
) -> None:
    """Validate pinned code/checkpoint metadata against model cards."""
    report = validate_material_catalog(catalog, cards_dir)
    _print(report)
    if not report["valid"]:
        raise typer.Exit(1)


@materials_app.command("plan")
def materials_plan(
    catalog: Annotated[Path, typer.Option()] = Path("p0/materials/models.yaml"),
) -> None:
    """Print checkpoint acquisition steps without downloading assets or secrets."""
    _print(acquisition_plan(catalog))


@materials_app.command("fetch-code")
def materials_fetch_code(
    catalog: Annotated[Path, typer.Option()] = Path("p0/materials/models.yaml"),
    cache_dir: Annotated[Path, typer.Option()] = Path("outputs/p0/model-code"),
    report: Annotated[Path, typer.Option()] = Path("outputs/p0/materials/code-fetch.json"),
) -> None:
    """Fetch every official repository at its exact reviewed Git revision."""
    fetched = fetch_material_code(catalog, cache_dir)
    write_json(report, {"models": fetched}, overwrite=True)
    _print({"models": fetched, "report": str(report)})


@materials_app.command("hash-checkpoint")
def materials_hash_checkpoint(
    path: Annotated[Path, typer.Option()],
    output: Annotated[Path | None, typer.Option()] = None,
) -> None:
    """Hash every checkpoint file and produce a deterministic aggregate digest."""
    report = checkpoint_inventory(path)
    if output is not None:
        write_json(output, report, overwrite=True)
    _print(report)


@runtime_app.command("profile-validate")
def runtime_profile_validate(
    profile: Annotated[Path, typer.Option()] = Path("p0/runtime/gpu-handoff.example.yaml"),
) -> None:
    """Validate the non-secret GPU handoff profile."""
    _print(load_runtime_profile(profile).model_dump(mode="json"))


@runtime_app.command("preflight")
def runtime_preflight(
    profile: Annotated[Path, typer.Option()],
    level: Annotated[Literal["repo", "host", "launch"], typer.Option()] = "repo",
    root: Annotated[Path, typer.Option()] = Path("."),
    output: Annotated[Path, typer.Option()] = Path("outputs/p0/runtime/preflight.json"),
) -> None:
    """Run repo-only, host, or strict launch readiness checks."""
    report = run_preflight(root, load_runtime_profile(profile), level)
    write_json(output, report, overwrite=True)
    _print(report)
    if report["status"] != "pass":
        raise typer.Exit(2)


@registry_app.command("validate")
def registry_validate(
    cards_dir: Annotated[Path, typer.Option()] = Path("p0/model_cards"),
) -> None:
    report = validate_registry(cards_dir)
    _print(report)
    if not report["valid"]:
        raise typer.Exit(1)


@registry_app.command("export-schema")
def registry_export_schema(
    output_dir: Annotated[Path, typer.Option()] = Path("p0/schemas"),
) -> None:
    _print({"outputs": [str(path) for path in export_schemas(output_dir)]})


@benchmark_app.command("build")
def benchmark_build(
    inputs: Annotated[list[Path], typer.Option("--input")],
    output: Annotated[Path, typer.Option()] = Path("outputs/p0/benchmark/conditions.jsonl"),
    report: Annotated[Path, typer.Option()] = Path("outputs/p0/benchmark/build-report.json"),
    maximum: Annotated[int, typer.Option()] = 2000,
    overwrite: Annotated[bool, typer.Option()] = False,
) -> None:
    conditions = build_conditions(inputs, maximum=maximum)
    write_jsonl(output, conditions, overwrite=overwrite)
    write_build_report(report, conditions)
    _print({"conditions": len(conditions), "output": str(output), "report": str(report)})


@benchmark_app.command("fetch")
def benchmark_fetch(
    sources_file: Annotated[Path, typer.Option()] = Path("p0/benchmarks/sources.yaml"),
    cache_dir: Annotated[Path, typer.Option()] = Path("outputs/p0/sources"),
    report: Annotated[Path, typer.Option()] = Path("outputs/p0/sources/fetch-report.json"),
) -> None:
    fetched = fetch_git_sources(load_source_specs(sources_file), cache_dir)
    write_fetch_report(report, fetched)
    _print({"fetched": fetched, "report": str(report)})


@benchmark_app.command("ingest")
def benchmark_ingest(
    sources_file: Annotated[Path, typer.Option()] = Path("p0/benchmarks/sources.yaml"),
    cache_dir: Annotated[Path, typer.Option()] = Path("outputs/p0/sources"),
    rcsb_manifest: Annotated[Path | None, typer.Option()] = None,
    output: Annotated[Path, typer.Option()] = Path("outputs/p0/benchmark/source-conditions.jsonl"),
    report: Annotated[Path, typer.Option()] = Path("outputs/p0/benchmark/source-report.json"),
    overwrite: Annotated[bool, typer.Option()] = False,
) -> None:
    conditions, snapshots = ingest_sources(
        load_source_specs(sources_file), cache_dir, rcsb_manifest
    )
    built = build_conditions_from_memory(conditions)
    write_jsonl(output, built, overwrite=overwrite)
    write_build_report(report, built, snapshots)
    _print(
        {
            "conditions": len(built),
            "snapshots": snapshots,
            "gate_minimum_met": len(built) >= 500,
            "output": str(output),
        }
    )


@benchmark_app.command("freeze")
def benchmark_freeze(
    conditions_path: Annotated[Path, typer.Option("--conditions")],
    age_recipient: Annotated[str, typer.Option(envvar="MUSCLE_HOLDOUT_AGE_RECIPIENT")],
    sealed_output: Annotated[Path, typer.Option()],
    holdout_uri: Annotated[str, typer.Option()],
    public_output: Annotated[Path, typer.Option()] = Path("p0/benchmarks/v1/public.jsonl"),
    manifest_output: Annotated[Path, typer.Option()] = Path("p0/benchmarks/v1/split-manifest.json"),
    sources_file: Annotated[Path, typer.Option()] = Path("p0/benchmarks/sources.yaml"),
    cards_dir: Annotated[Path, typer.Option()] = Path("p0/model_cards"),
) -> None:
    conditions = [
        value
        for value in load_jsonl(conditions_path, BenchmarkCondition)
        if isinstance(value, BenchmarkCondition)
    ]
    sources = load_yaml(sources_file) or {}
    snapshots = {
        item["name"]: item["snapshot"]
        for item in sources.get("sources", [])
        if item.get("snapshot")
    }
    cutoffs = [
        card.training_data_cutoff
        for card in load_cards(cards_dir)
        if card.training_data_cutoff is not None
    ]
    latest_training_cutoff = max(cutoffs) if cutoffs else None
    minimum_by_task = {
        str(key): int(value) for key, value in sources.get("minimum_by_task", {}).items()
    }
    manifest = freeze_benchmark(
        conditions,
        public_output=public_output,
        manifest_output=manifest_output,
        sealed_holdout_output=sealed_output,
        holdout_ciphertext_uri=holdout_uri,
        age_recipient=age_recipient,
        source_snapshots=snapshots,
        latest_training_cutoff=latest_training_cutoff,
        minimum_by_task=minimum_by_task,
    )
    _print(manifest.model_dump(mode="json"))


@benchmark_app.command("audit")
def benchmark_audit(
    public_path: Annotated[Path, typer.Option()] = Path("p0/benchmarks/v1/public.jsonl"),
    manifest_path: Annotated[Path, typer.Option()] = Path("p0/benchmarks/v1/split-manifest.json"),
) -> None:
    report = audit_benchmark(public_path, manifest_path)
    _print(report)
    if not report["valid"]:
        raise typer.Exit(1)


@pilot_app.command("plan")
def pilot_plan(
    conditions_path: PilotConditionsPath,
    cards_dir: Annotated[Path, typer.Option()] = Path("p0/model_cards"),
    matrix_path: Annotated[Path, typer.Option()] = Path("p0/pilot/matrix.yaml"),
    output: Annotated[Path, typer.Option()] = Path("outputs/p0/pilot/plan.jsonl"),
    gpu_count: Annotated[int | None, typer.Option(min=1)] = None,
) -> None:
    cards = load_cards(cards_dir)
    conditions = [
        value
        for value in load_jsonl(conditions_path, BenchmarkCondition)
        if isinstance(value, BenchmarkCondition)
    ]
    matrix = load_yaml(matrix_path)
    if gpu_count is not None:
        matrix["gpu_count"] = gpu_count
    cases = expand_matrix(cards, conditions, matrix)
    write_plan(output, cases)
    _print({"cases": len(cases), "output": str(output)})


def _execute_plan(
    plan_path: Path,
    conditions_path: Path,
    cards_dir: Path,
    specs_dir: Path,
    runs_dir: Path,
    ledger_path: Path,
    candidates_path: Path,
    trajectories_path: Path,
    mock: bool,
    resume: bool,
    max_retries: int,
    workers: int,
) -> None:
    cards = {card.model_name: card for card in load_cards(cards_dir)}
    conditions = {
        str(value.condition_id): value
        for value in load_jsonl(conditions_path, BenchmarkCondition)
        if isinstance(value, BenchmarkCondition)
    }
    adapters = {
        name: make_adapter(card, load_adapter_spec(specs_dir / f"{name}.yaml"), mock=mock)
        for name, card in cards.items()
    }
    records = run_plan(
        read_plan(plan_path),
        cards=cards,
        adapters=adapters,
        conditions=conditions,
        runs_dir=runs_dir,
        ledger_path=ledger_path,
        candidates_path=candidates_path,
        trajectories_path=trajectories_path,
        resume=resume,
        max_retries=max_retries,
        workers=workers,
    )
    _print({"executed": len(records), "ledger": str(ledger_path), "mock": mock})


@pilot_app.command("run")
def pilot_run(
    plan_path: PilotPlanPath,
    conditions_path: PilotConditionsPath,
    cards_dir: Annotated[Path, typer.Option()] = Path("p0/model_cards"),
    specs_dir: Annotated[Path, typer.Option()] = Path("p0/adapters"),
    runs_dir: Annotated[Path, typer.Option()] = Path("outputs/p0/pilot/runs"),
    ledger_path: Annotated[Path, typer.Option()] = Path("outputs/p0/pilot/runs.jsonl"),
    candidates_path: Annotated[Path, typer.Option()] = Path(
        "outputs/p0/pilot/candidates.jsonl"
    ),
    trajectories_path: Annotated[Path, typer.Option()] = Path(
        "outputs/p0/pilot/trajectories.jsonl"
    ),
    mock: Annotated[
        bool, typer.Option(help="Generate synthetic test evidence; never counts for Gate T")
    ] = False,
    max_retries: Annotated[int, typer.Option(min=0)] = 2,
    workers: Annotated[int, typer.Option(min=1)] = 1,
) -> None:
    _execute_plan(
        plan_path,
        conditions_path,
        cards_dir,
        specs_dir,
        runs_dir,
        ledger_path,
        candidates_path,
        trajectories_path,
        mock,
        False,
        max_retries,
        workers,
    )


@pilot_app.command("resume")
def pilot_resume(
    plan_path: PilotPlanPath,
    conditions_path: PilotConditionsPath,
    cards_dir: Annotated[Path, typer.Option()] = Path("p0/model_cards"),
    specs_dir: Annotated[Path, typer.Option()] = Path("p0/adapters"),
    runs_dir: Annotated[Path, typer.Option()] = Path("outputs/p0/pilot/runs"),
    ledger_path: Annotated[Path, typer.Option()] = Path("outputs/p0/pilot/runs.jsonl"),
    candidates_path: Annotated[Path, typer.Option()] = Path(
        "outputs/p0/pilot/candidates.jsonl"
    ),
    trajectories_path: Annotated[Path, typer.Option()] = Path(
        "outputs/p0/pilot/trajectories.jsonl"
    ),
    mock: Annotated[bool, typer.Option()] = False,
    max_retries: Annotated[int, typer.Option(min=0)] = 2,
    workers: Annotated[int, typer.Option(min=1)] = 1,
) -> None:
    _execute_plan(
        plan_path,
        conditions_path,
        cards_dir,
        specs_dir,
        runs_dir,
        ledger_path,
        candidates_path,
        trajectories_path,
        mock,
        True,
        max_retries,
        workers,
    )


@ledger_app.command("summarize")
def ledger_summarize(
    runs_path: Annotated[Path, typer.Option("--runs")],
    costs_path: Annotated[Path | None, typer.Option("--costs")] = None,
    summary_path: Annotated[Path, typer.Option()] = Path("p0/evidence/cost-ledger.json"),
    parquet_path: Annotated[Path, typer.Option()] = Path("outputs/p0/ledger/runs.parquet"),
) -> None:
    _print(write_ledger_outputs(runs_path, summary_path, parquet_path, costs_path))


def _gate_decision(root: Path) -> GateDecision:
    return evaluate_gate(
        cards_dir=root / "p0/model_cards",
        split_manifest_path=root / "p0/benchmarks/v1/split-manifest.json",
        runs_path=root / "outputs/p0/pilot/runs.jsonl",
        trajectories_path=root / "outputs/p0/pilot/trajectories.jsonl",
        ledger_summary_path=root / "p0/evidence/cost-ledger.json",
        benchmark_source_report_path=root / "p0/evidence/benchmark-source-report.json",
        specs_dir=root / "p0/adapters",
        public_benchmark_path=root / "p0/benchmarks/v1/public.jsonl",
    )


@gate_app.command("evaluate")
def gate_evaluate(root: Annotated[Path, typer.Option()] = Path(".")) -> None:
    decision = _gate_decision(root.resolve())
    _print(decision.model_dump(mode="json"))
    if decision.status.value != "pass":
        raise typer.Exit(2)


@gate_app.command("report")
def gate_report(
    root: Annotated[Path, typer.Option()] = Path("."),
    json_output: Annotated[Path, typer.Option()] = Path("p0/evidence/gate-t.json"),
    markdown_output: Annotated[Path, typer.Option()] = Path("p0/evidence/gate-t.md"),
) -> None:
    root = root.resolve()
    decision = _gate_decision(root)
    json_path = json_output if json_output.is_absolute() else root / json_output
    markdown_path = markdown_output if markdown_output.is_absolute() else root / markdown_output
    write_gate_outputs(decision, json_path, markdown_path)
    write_supporting_evidence(root)
    write_evidence_index(root)
    typer.echo(render_markdown(decision))
    if decision.status.value != "pass":
        raise typer.Exit(2)


if __name__ == "__main__":
    app()
