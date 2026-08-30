from __future__ import annotations

import json
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Any
from urllib.parse import unquote, urlparse

from .adapters import adapter_doctor, load_adapter_spec
from .benchmark import audit_benchmark
from .io import load_jsonl, load_model, sha256_file, write_json
from .ledger import summarize_runs
from .models import (
    ArtifactRef,
    CheckStatus,
    GateCheck,
    GateDecision,
    GateStatus,
    ModelRole,
    RunRecord,
    RunStatus,
    SplitManifest,
    TrajectoryRecord,
    is_real_gpu_run,
)
from .registry import load_cards, validate_registry


def _check(
    name: str,
    status: CheckStatus,
    observed: Any,
    expected: str,
    message: str,
    evidence: tuple[str, ...] = (),
) -> GateCheck:
    return GateCheck(
        name=name,
        status=status,
        observed=observed,
        expected=expected,
        message=message,
        evidence=evidence,
    )


def _repeatability(runs: list[RunRecord]) -> tuple[float | None, int, set[str]]:
    groups: dict[tuple[str, str, int, str], list[float]] = defaultdict(list)
    for run in runs:
        if run.status == RunStatus.SUCCESS and is_real_gpu_run(run):
            groups[(run.model_name, run.condition_id, run.batch_size, run.cache_mode)].append(
                run.wall_seconds
            )
    variations: list[float] = []
    repeated_models: set[str] = set()
    for key, values in groups.items():
        if len(values) < 2 or statistics.mean(values) == 0:
            continue
        variations.append(statistics.pstdev(values) / statistics.mean(values))
        repeated_models.add(key[0])
    return (max(variations) if variations else None, len(variations), repeated_models)


def _artifact_readable(artifact: ArtifactRef) -> bool:
    parsed = urlparse(artifact.uri)
    if parsed.scheme != "file":
        return False
    path = Path(unquote(parsed.path))
    return (
        path.is_file()
        and path.stat().st_size == artifact.size_bytes
        and sha256_file(path) == artifact.sha256
    )


def evaluate_gate(
    *,
    cards_dir: Path,
    split_manifest_path: Path,
    runs_path: Path,
    trajectories_path: Path,
    ledger_summary_path: Path,
    benchmark_source_report_path: Path | None = None,
    specs_dir: Path | None = None,
    public_benchmark_path: Path | None = None,
) -> GateDecision:
    checks: list[GateCheck] = []
    blockers: list[str] = []
    actions: list[str] = []

    registry = validate_registry(cards_dir)
    try:
        cards = load_cards(cards_dir)
    except Exception:
        cards = []
    registry_ok = bool(registry["valid"] and len(cards) >= 7)
    checks.append(
        _check(
            "model_registry",
            CheckStatus.PASS if registry_ok else CheckStatus.FAIL,
            {"cards": len(cards), "judges": registry["judges"], "errors": registry["errors"]},
            "seven model cards and at least two isolated judges",
            "Model registry is valid." if registry["valid"] else "Model registry is invalid.",
            (str(cards_dir),),
        )
    )
    if not registry_ok:
        blockers.append("Model registry is invalid or incomplete.")
        actions.append("Fix all model-card validation errors before running a pilot.")
    specs_dir = specs_dir or cards_dir.parent / "adapters"
    artifact_issues: dict[str, list[str]] = {}
    for card in cards:
        spec_path = specs_dir / f"{card.model_name}.yaml"
        if not spec_path.exists():
            artifact_issues[card.model_name] = ["adapter spec is missing"]
            continue
        try:
            doctor = adapter_doctor(card, load_adapter_spec(spec_path))
        except Exception as exc:
            artifact_issues[card.model_name] = [f"invalid adapter spec: {exc}"]
            continue
        issues = list(doctor["issues"])
        if not card.complete_for_gate:
            issues.append("model card lineage or license snapshot is incomplete")
        if issues:
            artifact_issues[card.model_name] = sorted(set(issues))
    incomplete_cards = sorted(artifact_issues)
    artifact_hard_failure = any(
        "does not match" in issue or "invalid adapter spec" in issue
        for issues in artifact_issues.values()
        for issue in issues
    )
    if artifact_hard_failure:
        card_status = CheckStatus.FAIL
    elif not incomplete_cards and len(cards) >= 7:
        card_status = CheckStatus.PASS
    else:
        card_status = CheckStatus.NEEDS_REVIEW
    checks.append(
        _check(
            "frozen_model_artifacts",
            card_status,
            {"incomplete_cards": incomplete_cards, "issues": artifact_issues},
            "commit, checkpoint SHA256, container digest, cutoff and reviewed license snapshot",
            "All artifacts are frozen."
            if not incomplete_cards
            else "Model artifacts remain unfrozen.",
            (str(cards_dir),),
        )
    )
    if incomplete_cards:
        blockers.append("Model commits/checkpoints/images/licenses are not fully frozen.")
        actions.append(
            "Run registry validation after installing weights and recording immutable hashes."
        )

    judges = [card for card in cards if card.role == ModelRole.JUDGE]
    judge_names = {card.model_name for card in judges}
    isolated = {"protenix-v2", "chai-1"}.issubset(judge_names) and all(
        not card.eligible_for_training_view for card in judges
    )
    checks.append(
        _check(
            "judge_isolation",
            CheckStatus.PASS if isolated else CheckStatus.FAIL,
            [card.model_name for card in judges],
            "Protenix-v2 and Chai-1 are judges and cannot enter training/selection views",
            "Judge role isolation is enforced." if isolated else "Judge isolation failed.",
            (str(cards_dir),),
        )
    )
    if not isolated:
        blockers.append("Protenix-v2 and Chai-1 judge isolation is not valid.")
        actions.append("Restore both required frozen judges and exclude them from training views.")

    manifest: SplitManifest | None = None
    if split_manifest_path.exists():
        try:
            manifest = load_model(split_manifest_path, SplitManifest)
            public_benchmark_path = public_benchmark_path or split_manifest_path.with_name(
                "public.jsonl"
            )
            audit = audit_benchmark(public_benchmark_path, split_manifest_path)
            card_cutoffs = [
                card.training_data_cutoff for card in cards if card.training_data_cutoff is not None
            ]
            expected_cutoff = max(card_cutoffs) if card_cutoffs else None
            cutoff_matches = manifest.latest_training_cutoff == expected_cutoff
            valid_count = (
                bool(audit["valid"])
                and 500 <= manifest.total_count <= 2000
                and manifest.holdout_count >= 100
                and cutoff_matches
            )
            status = CheckStatus.PASS if valid_count else CheckStatus.FAIL
            message = (
                "Benchmark v1 is frozen."
                if valid_count
                else "Benchmark files, split, or model cutoff violate Gate T."
            )
        except Exception as exc:
            status = CheckStatus.FAIL
            message = f"Invalid split manifest: {exc}"
            audit = None
            cutoff_matches = False
        observed = (
            {
                "manifest": manifest.model_dump(mode="json"),
                "audit": audit,
                "latest_model_cutoff_matches": cutoff_matches,
            }
            if manifest
            else None
        )
    else:
        source_report = None
        if benchmark_source_report_path and benchmark_source_report_path.exists():
            source_report = json.loads(benchmark_source_report_path.read_text())
        source_count = source_report.get("condition_count") if source_report else None
        if isinstance(source_count, int) and source_count < 500:
            status = CheckStatus.FAIL
            message = f"Only {source_count} unique source conditions are available."
        else:
            status = CheckStatus.NEEDS_REVIEW
            message = "Benchmark split manifest is not available."
        observed = source_report
        blockers.append("Benchmark v1 has not been frozen with an encrypted holdout.")
        actions.append(
            "Build at least 500 unique conditions and seal at least 100 holdout conditions."
        )
    if status != CheckStatus.PASS and split_manifest_path.exists():
        blockers.append("Frozen benchmark v1 failed integrity or split validation.")
        actions.append("Rebuild, freeze, and audit benchmark v1 from pinned sources.")
    checks.append(
        _check(
            "benchmark_v1",
            status,
            observed,
            "500-2,000 unique conditions with at least 100 encrypted holdout conditions",
            message,
            (str(split_manifest_path),),
        )
    )
    runs = (
        [record for record in load_jsonl(runs_path, RunRecord) if isinstance(record, RunRecord)]
        if runs_path.exists()
        else []
    )
    real_successes = [
        run
        for run in runs
        if run.status == RunStatus.SUCCESS and is_real_gpu_run(run)
    ]
    successful_models = sorted({run.model_name for run in real_successes})
    successful_judges = sorted(
        {
            run.model_name
            for run in real_successes
            if run.model_name in {card.model_name for card in judges}
        }
    )
    gpu_status = (
        CheckStatus.PASS
        if len(successful_models) >= 6 and len(successful_judges) >= 2
        else CheckStatus.NEEDS_REVIEW
    )
    checks.append(
        _check(
            "gpu_smoke",
            gpu_status,
            {"successful_models": successful_models, "successful_judges": successful_judges},
            "at least six real-GPU models, including both independent judges",
            "GPU smoke requirement is met."
            if gpu_status == CheckStatus.PASS
            else "Real GPU evidence is incomplete.",
            (str(runs_path),),
        )
    )
    if gpu_status != CheckStatus.PASS:
        blockers.append("Real Linux/NVIDIA pilot evidence is not present.")
        actions.append("Execute the frozen pilot plan on the approved 80/96GB GPU host.")

    max_variation, repeat_groups, repeated_models = _repeatability(runs)
    missing_repeatability_models = sorted(set(successful_models) - repeated_models)
    if max_variation is None:
        repeat_status = CheckStatus.NEEDS_REVIEW
        repeat_message = "No repeated real-GPU timing groups are available."
    elif max_variation >= 0.2:
        repeat_status = CheckStatus.FAIL
        repeat_message = "Repeated timing variation is at or above 20%."
    elif not missing_repeatability_models:
        repeat_status = CheckStatus.PASS
        repeat_message = "Repeated timing variation is below 20%."
    else:
        repeat_status = CheckStatus.NEEDS_REVIEW
        repeat_message = "Some successful models lack repeated timing evidence."
    checks.append(
        _check(
            "repeatability",
            repeat_status,
            {
                "max_coefficient_of_variation": max_variation,
                "groups": repeat_groups,
                "repeated_models": sorted(repeated_models),
                "missing_models": missing_repeatability_models,
            },
            "maximum timing coefficient of variation < 0.20",
            repeat_message,
            (str(runs_path),),
        )
    )
    if repeat_status != CheckStatus.PASS:
        blockers.append("Real-GPU repeatability evidence is incomplete or exceeds 20% variation.")
        actions.append(
            "Repeat identical model/config timing groups and investigate unstable groups."
        )

    trajectories = (
        [
            record
            for record in load_jsonl(trajectories_path, TrajectoryRecord)
            if isinstance(record, TrajectoryRecord)
        ]
        if trajectories_path.exists()
        else []
    )
    real_run_ids = {run.run_id for run in real_successes}
    real_trajectories = [
        trajectory
        for trajectory in trajectories
        if trajectory.run_id in real_run_ids and _artifact_readable(trajectory.artifact)
    ]
    if 100 <= len(real_trajectories) <= 500:
        trajectory_status = CheckStatus.PASS
    elif len(real_trajectories) > 500:
        trajectory_status = CheckStatus.FAIL
    else:
        trajectory_status = CheckStatus.NEEDS_REVIEW
    checks.append(
        _check(
            "trajectory_smoke",
            trajectory_status,
            {
                "real_trajectory_count": len(real_trajectories),
                "all_trajectory_count": len(trajectories),
            },
            "100-500 readable trajectory records",
            "Trajectory smoke set is ready."
            if trajectory_status == CheckStatus.PASS
            else "Trajectory smoke set is incomplete.",
            (str(trajectories_path),),
        )
    )
    if trajectory_status != CheckStatus.PASS:
        blockers.append("The readable real trajectory set is outside the required 100-500 range.")
        actions.append("Collect and hash 100-500 readable Complexa/RFD3 trajectory records.")

    if ledger_summary_path.exists():
        try:
            summary = json.loads(ledger_summary_path.read_text())
            required = {
                "total_gpu_hours",
                "total_wall_seconds",
                "total_retries",
                "total_unique_successes",
                "by_model",
            }
            recomputed = summarize_runs(runs)
            integrity_fields = required | {"real_run_count", "mock_run_count", "run_count"}
            ledger_ok = required.issubset(summary) and all(
                summary.get(field) == recomputed.get(field) for field in integrity_fields
            )
            if not ledger_ok:
                ledger_status = CheckStatus.FAIL
            elif real_successes:
                ledger_status = CheckStatus.PASS
            else:
                ledger_status = CheckStatus.NEEDS_REVIEW
        except Exception as exc:
            summary = {"error": str(exc)}
            ledger_status = CheckStatus.FAIL
    else:
        summary = None
        ledger_status = CheckStatus.NEEDS_REVIEW
    checks.append(
        _check(
            "cost_ledger",
            ledger_status,
            summary,
            "GPU-hour, wall time, retries and unique successes from real runs",
            (
                "Cost ledger is complete."
                if ledger_status == CheckStatus.PASS
                else "Cost ledger does not match the run ledger."
                if ledger_status == CheckStatus.FAIL
                else "Cost ledger lacks real-run evidence."
            ),
            (str(ledger_summary_path),),
        )
    )
    if ledger_status != CheckStatus.PASS:
        blockers.append("The cost ledger is missing real evidence or failed integrity validation.")
        actions.append("Regenerate the cost ledger directly from the immutable run ledger.")

    cards_by_name = {card.model_name: card for card in cards}
    lineage_ok = bool(real_successes) and all(
        run.run_id
        and run.condition_id
        and run.config_hash
        and run.gpu_uuids
        and run.artifacts
        and all(_artifact_readable(artifact) for artifact in run.artifacts)
        and run.model_name in cards_by_name
        and run.model_version == cards_by_name[run.model_name].version
        and run.model_commit == cards_by_name[run.model_name].commit
        and run.checkpoint_sha256 == cards_by_name[run.model_name].checkpoint_sha256
        and run.container_digest == cards_by_name[run.model_name].container_digest
        and run.training_data_cutoff == cards_by_name[run.model_name].training_data_cutoff
        and run.license_snapshot_sha256
        == cards_by_name[run.model_name].license.snapshot_sha256
        for run in real_successes
    )
    checks.append(
        _check(
            "lineage",
            CheckStatus.PASS if lineage_ok else CheckStatus.NEEDS_REVIEW,
            {"real_run_count": len(real_successes)},
            "100% real runs trace model/config/condition/artifacts",
            "Run lineage is complete."
            if lineage_ok
            else "No complete real-run lineage is available.",
            (str(runs_path),),
        )
    )
    if not lineage_ok:
        blockers.append("Real-run model, container, checkpoint, or artifact lineage is incomplete.")
        actions.append("Re-run incomplete cases with frozen lineage and readable hashed artifacts.")

    check_statuses = {check.status for check in checks}
    if CheckStatus.FAIL in check_statuses:
        overall = GateStatus.FAIL
    elif check_statuses == {CheckStatus.PASS}:
        overall = GateStatus.PASS
    else:
        overall = GateStatus.NEEDS_REVIEW
    if overall != GateStatus.PASS and not actions:
        actions.append(
            "Resolve all failed or review-required checks and regenerate the evidence pack."
        )
    return GateDecision(
        status=overall,
        benchmark_snapshot_hash=manifest.snapshot_hash if manifest else None,
        checks=tuple(checks),
        blockers=tuple(dict.fromkeys(blockers)),
        next_actions=tuple(dict.fromkeys(actions)),
    )


def render_markdown(decision: GateDecision) -> str:
    lines = [
        "# Gate T Evidence Report",
        "",
        f"- Status: **{decision.status.value.upper()}**",
        f"- Evaluated at: `{decision.evaluated_at.isoformat()}`",
        f"- Benchmark snapshot: `{decision.benchmark_snapshot_hash or 'not frozen'}`",
        "",
        "## Checks",
        "",
        "| Check | Status | Expected | Result |",
        "|---|---|---|---|",
    ]
    for check in decision.checks:
        lines.append(
            f"| {check.name} | {check.status.value.upper()} | {check.expected} | {check.message} |"
        )
    lines.extend(("", "## Blockers", ""))
    lines.extend(f"- {blocker}" for blocker in decision.blockers)
    if not decision.blockers:
        lines.append("- None")
    lines.extend(("", "## Next actions", ""))
    lines.extend(f"- {action}" for action in decision.next_actions)
    if not decision.next_actions:
        lines.append("- Gate T is complete; preserve this immutable evidence pack.")
    lines.append("")
    return "\n".join(lines)


def write_gate_outputs(decision: GateDecision, json_path: Path, markdown_path: Path) -> None:
    write_json(json_path, decision, overwrite=True)
    markdown_path.parent.mkdir(parents=True, exist_ok=True)
    markdown_path.write_text(render_markdown(decision), encoding="utf-8")
