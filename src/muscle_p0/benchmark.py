from __future__ import annotations

import json
import shutil
import subprocess
from collections import defaultdict
from collections.abc import Iterable
from pathlib import Path

from .io import load_jsonl, sha256_bytes, sha256_file, write_json, write_jsonl
from .models import BenchmarkCondition, SplitManifest, canonical_json, utc_now


def _jsonl_bytes(conditions: Iterable[BenchmarkCondition]) -> bytes:
    lines = [
        json.dumps(
            # Hash exactly the representation persisted by write_jsonl.
            condition.model_dump(
                mode="json", exclude_none=True, exclude_computed_fields=True
            ),
            ensure_ascii=False,
            sort_keys=True,
            separators=(",", ":"),
        )
        for condition in conditions
    ]
    return (("\n".join(lines) + "\n") if lines else "").encode()


def build_conditions(paths: Iterable[Path], *, maximum: int = 2000) -> list[BenchmarkCondition]:
    records: list[BenchmarkCondition] = []
    for path in paths:
        records.extend(
            record
            for record in load_jsonl(path, BenchmarkCondition)
            if isinstance(record, BenchmarkCondition)
        )
    return build_conditions_from_memory(records, maximum=maximum)


def build_conditions_from_memory(
    records: Iterable[BenchmarkCondition], *, maximum: int = 2000
) -> list[BenchmarkCondition]:
    by_dedup_key: dict[str, BenchmarkCondition] = {}
    by_condition_id: dict[str, BenchmarkCondition] = {}
    for record in records:
        condition_id = str(record.condition_id)
        if condition_id in by_condition_id:
            continue
        by_condition_id[condition_id] = record
        existing = by_dedup_key.get(record.dedup_key)
        if existing is None or condition_id < str(existing.condition_id):
            by_dedup_key[record.dedup_key] = record
    conditions = sorted(by_dedup_key.values(), key=lambda value: str(value.condition_id))
    return conditions[:maximum]


def _group_assignments(conditions: list[BenchmarkCondition]) -> dict[str, str]:
    """Build connected components across every leakage-relevant identity layer."""
    parent = list(range(len(conditions)))

    def find(index: int) -> int:
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    def union(left: int, right: int) -> None:
        left_root, right_root = find(left), find(right)
        if left_root != right_root:
            parent[right_root] = left_root

    owners: dict[str, int] = {}
    for index, condition in enumerate(conditions):
        identifiers = {
            f"target:{condition.target_id}",
            f"family:{condition.target_family}",
        }
        if condition.sequence_identity_cluster:
            identifiers.add(f"sequence:{condition.sequence_identity_cluster}")
        if condition.structure_cluster:
            identifiers.add(f"structure:{condition.structure_cluster}")
        for identifier in identifiers:
            if identifier in owners:
                union(index, owners[identifier])
            else:
                owners[identifier] = index

    members: dict[int, list[str]] = defaultdict(list)
    for index, condition in enumerate(conditions):
        members[find(index)].append(str(condition.condition_id))
    labels = {
        root: sha256_bytes("\n".join(sorted(condition_ids)).encode())
        for root, condition_ids in members.items()
    }
    return {
        str(condition.condition_id): labels[find(index)]
        for index, condition in enumerate(conditions)
    }


def split_conditions(
    conditions: list[BenchmarkCondition],
    *,
    holdout_minimum: int = 100,
    holdout_fraction: float = 0.2,
    seed: str = "muscle-p0-benchmark-v1",
    latest_training_cutoff: str | None = None,
) -> tuple[list[BenchmarkCondition], list[BenchmarkCondition]]:
    if not 0 < holdout_fraction < 1:
        raise ValueError("holdout_fraction must be between zero and one")
    if len(conditions) <= holdout_minimum:
        raise ValueError("not enough conditions to create a public split and minimum holdout")
    assignment = _group_assignments(conditions)
    groups: dict[str, list[BenchmarkCondition]] = defaultdict(list)
    for condition in conditions:
        groups[assignment[str(condition.condition_id)]].append(condition)
    ranked_groups = sorted(
        groups,
        key=lambda group: sha256_bytes(f"{seed}:{group}".encode()),
    )
    target = max(holdout_minimum, int(round(len(conditions) * holdout_fraction)))
    temporal_conditions = [
        condition
        for condition in conditions
        if latest_training_cutoff
        and condition.release_date
        and condition.release_date > latest_training_cutoff
    ]
    # A temporal split is only claimed when it independently satisfies the
    # minimum. Holding out whole groups also prevents older homologues from
    # leaking into the public split.
    holdout_groups = (
        {assignment[str(condition.condition_id)] for condition in temporal_conditions}
        if len(temporal_conditions) >= holdout_minimum
        else set()
    )
    holdout_count = sum(len(groups[group]) for group in holdout_groups)
    for group in ranked_groups:
        if holdout_count >= target:
            break
        if group in holdout_groups:
            continue
        holdout_groups.add(group)
        holdout_count += len(groups[group])
    holdout = sorted(
        (
            condition
            for condition in conditions
            if assignment[str(condition.condition_id)] in holdout_groups
        ),
        key=lambda value: str(value.condition_id),
    )
    public = sorted(
        (
            condition
            for condition in conditions
            if assignment[str(condition.condition_id)] not in holdout_groups
        ),
        key=lambda value: str(value.condition_id),
    )
    if not public or len(holdout) < holdout_minimum:
        raise ValueError("group-preserving split cannot satisfy public/holdout requirements")
    return public, holdout


def seal_holdout(holdout: list[BenchmarkCondition], output_path: Path, recipient: str) -> str:
    age = shutil.which("age")
    if not age:
        raise RuntimeError("age executable is required to seal the holdout")
    if output_path.exists():
        raise FileExistsError(f"refusing to overwrite sealed holdout: {output_path}")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    result = subprocess.run(
        [age, "--encrypt", "--recipient", recipient, "--output", str(output_path)],
        input=_jsonl_bytes(holdout),
        capture_output=True,
        check=False,
    )
    if result.returncode != 0:
        raise RuntimeError(f"age failed: {result.stderr.decode(errors='replace')[-2000:]}")
    return sha256_file(output_path)


def freeze_benchmark(
    conditions: list[BenchmarkCondition],
    *,
    public_output: Path,
    manifest_output: Path,
    sealed_holdout_output: Path,
    holdout_ciphertext_uri: str,
    age_recipient: str,
    source_snapshots: dict[str, str],
    latest_training_cutoff: str | None = None,
    minimum: int = 500,
    maximum: int = 2000,
    holdout_minimum: int = 100,
    minimum_by_task: dict[str, int] | None = None,
) -> SplitManifest:
    if not minimum <= len(conditions) <= maximum:
        raise ValueError(f"benchmark must contain {minimum}-{maximum} unique conditions")
    if "://" not in holdout_ciphertext_uri:
        raise ValueError("holdout ciphertext URI must be an external object URI")
    if not source_snapshots:
        raise ValueError("at least one pinned source snapshot is required")
    task_counts: dict[str, int] = defaultdict(int)
    for condition in conditions:
        task_counts[str(condition.task_type)] += 1
    missing_task_counts = {
        task: minimum_count - task_counts.get(task, 0)
        for task, minimum_count in (minimum_by_task or {}).items()
        if task_counts.get(task, 0) < minimum_count
    }
    if missing_task_counts:
        raise ValueError(f"benchmark task minimums are not met: {missing_task_counts}")
    outputs = (public_output, manifest_output, sealed_holdout_output)
    if len({path.resolve() for path in outputs}) != len(outputs):
        raise ValueError("benchmark outputs must be three distinct paths")
    existing = [path for path in outputs if path.exists()]
    if existing:
        raise FileExistsError(f"refusing to overwrite frozen outputs: {existing}")
    temporal_count = sum(
        bool(
            latest_training_cutoff
            and condition.release_date
            and condition.release_date > latest_training_cutoff
        )
        for condition in conditions
    )
    uses_temporal_holdout = temporal_count >= holdout_minimum
    public, holdout = split_conditions(
        conditions,
        holdout_minimum=holdout_minimum,
        latest_training_cutoff=latest_training_cutoff,
    )
    public_bytes = _jsonl_bytes(public)
    holdout_bytes = _jsonl_bytes(holdout)
    created: list[Path] = []
    try:
        ciphertext_sha256 = seal_holdout(holdout, sealed_holdout_output, age_recipient)
        created.append(sealed_holdout_output)
        write_jsonl(public_output, public)
        created.append(public_output)
    except Exception:
        for path in reversed(created):
            path.unlink(missing_ok=True)
        raise
    try:
        manifest_payload = {
            "benchmark_name": "muscle-binder-motif",
            "version": "v1",
            "created_at": utc_now().isoformat(),
            "public_count": len(public),
            "holdout_count": len(holdout),
            "total_count": len(conditions),
            "public_sha256": sha256_bytes(public_bytes),
            "holdout_sha256": sha256_bytes(holdout_bytes),
            "holdout_ciphertext_sha256": ciphertext_sha256,
            "holdout_ciphertext_uri": holdout_ciphertext_uri,
            "split_strategy": (
                "temporal after latest model cutoff, expanded to target/family clusters"
                if uses_temporal_holdout
                else "strict target/family cluster holdout; deterministic SHA-256 ranking"
            ),
            "latest_training_cutoff": latest_training_cutoff,
            "source_snapshots": source_snapshots,
        }
        manifest = SplitManifest.model_validate(
            {
                **manifest_payload,
                "snapshot_hash": sha256_bytes(canonical_json(manifest_payload).encode()),
            }
        )
        write_json(manifest_output, manifest)
    except Exception:
        for path in (public_output, sealed_holdout_output):
            path.unlink(missing_ok=True)
        raise
    return manifest


def audit_benchmark(public_path: Path, manifest_path: Path) -> dict[str, object]:
    manifest = SplitManifest.model_validate(json.loads(manifest_path.read_text()))
    public = [
        record
        for record in load_jsonl(public_path, BenchmarkCondition)
        if isinstance(record, BenchmarkCondition)
    ]
    dedup_keys = [condition.dedup_key for condition in public]
    condition_ids = [condition.condition_id for condition in public]
    actual_hash = sha256_file(public_path)
    errors: list[str] = []
    if len(public) != manifest.public_count:
        errors.append("public count does not match manifest")
    if actual_hash != manifest.public_sha256:
        errors.append("public manifest hash mismatch")
    if len(set(dedup_keys)) != len(dedup_keys):
        errors.append("semantic duplicate conditions detected")
    if len(set(condition_ids)) != len(condition_ids):
        errors.append("duplicate condition IDs detected")
    if manifest.holdout_count < 100:
        errors.append("holdout contains fewer than 100 conditions")
    if not 500 <= manifest.total_count <= 2000:
        errors.append("benchmark total must be between 500 and 2,000 conditions")
    if not manifest.source_snapshots:
        errors.append("source snapshots are missing")
    if "://" not in manifest.holdout_ciphertext_uri:
        errors.append("holdout ciphertext URI is not an external object URI")
    return {
        "valid": not errors,
        "public_count": len(public),
        "holdout_count": manifest.holdout_count,
        "total_count": manifest.total_count,
        "snapshot_hash": manifest.snapshot_hash,
        "errors": errors,
    }


def write_build_report(
    output: Path,
    conditions: list[BenchmarkCondition],
    source_snapshots: dict[str, str] | None = None,
) -> None:
    by_task: dict[str, int] = defaultdict(int)
    by_source: dict[str, int] = defaultdict(int)
    for condition in conditions:
        by_task[str(condition.task_type)] += 1
        by_source[condition.source_name] += 1
    write_json(
        output,
        {
            "condition_count": len(conditions),
            "by_task": dict(sorted(by_task.items())),
            "by_source": dict(sorted(by_source.items())),
            "gate_minimum_met": len(conditions) >= 500,
            "source_snapshots": dict(sorted((source_snapshots or {}).items())),
        },
        overwrite=True,
    )
