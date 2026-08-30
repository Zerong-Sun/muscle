from __future__ import annotations

import csv
import re
import subprocess
from pathlib import Path
from typing import Any

from pydantic import BaseModel, ConfigDict

from .io import load_jsonl, load_yaml, sha256_file, write_json
from .models import BenchmarkCondition, TaskType


class SourceSpec(BaseModel):
    model_config = ConfigDict(extra="allow", frozen=True)

    name: str
    kind: str
    uri: str
    revision: str | None = None
    snapshot: str
    use: str
    required_paths: tuple[str, ...] = ()


def load_source_specs(path: Path) -> list[SourceSpec]:
    payload = load_yaml(path) or {}
    return [SourceSpec.model_validate(item) for item in payload.get("sources", [])]


def fetch_git_sources(specs: list[SourceSpec], cache_dir: Path) -> dict[str, dict[str, str]]:
    report: dict[str, dict[str, str]] = {}
    for spec in specs:
        if spec.kind != "git":
            continue
        if not spec.revision or not re.fullmatch(r"[0-9a-f]{40}", spec.revision):
            raise ValueError(f"{spec.name}: exact 40-character Git revision is required")
        destination = cache_dir / spec.name / spec.revision
        if destination.exists():
            resolved = subprocess.run(
                ["git", "-C", str(destination), "rev-parse", "HEAD"],
                capture_output=True,
                text=True,
                check=True,
            ).stdout.strip()
            if resolved != spec.revision:
                raise ValueError(f"{spec.name}: existing cache has unexpected revision {resolved}")
        else:
            destination.parent.mkdir(parents=True, exist_ok=True)
            subprocess.run(
                [
                    "git",
                    "clone",
                    "--filter=blob:none",
                    "--no-checkout",
                    spec.uri,
                    str(destination),
                ],
                check=True,
            )
            subprocess.run(
                ["git", "-C", str(destination), "fetch", "--depth=1", "origin", spec.revision],
                check=True,
            )
            subprocess.run(
                ["git", "-C", str(destination), "checkout", "--detach", spec.revision],
                check=True,
            )
        missing = [path for path in spec.required_paths if not (destination / path).exists()]
        if missing:
            raise FileNotFoundError(f"{spec.name}: required source paths are missing: {missing}")
        report[spec.name] = {
            "revision": spec.revision,
            "path": str(destination.resolve()),
        }
    return report


def _target_length(target_input: str | None) -> int | None:
    if not target_input:
        return None
    lengths = [
        int(end) - int(start) + 1
        for start, end in re.findall(r"[A-Za-z]?(\d+)-(\d+)", target_input)
    ]
    return sum(lengths) or None


def ingest_complexa(repo: Path, revision: str) -> list[BenchmarkCondition]:
    config_path = repo / "configs/targets/targets_dict.yaml"
    payload = load_yaml(config_path) or {}
    entries: dict[str, dict[str, Any]] = payload.get("target_dict_cfg", {})
    conditions: list[BenchmarkCondition] = []
    for name, entry in sorted(entries.items()):
        source = str(entry.get("source", "unknown"))
        if source not in {"bindcraft_targets", "alpha_proteo_targets"}:
            continue
        binder_range = entry.get("binder_length") or []
        binder_midpoint = (
            int(round((int(binder_range[0]) + int(binder_range[-1])) / 2)) if binder_range else None
        )
        target_name = str(entry.get("target_filename") or name)
        conditions.append(
            BenchmarkCondition(
                task_type=TaskType.PROTEIN_BINDER,
                source_name=f"proteina-complexa-{source}",
                source_version=revision,
                source_uri=f"{repo.resolve().as_uri()}#{config_path.relative_to(repo)}:{name}",
                source_license="repository/model-card snapshot required; RCSB terms may apply",
                target_id=name,
                target_family=target_name,
                length=binder_midpoint,
                partner_length=_target_length(entry.get("target_input")),
                hotspot_residues=tuple(entry.get("hotspot_residues") or ()),
                constraints={
                    "target_source": source,
                    "target_filename": target_name,
                    "target_input": entry.get("target_input"),
                    "binder_length_range": binder_range,
                    "pdb_id": entry.get("pdb_id"),
                },
                primary_metric="independent_judge_unique_success_per_gpu_hour",
            )
        )
    return conditions


def ingest_motifbench(repo: Path, revision: str) -> list[BenchmarkCondition]:
    csv_path = repo / "test_cases.csv"
    conditions: list[BenchmarkCondition] = []
    with csv_path.open(newline="", encoding="utf-8") as handle:
        for index, row in enumerate(csv.DictReader(handle), start=1):
            pdb_id = row["pdb_id"].upper()
            conditions.append(
                BenchmarkCondition(
                    task_type=TaskType.MOTIF_SCAFFOLDING,
                    source_name="motifbench-v1",
                    source_version=revision,
                    source_uri=f"{repo.resolve().as_uri()}#test_cases.csv:{index}",
                    source_license="MotifBench repository terms and RCSB data terms",
                    target_id=f"motifbench-{index:02d}-{pdb_id}",
                    target_family=f"motifbench-group-{row['group']}",
                    structure_cluster=pdb_id,
                    length=int(row["length"]),
                    motif_residues=tuple(row["motif_residues"].split(";")),
                    constraints={
                        "redesign_indices": tuple(
                            value for value in row.get("redesign_idcs", "").split(";") if value
                        ),
                        "official_problem_group": int(row["group"]),
                    },
                    primary_metric="motifbench_score",
                )
            )
    return conditions


def ingest_sources(
    specs: list[SourceSpec],
    cache_dir: Path,
    rcsb_manifest: Path | None = None,
) -> tuple[list[BenchmarkCondition], dict[str, str]]:
    conditions: list[BenchmarkCondition] = []
    snapshots: dict[str, str] = {}
    for spec in specs:
        if spec.kind != "git":
            continue
        assert spec.revision is not None
        repo = cache_dir / spec.name / spec.revision
        if spec.name.startswith("proteina-complexa"):
            conditions.extend(ingest_complexa(repo, spec.revision))
        elif spec.name == "motifbench-v1":
            conditions.extend(ingest_motifbench(repo, spec.revision))
        snapshots[spec.name] = spec.revision
    if rcsb_manifest is not None:
        rcsb_conditions = [
            record
            for record in load_jsonl(rcsb_manifest, BenchmarkCondition)
            if isinstance(record, BenchmarkCondition)
        ]
        conditions.extend(rcsb_conditions)
        snapshots["rcsb-pdb"] = sha256_file(rcsb_manifest)
    return conditions, snapshots


def write_fetch_report(path: Path, report: dict[str, dict[str, str]]) -> None:
    write_json(path, {"sources": report}, overwrite=True)
