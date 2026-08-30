from __future__ import annotations

import hashlib
import re
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

from .io import load_yaml, sha256_file
from .registry import load_cards
from .sources import SourceSpec, fetch_git_sources


class CheckpointSource(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    kind: Literal["huggingface", "ngc", "official_cli", "github_release", "package_cache"]
    locator: str
    auth_environment: tuple[str, ...] = ()
    expected_subdir: str
    acquisition: tuple[str, ...]
    checksum_policy: Literal["sha256_after_download"] = "sha256_after_download"
    license_acceptance_required: bool = False


class MaterialEntry(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    model_name: str
    repository: str
    revision: str = Field(pattern=r"^[0-9a-f]{40}$")
    required_paths: tuple[str, ...]
    documentation: tuple[str, ...]
    code_license_source: str
    checkpoint: CheckpointSource
    minimum_vram_gib: int = Field(ge=1)
    preferred_vram_gib: int = Field(ge=1)
    bf16_required: bool = False
    first_wave: Literal["v100", "large_memory", "deferred"]
    notes: tuple[str, ...] = ()

    @model_validator(mode="after")
    def validate_vram(self) -> MaterialEntry:
        if self.preferred_vram_gib < self.minimum_vram_gib:
            raise ValueError("preferred_vram_gib must be >= minimum_vram_gib")
        return self


class MaterialCatalog(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    schema_version: Literal["1.0"] = "1.0"
    frozen_at: str
    policy: str
    models: tuple[MaterialEntry, ...]


def load_material_catalog(path: Path) -> MaterialCatalog:
    return MaterialCatalog.model_validate(load_yaml(path))


def validate_material_catalog(catalog_path: Path, cards_dir: Path) -> dict[str, object]:
    catalog = load_material_catalog(catalog_path)
    cards = {card.model_name: card for card in load_cards(cards_dir)}
    entries = {entry.model_name: entry for entry in catalog.models}
    errors: list[str] = []
    warnings: list[str] = []
    if len(entries) != len(catalog.models):
        errors.append("material catalog contains duplicate model_name values")
    if set(entries) != set(cards):
        errors.append(
            "catalog/model-card model sets differ: "
            f"catalog_only={sorted(set(entries) - set(cards))}, "
            f"cards_only={sorted(set(cards) - set(entries))}"
        )
    for name in sorted(set(entries) & set(cards)):
        entry = entries[name]
        card = cards[name]
        if entry.repository.rstrip("/") != card.repository.rstrip("/"):
            errors.append(f"{name}: repository differs from model card")
        if card.commit != entry.revision:
            errors.append(f"{name}: model-card commit differs from material revision")
        if not entry.repository.startswith("https://"):
            errors.append(f"{name}: repository must use HTTPS")
        if not entry.documentation:
            errors.append(f"{name}: documentation sources are empty")
        if not entry.checkpoint.acquisition:
            errors.append(f"{name}: checkpoint acquisition steps are empty")
        if not entry.checkpoint.locator:
            errors.append(f"{name}: checkpoint locator is empty")
        if entry.checkpoint.license_acceptance_required:
            warnings.append(f"{name}: checkpoint download requires explicit terms acceptance")
    return {
        "valid": not errors,
        "models": len(entries),
        "errors": errors,
        "warnings": warnings,
    }


def fetch_material_code(catalog_path: Path, cache_dir: Path) -> dict[str, dict[str, str]]:
    catalog = load_material_catalog(catalog_path)
    specs = [
        SourceSpec(
            name=entry.model_name,
            kind="git",
            uri=entry.repository,
            revision=entry.revision,
            snapshot=entry.revision,
            use="frozen model code for adapter image build",
            required_paths=entry.required_paths,
        )
        for entry in catalog.models
    ]
    return fetch_git_sources(specs, cache_dir)


def acquisition_plan(catalog_path: Path) -> dict[str, object]:
    catalog = load_material_catalog(catalog_path)
    return {
        "frozen_at": catalog.frozen_at,
        "models": [
            {
                "model_name": entry.model_name,
                "revision": entry.revision,
                "first_wave": entry.first_wave,
                "minimum_vram_gib": entry.minimum_vram_gib,
                "preferred_vram_gib": entry.preferred_vram_gib,
                "bf16_required": entry.bf16_required,
                "checkpoint_kind": entry.checkpoint.kind,
                "checkpoint_locator": entry.checkpoint.locator,
                "auth_environment": entry.checkpoint.auth_environment,
                "expected_subdir": entry.checkpoint.expected_subdir,
                "acquisition": entry.checkpoint.acquisition,
                "checksum_policy": entry.checkpoint.checksum_policy,
                "license_acceptance_required": (
                    entry.checkpoint.license_acceptance_required
                ),
                "notes": entry.notes,
            }
            for entry in catalog.models
        ],
    }


def is_frozen_revision(value: str) -> bool:
    return bool(re.fullmatch(r"[0-9a-f]{40}", value))


def checkpoint_inventory(path: Path) -> dict[str, object]:
    if not path.is_dir():
        raise NotADirectoryError(path)
    files = tuple(sorted(item for item in path.rglob("*") if item.is_file()))
    if not files:
        raise ValueError(f"checkpoint directory is empty: {path}")
    aggregate = hashlib.sha256()
    total_bytes = 0
    entries: list[dict[str, object]] = []
    for item in files:
        relative = item.relative_to(path).as_posix()
        digest = sha256_file(item)
        size = item.stat().st_size
        total_bytes += size
        aggregate.update(f"{relative}\0{size}\0{digest}\n".encode())
        entries.append({"path": relative, "size_bytes": size, "sha256": digest})
    return {
        "root": str(path.resolve()),
        "file_count": len(files),
        "total_bytes": total_bytes,
        "aggregate_sha256": aggregate.hexdigest(),
        "files": entries,
    }
