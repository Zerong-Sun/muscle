from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from pydantic import ValidationError

from .io import load_model, write_json
from .models import ModelCard, ModelRole

REQUIRED_MODELS = {
    "bioemu-v1.2",
    "chai-1",
    "dplm2-650m",
    "ligandmpnn",
    "proteina-complexa",
    "protenix-v2",
    "rfd3",
}


def load_cards(cards_dir: Path) -> list[ModelCard]:
    cards: list[ModelCard] = []
    for path in sorted((*cards_dir.glob("*.yaml"), *cards_dir.glob("*.yml"))):
        cards.append(load_model(path, ModelCard))
    return cards


def validate_registry(cards_dir: Path) -> dict[str, Any]:
    errors: list[str] = []
    cards: list[ModelCard] = []
    seen: set[str] = set()
    paths = sorted((*cards_dir.glob("*.yaml"), *cards_dir.glob("*.yml")))
    for path in paths:
        try:
            card = load_model(path, ModelCard)
            if card.model_name in seen:
                errors.append(f"duplicate model_name: {card.model_name}")
            seen.add(card.model_name)
            cards.append(card)
        except (ValidationError, ValueError) as exc:
            errors.append(f"{path}: {exc}")
    judges = [card.model_name for card in cards if card.role == ModelRole.JUDGE]
    missing_models = sorted(REQUIRED_MODELS - seen)
    if missing_models:
        errors.append(f"required models are missing: {missing_models}")
    if len(judges) < 2:
        errors.append(f"at least two independent judges required; found {len(judges)}")
    return {
        "valid": not errors,
        "card_count": len(cards),
        "models": sorted(seen),
        "judges": sorted(judges),
        "missing_required_models": missing_models,
        "complete_for_gate": sorted(card.model_name for card in cards if card.complete_for_gate),
        "training_view": sorted(
            card.model_name for card in cards if card.eligible_for_training_view
        ),
        "errors": errors,
    }


def export_schemas(output_dir: Path) -> list[Path]:
    from .adapters import AdapterInput, AdapterResult, AdapterSpec
    from .materials import MaterialCatalog
    from .models import (
        ArtifactRef,
        BenchmarkCondition,
        CandidateRecord,
        Capability,
        CostEvent,
        GateDecision,
        LicenseGrant,
        RunRecord,
        SplitManifest,
        TrajectoryRecord,
    )
    from .pilot import PilotMatrix
    from .preflight import RuntimeProfile

    model_types = (
        ModelCard,
        LicenseGrant,
        Capability,
        BenchmarkCondition,
        SplitManifest,
        RunRecord,
        CandidateRecord,
        TrajectoryRecord,
        ArtifactRef,
        CostEvent,
        GateDecision,
        AdapterInput,
        AdapterResult,
        AdapterSpec,
        MaterialCatalog,
        RuntimeProfile,
        PilotMatrix,
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    outputs: list[Path] = []
    for model_type in model_types:
        path = output_dir / f"{model_type.__name__}.schema.json"
        write_json(path, model_type.model_json_schema(), overwrite=True)
        outputs.append(path)
    index = output_dir / "index.json"
    write_json(index, {"schemas": [path.name for path in outputs]}, overwrite=True)
    outputs.append(index)
    return outputs


def registry_as_json(cards_dir: Path) -> str:
    return json.dumps(validate_registry(cards_dir), indent=2, ensure_ascii=False, sort_keys=True)
