from __future__ import annotations

import hashlib
import json
import os
import tempfile
from collections.abc import Iterable
from pathlib import Path
from typing import Any, TypeVar

import yaml
from pydantic import BaseModel

T = TypeVar("T", bound=BaseModel)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_yaml(path: Path) -> Any:
    with path.open(encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def load_model(path: Path, model_type: type[T]) -> T:
    data = load_yaml(path) if path.suffix in {".yaml", ".yml"} else json.loads(path.read_text())
    return model_type.model_validate(data)


def load_jsonl(path: Path, model_type: type[T] | None = None) -> list[T] | list[dict[str, Any]]:
    records: list[Any] = []
    if not path.exists():
        return records
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            try:
                value = json.loads(line)
                records.append(model_type.model_validate(value) if model_type else value)
            except Exception as exc:
                raise ValueError(f"invalid JSONL at {path}:{line_number}: {exc}") from exc
    return records


def _atomic_write(path: Path, data: bytes, *, overwrite: bool) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary_name = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        if overwrite:
            os.replace(temporary_name, path)
        else:
            # Publish the completed file only if the destination is still absent.
            try:
                os.link(temporary_name, path)
            except FileExistsError as exc:
                raise FileExistsError(f"refusing to overwrite immutable artifact: {path}") from exc
    finally:
        Path(temporary_name).unlink(missing_ok=True)


def write_json(path: Path, value: Any, *, overwrite: bool = False) -> None:
    if isinstance(value, BaseModel):
        value = value.model_dump(mode="json", exclude_none=True, exclude_computed_fields=True)
    data = (json.dumps(value, indent=2, ensure_ascii=False, sort_keys=True) + "\n").encode()
    _atomic_write(path, data, overwrite=overwrite)


def write_yaml(path: Path, value: Any, *, overwrite: bool = False) -> None:
    if isinstance(value, BaseModel):
        value = value.model_dump(mode="json", exclude_none=True, exclude_computed_fields=True)
    data = yaml.safe_dump(value, allow_unicode=True, sort_keys=False).encode()
    _atomic_write(path, data, overwrite=overwrite)


def write_jsonl(path: Path, values: Iterable[Any], *, overwrite: bool = False) -> None:
    lines: list[str] = []
    for value in values:
        if isinstance(value, BaseModel):
            value = value.model_dump(mode="json", exclude_none=True, exclude_computed_fields=True)
        lines.append(json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":")))
    data = (("\n".join(lines) + "\n") if lines else "").encode()
    _atomic_write(path, data, overwrite=overwrite)


def append_jsonl(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(value, BaseModel):
        value = value.model_dump(mode="json", exclude_none=True, exclude_computed_fields=True)
    payload = json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":")) + "\n"
    with path.open("a", encoding="utf-8") as handle:
        handle.write(payload)
        handle.flush()
        os.fsync(handle.fileno())
