"""Use the same per-step cost columns and file writers as v1."""

from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("c3_storage", HERE.parent / "v1/storage.py")
storage = module_from_spec(spec)
spec.loader.exec_module(storage)
sha, save_json, timer, table = storage.sha, storage.save_json, storage.timer, storage.table
