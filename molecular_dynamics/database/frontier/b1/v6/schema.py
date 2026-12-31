"""Read archive headers only. Report aggregate counts, never internal paths."""

from collections import Counter
import json, os, sys, zipfile
from pathlib import Path
import numpy as np
from search import save


def headers(path):
    result = []
    with zipfile.ZipFile(path) as f:
        schema = set(f.namelist()) == {"temperature_K.npy", "time_ps.npy", "coords.npy"}
        for item in f.namelist():
            if not item.endswith(".npy"):
                continue
            with f.open(item) as stream:
                v = np.lib.format.read_magic(stream)
                shape, _, dtype = np.lib.format._read_array_header(stream, v)
                result.append((shape, dtype))
    return (
        schema,
        any(s == (400, 799, 3) for s, _ in result),
        any(s == (400, 799, 3) and d == np.float32 for s, d in result),
    )


def check(root):
    expected = set(
        json.loads(
            (Path(__file__).resolve().parents[1] / "v2/intake/manifest.template.json").read_text()
        )
    )
    rows = {}
    for d, dirs, names in os.walk(root):
        dirs[:] = [
            k for k in dirs if k not in (".git", ".venv", "node_modules", "private", "__pycache__")
        ]
        for name in names:
            p = Path(d) / name
            if p.is_symlink():
                continue
            parts = p.relative_to(root).parts
            group = (
                parts[3] if parts[:3] == ("molecular_dynamics", "database", "frontier") else "other"
            )
            stats = Counter()
            if name == "manifest.json":
                obj = json.loads(p.read_bytes())
                if "1kwga03" not in json.dumps(obj).lower():
                    continue
                stats.update(
                    manifests=1,
                    required_fields=int(isinstance(obj, dict) and expected <= obj.keys()),
                )
            elif p.suffix == ".npz" and "1kwga03" in "/".join(parts).lower():
                schema, shape, typed = headers(p)
                stats.update(
                    npz=1, exact_keys=int(schema), shape=int(shape), float32_shape=int(typed)
                )
            else:
                continue
            rows.setdefault(group, Counter()).update(stats)
    for group, s in sorted(rows.items()):
        yield dict(
            group=group,
            **{
                k: s[k]
                for k in "manifests required_fields npz exact_keys shape float32_shape".split()
            },
        )


if __name__ == "__main__":
    save(Path(sys.argv[2]), list(check(Path(sys.argv[1]))))
