"""Replace only policy.proposals and stage the exact v1 search in an A-only directory."""

import ast
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "v1"
FILES = ["search.py", "model.py", "policy.py", "propagate.cpp", "PROTOCOL.md"]
PANELS = {
    "domains": HERE.parent / "v3/domains",
    "heldout": HERE.parent / "v2/heldout",
    "experimental": HERE.parent / "v3/experimental",
    "trajectory": HERE.parent / "v3/trajectory",
    "crystal": HERE / "crystal/exploratory",
    "additional": HERE / "additional",
    "replicas": HERE / "replicas",
}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def symbols(source):
    return {n.name: ast.dump(n) for n in ast.parse(source).body if isinstance(n, ast.FunctionDef)}


def make(stage, method):
    for name in FILES:
        shutil.copyfile(OLD / name, stage / name)
    if method == "base":
        return
    policy = stage / "policy.py"
    source = policy.read_text()
    folder = HERE.parent / "v3" if method == "selective" else HERE
    new = (folder / method / "generator.py").read_text()
    for node in ast.parse(new).body:
        if isinstance(node, ast.Import):
            assert [q.name for q in node.names] == ["numpy"]
        elif isinstance(node, ast.ImportFrom):
            assert node.module == "model" and all(
                q.name in ("rms", "align", "norm") for q in node.names
            )
        elif not isinstance(node, (ast.FunctionDef, ast.Expr)):
            raise ValueError("no initialization outside generator")
    assert "proposals" in symbols(new)
    assert set(symbols(new)) & set(symbols(source)) == {"proposals"}
    replaced = (
        source[: source.index("def proposals(")]
        + new
        + "\n\n"
        + source[source.index("def select(") :]
    )
    for fn, tree in symbols(source).items():
        if fn != "proposals":
            assert symbols(replaced)[fn] == tree
    policy.write_text(replaced)
    for name in set(FILES) - {"policy.py"}:
        assert sha(OLD / name) == sha(stage / name)


def run(panel, method, dest):
    dest = Path(dest).resolve()
    if dest.exists():
        raise FileExistsError(dest)
    if panel in ("crystal", "replicas"):
        protocol = json.loads((HERE / "protocol.json").read_text())
        assert method in protocol["methods"]
        for name, v in protocol["files"].items():
            assert sha(HERE / name) == v, name
        assert sha(PANELS[panel] / "seal.sha256") == protocol["panels"][panel]
    with tempfile.TemporaryDirectory() as td:
        t = Path(td)
        make(t, method)
        (t / "public").mkdir()
        for f in sorted((PANELS[panel] / "public").glob("*.npy")):
            shutil.copyfile(f, t / "public" / f.name)
        env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "PYTHONHOME")}
        env.update(VECLIB_MAXIMUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        subprocess.run(
            [sys.executable, "-B", "search.py", "public", str(dest)], cwd=t, env=env, check=True
        )
    print("receipt", sha(dest / "freeze.json"))


if __name__ == "__main__":
    run(*sys.argv[1:])
