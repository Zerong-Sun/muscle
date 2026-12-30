"""Stage search or evaluation in fresh, separate interpreters."""

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

V2 = Path(__file__).resolve().parent
OLD = V2.parent / "v1"


def patch(src, before, after):
    if src.count(before) != 1:
        raise RuntimeError("unexpected v1 source")
    return src.replace(before, after)


def make(base, revision, score):
    for f in ["model.py", "search.py", "propagate.cpp", "policy.py", "PROTOCOL.md"] + (
        ["evaluate.py", "readback.py"] if score else []
    ):
        shutil.copyfile(OLD / f, base / f)
    if revision == "local":
        model = base / "model.py"
        src = patch(
            model.read_text(),
            "        if radius.min() < MIN_A:",
            """        if radius.min() >= .085 and departure(self,tail):
            return "drift" if rms(tail,center).max()>WIDTH else "pass"
        if radius.min() < MIN_A:""",
        )
        model.write_text(src + "\n" + (V2 / "gate.py").read_text())
        p = base / "PROTOCOL.md"
        p.write_text(p.read_text() + "\n" + (V2 / "PLAN.md").read_text())
    if score:
        scorer = base / "evaluate.py"
        src = patch(
            scorer.read_text(),
            '    table(out / "validation.csv", confirmations)',
            """    if confirmations:
        table(out / "validation.csv", confirmations)
    else:
        (out / "validation.csv").write_text("run,case,kind,arm,seed,node,status\\n")""",
        )
        if revision == "local":
            src = "from model import departure\n" + patch(
                src,
                "changes >= 3 and dist >= MIN_A",
                "((changes >= 3 and dist >= MIN_A) or (dist>=.085 "
                "and departure(Geometry(a),b[None])))",
            )
        scorer.write_text(src)


def main(action, which, revision, dest, *args):
    assert action in ("search", "score", "audit") and revision in ("base", "local")
    panel = {"dev": OLD / "panel", "hold": V2 / "heldout"}[which]
    dest = Path(dest).resolve()
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        make(base, revision, action != "search")
        cmd = [sys.executable, "-B"]
        if action == "search":
            (base / "public").mkdir()
            for path in (panel / "public").glob("*.npy"):
                shutil.copyfile(path, base / "public" / path.name)
            cmd += ["search.py", "public", str(dest)]
        elif action == "audit":
            for name in ("diagnostic.py", "frontier.py", "followup.py"):
                shutil.copyfile(OLD / name, base / name)
            cmd += [
                "-c",
                """
from pathlib import Path
import sys
from diagnostic import analyze
from frontier import export
from followup import extend
sys.path.append(sys.argv[2])
run, panel = Path(sys.argv[1]), Path(sys.argv[3])
analyze(run,panel,run/"diagnostic")
export(run,panel,run/"frontier.csv")
extend(run,panel,run/"extended")
""",
                str(dest),
                str(panel.parent),
                str(panel),
            ]
        else:
            receipt, seal, *peer = args
            if which == "hold":
                if seal != "9e6bd0bcb592725a65de1e9e666a7d840b0c883836c293f2ee13472175e19d3b":
                    raise ValueError("heldout seal")
                partner = "hold-local" if revision == "base" else "hold-base"
                path = dest.parent / partner / "freeze.json"
                if peer != [hashlib.sha256(path.read_bytes()).hexdigest()]:
                    raise ValueError("missing paired freeze")
            cmd += [
                "-c",
                "from evaluate import score;import sys;from pathlib import Path;"
                + "sys.path.append(sys.argv[2]);"
                + "score(Path(sys.argv[1]),Path(sys.argv[3]),"
                + 'Path(sys.argv[1])/"scores",sys.argv[4],sys.argv[5])',
                str(dest),
                str(panel.parent),
                str(panel),
                receipt,
                seal,
            ]
        env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "PYTHONHOME")}
        env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
        subprocess.run(cmd, cwd=base, check=True, env=env)
        if action == "score":
            print(json.loads((dest / "scores/audit.json").read_text())["receipt"])


if __name__ == "__main__":
    main(*sys.argv[1:])
