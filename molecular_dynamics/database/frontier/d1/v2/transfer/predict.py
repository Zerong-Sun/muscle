"""Frozen inference. The sequence route takes no evaluation coordinates as input."""

from datetime import datetime
from hashlib import sha256
import json
from pathlib import Path
import sys
from time import perf_counter, process_time
import numpy as np
from ...v1 import model, panel
from ..correlated import OLD, generate

HERE = Path(__file__).resolve().parent
DEVELOPMENT = ("1e8rA00", "1gcyA02", "1ha8A00", "1kloA01", "1kwgA03")
AA = dict(
    zip(
        "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
        model.AA,
        strict=True,
    ),
    HSD="H",
    HSE="H",
    HSP="H",
)
TEMPS = (320, 348, 379, 413, 450)


def inputs(out):
    sequences, coords, lineage = {}, {}, []
    core = panel.read(HERE.parent.parent / "v1/classification.csv")
    for r in panel.read(HERE / "external.csv"):
        d = r["domain"]
        path = out / "data" / (d + ".pdb")
        lines = [
            s
            for s in path.read_text().splitlines()
            if s.startswith(("ATOM", "HETATM")) and s[12:16].strip() == "CA"
        ]
        seq = "".join(AA[s[17:21].strip()] for s in lines)
        digest = sha256(seq.encode()).hexdigest()
        axis = (
            "family" if r["cath"].rsplit(".", 1)[0] in {a["topology"] for a in core} else "topology"
        )
        if (
            len(seq) != int(r["n"])
            or seq in sequences.values()
            or axis != r["axis"]
            or any(
                a["sequence_sha256"] == digest
                or r["cath"] == a["superfamily"]
                or d[:4] == a["root_id"][:4]
                for a in core
            )
        ):
            raise ValueError("leakage or wrong split")
        prep = out / d / "prep.npz"
        if panel.sha(prep) != json.loads(prep.with_suffix(".json").read_text())["sha256"]:
            raise ValueError("changed preparation")
        with np.load(prep) as f:
            coords[d] = f["x0"][f["ca"]].astype(float)
        if coords[d].shape != (len(seq), 3):
            raise ValueError("chain length")
        sequences[d] = seq
        lineage.append(
            dict(
                domain=d,
                axis=axis,
                cath=r["cath"],
                seq_hash=digest,
                n=len(seq),
                pdb_hash=panel.sha(path),
                prep_hash=panel.sha(prep),
                training_allowed=0,
            )
        )
    dest = out / "input"
    dest.mkdir()
    panel.table(dest / "split.csv", lineage)
    panel.dump(dest / "sequences.json", sequences)
    np.savez_compressed(dest / "prepared.npz", **coords)


def templates():
    expected = json.loads((OLD / "freeze.json").read_text())["files"]["panel.npz"]
    panel.check(OLD, {"panel.npz": expected})
    with np.load(OLD / "panel.npz") as p:
        return {d: (str(p[d + "_seq"]), p[d + "_A"].astype(float)) for d in DEVELOPMENT}


def nearest(seq, bank):
    # Select the most similar contiguous window, preferring complete coverage.
    n = len(seq)
    if not 5 <= n <= max(len(s) for s, _ in bank.values()) + 1:
        raise ValueError("sequence length outside benchmark")
    scores = []
    for d, (s, _) in bank.items():
        for k in range(max(1, len(s) - n + 1)):
            identity = sum(a == b for a, b in zip(seq, s[k : k + n], strict=False)) / n
            scores.append((max(0, n - len(s)), -identity, d, k))
    missing, neg, d, k = min(scores)
    a = bank[d][1][k : k + n].copy()
    if missing:
        a = np.vstack((a, a[-1] + a[-2] - a[-3]))
    return a, dict(template=d, offset=k, identity=-neg, extended=missing)


def predict(seq, temp, w, seed, *, start=None, bank=None):
    if temp not in TEMPS or not set(seq) <= set(model.AA):
        raise ValueError("unsupported")
    if start is None:
        a, _ = nearest(seq, bank if bank is not None else templates())
    else:
        a = np.asarray(start, dtype=float)
    if not np.isfinite(a).all() or a.shape != (len(seq), 3):
        raise ValueError("input coordinates")
    x = model.encode(a, seq)
    xyz = generate(a, x, w, seed, rho=0.0, scale=np.sqrt(temp / 320.0))
    if not np.isfinite(xyz).all():
        raise ValueError("nonfinite prediction")
    return xyz.astype(np.float32)


def emit(fit, seq_file, dest, prepared=None):
    meta = json.loads((fit / "freeze.json").read_text())
    panel.check(fit, meta["files"])
    dest.mkdir(parents=True)
    sequences = json.loads(seq_file.read_text())
    if prepared is None:
        starts = {}
    else:
        with np.load(prepared) as f:
            starts = dict(f)
        if set(starts) != set(sequences):
            raise ValueError("missing structure")
    pred, ledger, bank = {}, [], templates()
    with np.load(fit / "weights.npz") as weights:
        for d, seq in sequences.items():
            _, retrieval = nearest(seq, bank)
            for row in panel.read(fit / "jobs.csv"):
                if not starts and row["label"] not in panel.ARMS:
                    continue
                key = row["job"]
                temps = TEMPS if starts and row["label"] in panel.ARMS else TEMPS[:2]
                for temp in temps:
                    t, c = perf_counter(), process_time()
                    name = f"{d}__{temp}__{key}"
                    pred[name] = predict(
                        seq, temp, weights[key], int(row["seed"]), start=starts.get(d), bank=bank
                    )
                    ledger.append(
                        dict(
                            key=name,
                            domain=d,
                            temperature_K=temp,
                            label=row["label"],
                            seed=row["seed"],
                            sequence_only=int(not starts),
                            wall_s=perf_counter() - t,
                            cpu_s=process_time() - c,
                            **({} if starts else retrieval),
                        )
                    )
    np.savez_compressed(dest / "predictions.npz", **pred)
    panel.table(dest / "jobs.csv", ledger)
    panel.dump(
        dest / "freeze.json",
        dict(
            frozen=datetime.now().astimezone().isoformat(),
            files={p.name: panel.sha(p) for p in sorted(dest.iterdir())},
            fit=panel.sha(fit / "freeze.json"),
            sequences=panel.sha(seq_file),
            prepared=panel.sha(prepared) if prepared else None,
            code=panel.sha(Path(__file__)),
        ),
    )


if __name__ == "__main__":
    out = Path(sys.argv[1])
    if sys.argv[2] == "input":
        inputs(out)
    elif sys.argv[2] in ("sequence", "start"):
        emit(
            out / "fit",
            out / "input/sequences.json",
            out / sys.argv[2],
            out / "input/prepared.npz" if sys.argv[2] == "start" else None,
        )
    else:
        raise ValueError("mode")
