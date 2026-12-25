"""Build round-specific ProteinMPNN residue biases for industrial enzyme residual activity."""

import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

AA = "ACDEFGHIKLMNPQRSTVWY"
HERE = Path(__file__).resolve().parent
WEIGHTS = (HERE / "weights.json").read_bytes()
W = json.loads(WEIGHTS)


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def unique(pairs):
    d = dict(pairs)
    check(len(d) == len(pairs), "duplicate JSON key")
    return d


def read_json(s):
    return json.loads(s, object_pairs_hook=unique)


def line(x, allow_nan=False):
    return json.dumps(x, allow_nan=allow_nan, separators=(",", ":")) + "\n"


def m2_delta(s, i, a):
    # Only the composition and two adjacent motif counts can change.
    delta = W["amino"][a] - W["amino"][s[i]]
    for j in (i - 1, i):
        if 0 <= j < len(s) - 1:
            before = s[j : j + 2]
            after = s[j] + a if j < i else a + s[j + 1]
            delta += W["motifs"].get(after, 0) - W["motifs"].get(before, 0)
    return delta / len(s)


def weight(mode, celsius):
    if mode == "m2":
        return 0.0
    if mode == "esm":
        return 1.0
    intercept, slope = W["gate"]
    return 1 / (1 + math.exp(-intercept - slope * celsius))


def esm_scorer(checkpoint, device):
    import numpy as np
    import torch

    sys.path.insert(0, str(HERE.parent))
    import mac_training_embeddings as enc

    if device == "cpu":
        torch.set_num_threads(min(4, torch.get_num_threads()))
    opts = SimpleNamespace(model="150m", device=device, checkpoint_dir=checkpoint, download=False)
    check(
        enc.CHECKPOINTS["150m"].weights_sha256 == W["checkpoint_sha256"],
        "unexpected checkpoint version",
    )
    model, tok = enc.load_model(opts, torch)

    def score(seqs):
        # Keep memory bounded, including for long chains using the training window convention.
        features = enc.extract_batch(model, tok, torch, seqs, device, 640)
        return (np.asarray(features, dtype=float) @ np.array(W["esm"])).tolist()

    return score


def sign(x):
    check(math.isfinite(x), "non-finite score")
    return (x > 1e-9) - (x < -1e-9)


def matrix(s, positions, w, scale, score, batch):
    rows = [[0.0] * 21 for _ in s]
    details = []
    if not positions:
        return rows, details
    check(
        set(s) <= set(AA), "selected chain has X/gaps: supply its complete sequence via --current"
    )
    base = score([s])[0] if w else None
    candidates = [(i, a) for i in positions for a in AA if a != s[i]]
    step = 1 if len(s) > 1022 else batch
    for start in range(0, len(candidates), step):
        chunk = candidates[start : start + step]
        values = score([s[:i] + a + s[i + 1 :] for i, a in chunk]) if w else [None] * len(chunk)
        for (i, a), value in zip(chunk, values, strict=True):
            m = m2_delta(s, i, a)
            e = value - base if w else None
            direction = (1 - w) * sign(m) + (w * sign(e) if w else 0.0)
            bias = scale * direction
            rows[i][AA.index(a)] = bias
            details.append([i + 1, s[i], a, m, e, direction, bias])
    return rows, details


def prepare(parsed, current, positions, fixed):
    seen = set()
    for x in parsed:
        name = x["name"]
        check(
            isinstance(name, str)
            and name
            and Path(name).name == name
            and name not in (".", "..")
            and name not in seen,
            "invalid or duplicate structure name",
        )
        seen.add(name)
        ids = [k[10:] for k in x if k.startswith("seq_chain_")]
        check(
            ids
            and all(len(c) == 1 for c in ids)
            and x["seq"] == "".join(x["seq_chain_" + c] for c in ids),
            f"{name}: inconsistent parsed chains",
        )
        for source in [current, positions, fixed]:
            check(
                isinstance(source.get(name, {}), dict) and set(source.get(name, {})) <= set(ids),
                f"{name}: unknown chain or invalid map",
            )
        for c in ids:
            key = "seq_chain_" + c
            orig = x[key]
            seq = current.get(name, {}).get(c, orig)
            check(
                isinstance(seq, str) and len(orig) == len(seq) > 0 and set(seq) <= set(AA + "-X"),
                f"{name}/{c}: invalid sequence or length",
            )
            check(
                all(b in AA or a == b for a, b in zip(orig, seq, strict=True)),
                "cannot introduce new gaps",
            )
            x[key] = seq
            coords = x["coords_chain_" + c]
            atoms = [coords[f"{atom}_chain_{c}"] for atom in ("N", "CA", "C", "O")]
            check(all(len(col) == len(seq) for col in atoms), "backbone length mismatch")
            available = set()
            for i, points in enumerate(zip(*atoms, strict=True)):
                check(all(len(p) == 3 for p in points), "expected 3D backbone coordinates")
                if orig[i] in AA and all(math.isfinite(t) for p in points for t in p):
                    available.add(i)

            def indices(d, name=name, c=c, seq=seq):
                vals = d.get(name, {}).get(c, [])
                check(
                    isinstance(vals, list)
                    and all(type(n) is int and 1 <= n <= len(seq) for n in vals)
                    and len(vals) == len(set(vals)),
                    f"{name}/{c}: invalid or repeated 1-based index",
                )
                return {n - 1 for n in vals}

            requested = indices(positions) if positions else available
            if positions:
                check(requested <= available, f"{name}/{c}: unavailable design position")
            selected = sorted(requested - indices(fixed))
            yield name, c, seq, selected
        x["seq"] = "".join(x["seq_chain_" + c] for c in ids)
    check(
        seen and all(set(source) <= seen for source in [current, positions, fixed]),
        "empty input or unknown structure",
    )


def export(args):
    check(
        25 <= args.celsius <= 60 and 8.5 <= args.ph <= 13 and 0.5 <= args.hours <= 24,
        "outside supported input ranges",
    )
    check(
        math.isfinite(args.sampling_temp)
        and args.sampling_temp > 0
        and math.isfinite(args.strength)
        and args.strength >= 0
        and args.batch > 0,
        "invalid sampling temperature, strength or batch size",
    )
    check(not args.out.exists(), "use a new output directory for each round")
    raw = args.parsed.read_bytes()
    parsed = [read_json(s) for s in raw.splitlines() if s.strip()]
    current, positions, fixed = [
        read_json(p.read_text()) if p else {} for p in (args.current, args.positions, args.fixed)
    ]
    check(all(isinstance(d, dict) for d in (current, positions, fixed)), "expected JSON objects")
    check(not args.positions or positions, "empty position map")
    tasks = list(prepare(parsed, current, positions, fixed))
    w = weight(args.model, args.celsius)
    for x in parsed:
        check(any(t[3] for t in tasks if t[0] == x["name"]), f"{x['name']}: no positions selected")
    check(
        all(not sel or set(s) <= set(AA) for _, _, s, sel in tasks),
        "resolve selected chain gaps/X with --current before scoring",
    )
    scorer = esm_scorer(args.checkpoint, args.device) if w else None
    scale = args.strength * args.sampling_temp
    matrices, locks, background = {}, {}, {}
    manifest = dict(
        schema=1,
        model=args.model,
        alphabet=AA + "X",
        esm_weight=w,
        exposure_celsius=args.celsius,
        ph=args.ph,
        hours=args.hours,
        temperature_extrapolation=args.celsius > 40,
        sampling_temp=args.sampling_temp,
        strength=args.strength,
        weights_sha256=digest(WEIGHTS),
        input_sha256=digest(raw),
        device=args.device if w else None,
        chains=[],
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.out.parent) as staging:
        dest = Path(staging) / "round"
        dest.mkdir()
        with (dest / "contrasts.csv").open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(
                [
                    "structure",
                    "chain",
                    "index1",
                    "current",
                    "candidate",
                    "m2_delta_pp",
                    "esm_delta_pp",
                    "direction_vote",
                    "bias",
                ]
            )
            for name, c, s, sel in tasks:
                print(f"{name}/{c}: {len(sel)} of {len(s)} positions", flush=True)
                rows, details = matrix(s, sel, w, scale, scorer, args.batch)
                matrices.setdefault(name, {})[c] = rows
                locks.setdefault(name, {})[c] = [
                    i + 1 for i in sorted(set(range(len(s))) - set(sel))
                ]
                background.setdefault(name, {})[c] = s
                manifest["chains"].append(
                    dict(
                        name=name,
                        chain=c,
                        length=len(s),
                        sequence_sha256=digest(s.encode()),
                        scored=len(sel),
                    )
                )
                writer.writerows([name, c, *row] for row in details)
        for filename, data in [
            ("bias_by_res.jsonl", matrices),
            ("fixed_positions.jsonl", locks),
            ("current.json", background),
        ]:
            (dest / filename).write_text(line(data))
        # Upstream uses NaN for missing backbone coordinates. Preserve these only in parsed input.
        (dest / "parsed.jsonl").write_text("".join(line(x, True) for x in parsed))
        manifest["files"] = {p.name: digest(p.read_bytes()) for p in sorted(dest.iterdir())}
        (dest / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
        dest.rename(args.out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("parsed", type=Path, help="parse_multiple_chains.py JSONL")
    p.add_argument("out", type=Path)
    for field in ["celsius", "ph", "hours", "sampling-temp"]:
        p.add_argument("--" + field, required=True, type=float)
    p.add_argument(
        "--strength",
        type=float,
        default=0.5,
        help="max absolute log-odds shift vs current amino acid",
    )
    p.add_argument("--model", choices=["temperature", "m2", "esm"], default="temperature")
    for field in ["checkpoint", "current", "positions", "fixed"]:
        p.add_argument("--" + field, type=Path)
    p.add_argument("--batch", type=int, default=4)
    p.add_argument("--device", choices=["cpu", "mps", "cuda"], default="cpu")
    try:
        export(p.parse_args())
    except (KeyError, ValueError, TypeError, OSError, ImportError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
