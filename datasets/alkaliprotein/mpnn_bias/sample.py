"""Run one vanilla ProteinMPNN round and prepare each sampled background for rescoring."""

import argparse
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

if __package__:
    from .export_bias import AA, check, digest, line, read_json
else:
    from export_bias import AA, check, digest, line, read_json


def unpack(folder, backgrounds, fixed, count):
    designs = [{} for _ in range(count)]
    for name, chains in backgrounds.items():
        check(Path(name).name == name and name not in (".", ".."), "invalid structure name")
        data = (folder / "seqs" / (name + ".fa")).read_text().splitlines()
        check(
            len(data) == 2 * (1 + count) and data[0].startswith(">" + name + ","),
            "unexpected ProteinMPNN FASTA",
        )
        order = sorted(chains)
        check(
            data[1] == "/".join(chains[c].replace("-", "X") for c in order),
            "sequence order mismatch",
        )
        for design, seq in zip(designs, data[3::2], strict=True):
            design[name] = {}
            for c, s in zip(order, seq.split("/"), strict=True):
                orig = chains[c]
                check(len(s) == len(orig) and set(s) <= set(AA + "X"), "unexpected sequence")
                fixed_indices = {i - 1 for i in fixed[name][c]}
                check(
                    all(s[i] == orig[i].replace("-", "X") for i in fixed_indices),
                    "fixed position changed",
                )
                design[name][c] = "".join(
                    orig[i] if i in fixed_indices else a for i, a in enumerate(s)
                )
    return designs


def sample(snapshot, root, out, count, seed):
    check(count > 0 and 1 <= seed <= 2**32 - 1, "need positive count and a nonzero 32-bit seed")
    check(not out.exists(), "use a new output directory")
    manifest = read_json((snapshot / "manifest.json").read_text())
    files = ["parsed.jsonl", "fixed_positions.jsonl", "bias_by_res.jsonl", "current.json"]
    for f in files:
        check(
            digest((snapshot / f).read_bytes()) == manifest["files"][f], f + " changed after export"
        )
    check(manifest["alphabet"] == AA + "X", "column order mismatch")
    script = root / "protein_mpnn_run.py"
    check(script.is_file(), "ProteinMPNN runner missing")
    backgrounds = read_json((snapshot / "current.json").read_text())
    fixed = read_json((snapshot / "fixed_positions.jsonl").read_text())
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp) / "sample"
        subprocess.run(
            [
                sys.executable,
                str(script),
                "--jsonl_path",
                str(snapshot / "parsed.jsonl"),
                "--fixed_positions_jsonl",
                str(snapshot / "fixed_positions.jsonl"),
                "--bias_by_res_jsonl",
                str(snapshot / "bias_by_res.jsonl"),
                "--sampling_temp",
                str(manifest["sampling_temp"]),
                "--seed",
                str(seed),
                "--num_seq_per_target",
                str(count),
                "--batch_size",
                "1",
                "--out_folder",
                str(dest),
            ],
            check=True,
        )
        for i, design in enumerate(unpack(dest, backgrounds, fixed, count), 1):
            (dest / f"candidate_{i}.json").write_text(line(design))
        (dest / "run.json").write_text(
            line(
                dict(
                    seed=seed,
                    count=count,
                    runner_sha256=digest(script.read_bytes()),
                    matrix=manifest,
                )
            )
        )
        dest.rename(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ["snapshot", "proteinmpnn", "out"]:
        parser.add_argument(k, type=Path)
    parser.add_argument("--count", type=int, default=1)
    parser.add_argument("--seed", type=int, default=41)
    args = parser.parse_args()
    try:
        sample(args.snapshot, args.proteinmpnn, args.out, args.count, args.seed)
    except (KeyError, ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
