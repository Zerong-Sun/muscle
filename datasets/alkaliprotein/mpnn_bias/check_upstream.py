"""Numerical integration test against a local vanilla ProteinMPNN checkout."""

import argparse
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from export_bias import AA, line
from sample import sample


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upstream", type=Path)
    args = parser.parse_args()
    snapshot = Path(__file__).resolve().parent / "example"
    manifest = json.loads((snapshot / "manifest.json").read_text())
    seq = json.loads((snapshot / "current.json").read_text())["1XNB"]["A"]
    bias = json.loads((snapshot / "bias_by_res.jsonl").read_text())["1XNB"]["A"]
    temp = manifest["sampling_temp"]
    with TemporaryDirectory() as d:
        root = Path(d)
        sample(snapshot, args.upstream, root / "whole", 1, 41)
        fixed = root / "fixed.jsonl"
        fixed.write_text(line({"1XNB": {"A": list(range(2, len(seq) + 1))}}))
        zero = root / "zero.jsonl"
        zero.write_text(line({"1XNB": {"A": np.zeros_like(bias).tolist()}}))

        def run(tag, path):
            output = root / tag
            cmd = [
                sys.executable,
                str(args.upstream / "protein_mpnn_run.py"),
                "--jsonl_path",
                str(snapshot / "parsed.jsonl"),
                "--sampling_temp",
                str(temp),
                "--seed",
                "41",
                "--num_seq_per_target",
                "1",
                "--save_probs",
                "1",
                "--fixed_positions_jsonl",
                str(fixed),
                "--out_folder",
                str(output),
            ]
            if path:
                cmd += ["--bias_by_res_jsonl", str(path)]
            subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
            with np.load(output / "probs/1XNB.npz") as f:
                sequence = "".join((AA + "X")[i] for i in f["S"][0])
                assert sequence[1:] == seq[1:]
                return f["probs"], sequence

        p, s = run("base", None)
        q, t = run("zero", zero)
        assert s == t and np.array_equal(p, q)
        actual, _ = run("biased", snapshot / "bias_by_res.jsonl")
        expected = p[0, 0] * np.exp(np.array(bias[0]) / temp)
        expected /= expected.sum()
        err = np.max(abs(expected - actual[0, 0]))
        assert err < 1e-6 and np.max(abs(actual - p)) > 1e-6
        print("Full run, fixed positions and zero bias passed. Maximum probability error:", err)


if __name__ == "__main__":
    main()
