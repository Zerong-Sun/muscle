"""Unit checks on held-out references and artificial negative frames only."""

import csv
import hashlib
import io
import re
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "exploratory"))
from criteria import run as eligibility  # noqa: E402
from judge import HERE, _references, judge  # noqa: E402
from rebuild import load, rebuild  # noqa: E402


def run():
    report = io.StringIO()
    out = csv.writer(report, lineterminator="\n")
    out.writerow(
        [
            "case",
            "label",
            "n_ca",
            "ab_nm",
            "moving_count",
            "moving_ab_nm",
            "a_match",
            "b_match",
            "terminal_a_match",
            "mirror_b_match",
        ]
    )
    for case in sorted(p.stem for p in (HERE / "public").glob("*.npy")):
        a, b, delta, moving, label = _references(case)
        terminal = a.copy()
        terminal[:3] += 0.4
        terminal[-3:] -= 0.4
        mimic = b[:, [2, 0, 1]] + [2, -6, 4]
        reflected = b * [-1, 1, 1]
        frames = np.stack((a, b, terminal, reflected, mimic))
        group, matches, errors = judge(case, frames)
        assert group == label and label in ("positive", "control")
        is_control = label == "control"
        np.testing.assert_array_equal(matches, [is_control, True, is_control, False, True])
        np.testing.assert_allclose(errors[[1, 4]], 0, atol=1e-12)
        np.testing.assert_allclose(errors[0], errors[2], atol=1e-12)
        for bad in [a, frames[:, :-1], np.full_like(frames, np.nan)]:
            try:
                judge(case, bad)
            except ValueError:
                continue
            raise AssertionError("invalid batch accepted")
        region = f"{np.sqrt(np.mean(delta[moving] ** 2)):.6f}" if moving.any() else ""
        out.writerow(
            [
                case,
                label,
                len(a),
                f"{errors[0]:.6f}",
                moving.sum(),
                region,
                *matches[:4].astype(int),
            ]
        )
    return report.getvalue()


if __name__ == "__main__":
    if sys.argv[1:] == ["--preview"]:
        print(run(), end="")
    else:
        for line in (ROOT / "seal.sha256").read_text().splitlines():
            expected, file = line.split("  ")
            if hashlib.sha256((ROOT / file).read_bytes()).hexdigest() != expected:
                raise ValueError(f"changed file: {file}")
        for ref in [
            "plan.sha256",
            "protocol.sha256",
            "supplement.sha256",
            "preregistered_empty/seal.sha256",
            "exploratory/seal.sha256",
        ]:
            source = ROOT / ref
            for line in source.read_text().splitlines():
                expected, file = line.split("  ", 1)
                assert hashlib.sha256((source.parent / file).read_bytes()).hexdigest() == expected
        original = (ROOT / "../../v1/panel/judge.py").read_text()
        assert (
            re.sub(r"(?m)^    if case_id not in .+$", "    if case_id not in ():", original)
            == (ROOT / "judge.py").read_text()
        )
        locked = (HERE / "judge.py").read_text()
        ids = [r["case"] for r in load(HERE / "cases.csv")]
        line = "    if case_id not in (" + ", ".join(f'"{case}"' for case in ids) + "):"
        assert re.sub(r"(?m)^    if case_id not in .+$", line, original) == locked
        if (
            run() != (HERE / "checks.csv").read_text()
            or eligibility() != (HERE / "criteria.csv").read_text()
        ):
            raise AssertionError("endpoint checks differ")
        assert {p.stem for p in (HERE / "public").glob("*.npy")} == set(ids)
        assert {p.stem for p in (HERE / "sealed").glob("*.npy")} == set(ids)
        with tempfile.TemporaryDirectory(dir=HERE) as work:
            root = Path(work)
            rebuild(root)
            for p in root.rglob("*"):
                if p.is_file() and p.read_bytes() != (ROOT / p.relative_to(root)).read_bytes():
                    raise AssertionError(f"rebuild mismatch {p}")
        print("Panel hashes, source reconstruction, gates, class and geometry checks passed.")
