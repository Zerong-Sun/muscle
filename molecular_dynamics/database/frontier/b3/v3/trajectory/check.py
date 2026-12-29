"""Verify source contacts, endpoint gates and selected windows without reading any predictions."""

import csv
import hashlib
import sys
import tempfile
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

import numpy as np
from judge import _references, judge
from select_panel import DATA, DOMAINS, FRONT, HERE, csv_file, select, verify_inputs

sys.path.insert(0, str(HERE.parents[1] / "v1"))
from model import Geometry  # noqa: E402


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sources():
    records = []
    raw = {r["domain"]: r for r in read(FRONT / "sampling/source.csv")}
    with np.load(FRONT / "sampling/observations.npz") as bits:
        for name in DOMAINS:
            path = DATA / f"{name}.npz"
            with np.load(path) as data:
                x = data["refs"]
                a = data["initial"]
            i, j = bits[name + "_ij"].astype(int) - 1
            np.testing.assert_allclose(np.linalg.norm(a[i] - a[j], axis=-1) * 10, bits[name + "_r"])
            binary = np.unpackbits(bits[name + "_bits"][0], count=len(i), axis=-1).astype(bool)
            distance = np.linalg.norm(x[:, :, i] - x[:, :, j], axis=-1)
            disagreements = (distance < 0.8) != binary
            assert not np.any(disagreements & (abs(distance - 0.8) > 1e-6))
            records.append(
                dict(
                    domain=name,
                    n_ca=len(a),
                    replicas=len(x),
                    frames_per_replica=x.shape[1],
                    pairs=len(i),
                    binary_checks=binary.size,
                    borderline=int(disagreements.sum()),
                    local_sha256=digest(path),
                    upstream_sha256=raw[name]["sha256"],
                )
            )
    return records


def longest(mask):
    best = run = 0
    start = ""
    for i, flag in enumerate(mask):
        run = run + 1 if flag else 0
        if run > best:
            best = run
            start = i + 1 - run
    return best, start


def check(out):
    verify_inputs()
    cases = read(HERE / "cases.csv")
    by_name = {r["domain"]: r for r in read(HERE / "selection.csv") if int(r["selected"])}
    checks = []
    supports = []
    for rec in cases:
        name = rec["domain"]
        tag = rec["case"]
        a, b, delta, moving, kind = _references(tag)
        assert kind == rec["kind"]
        control = kind == "control"
        shifted = a.copy()
        shifted[:3] += 0.42
        shifted[-3:] -= 0.33
        mimic = b[:, [2, 0, 1]] + [3.0, -2.0, 4.0]
        group, match, error = judge(tag, np.stack([a, b, shifted, b * [-1.0, 1.0, 1.0], mimic]))
        assert group == kind
        assert list(match) == [control, True, control, False, True]
        assert max(error[[1, 4]]) < 1e-12
        for malformed in [a, a[None, :-1], np.full_like(a[None], np.nan)]:
            try:
                judge(tag, malformed)
            except ValueError:
                continue
            raise AssertionError("Malformed case accepted")
        g = Geometry(a)
        legal, kept, changes, rms = g.features(b)
        exact = bool(legal and kept >= 0.70 and changes >= 3 and rms >= 0.15)
        assert exact != control
        others = [q for q in cases if q["case"] != tag and q["n_ca"] == rec["n_ca"]]
        cross = []
        for r in others:
            public = np.load(HERE / "public" / (r["case"] + ".npy"))
            _, matched, err = judge(tag, public[None])
            cross.append(float(err[0]))
            if not control:
                assert not matched[0]
        checks.append(
            dict(
                case=tag,
                kind=kind,
                ab_nm=round(float(rms), 7),
                moving=int(moving.sum()),
                maximum_nm=round(float(delta.max()), 7),
                legal=int(legal),
                kept=round(float(kept), 7),
                changed=int(changes),
                exact_B_static=int(exact),
                A_match=int(match[0]),
                B_match=int(match[1]),
                end_only=int(match[2]),
                mirror_B=int(match[3]),
                rigid_B=int(match[4]),
                nearest_other_public_to_B_nm=round(min(cross), 7) if cross else "",
            )
        )
        if control:
            continue
        row = by_name[name]
        assert abs(rms - float(row["ab_nm"])) <= 5.1e-8
        with np.load(DATA / (name + ".npz")) as z:
            runs = z["refs"]
        assert np.array_equal(a, runs[0, int(row["a_frame"])])
        assert np.array_equal(b, runs[int(row["b_rep"]), int(row["b_frame"])])
        for rep, x in enumerate(runs):
            legal, retained, changed, rms_a = g.features(x)
            _, match, rms_b = judge(tag, x)
            mask = match & legal & (retained >= 0.70)
            stable, start = longest(mask[50:])
            strict = mask & (rms_a >= 0.15) & (changed >= 3)
            stricter, strict_start = longest(strict[50:])
            if rep in (3, 4):
                assert stable == int(row[f"n{rep}"])
                assert stable >= 3 and start + 50 == int(row[f"start{rep}"])
            if rep == int(row["b_rep"]):
                i = int(row["b_frame"])
                start_b = int(row["start"])
                stop_b = start_b + int(row["segment"])
                assert start_b <= i < stop_b and mask[start_b:stop_b].all()
                assert start_b == 0 or not mask[start_b - 1]
                assert stop_b == len(mask) or not mask[stop_b]
            supports.append(
                dict(
                    case=tag,
                    replica=rep,
                    screen_support=int(rep in (3, 4)),
                    window_start=50,
                    window_end=399,
                    matched_frames=int(mask[50:].sum()),
                    longest=stable,
                    first_of_longest=start + 50 if stable else "",
                    matched_and_exact=int(strict[50:].sum()),
                    longest_and_exact=stricter,
                    first_exact=strict_start + 50 if stricter else "",
                    nearest_B_nm=round(float(rms_b[50:].min()), 7),
                    rms_A_010_frames=int((rms_a[50:] <= 0.10).sum()),
                )
            )
    csv_file(out / "sources.csv", sources())
    csv_file(out / "checks.csv", checks)
    csv_file(out / "support.csv", supports)


def verify():
    for line in (HERE / "seal.sha256").read_text().splitlines():
        h, relative = line.split("  ")
        p = HERE / relative
        if digest(p) != h:
            raise ValueError(f"Changed panel file {relative}")
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        out = Path(tmp)
        with redirect_stdout(StringIO()):
            select(out)
        check(out)
        from sensitivity import diagnose

        diagnose(out)
        for f in out.rglob("*"):
            if f.is_file():
                assert digest(f) == digest(HERE / f.relative_to(out)), f
    print("OK: hashes, source contacts, exact gates, duplicate-frame and counterexample checks")


if __name__ == "__main__":
    if sys.argv[1:] == ["--init"]:
        check(HERE)
    else:
        verify()
