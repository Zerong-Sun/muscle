"""Byte-check the sealed inputs; independently replay all RNG streams and decisions."""
import argparse
import json
import math

import analysis as a
import numpy as np
import pyarrow.parquet as pq

import kernels as k
import stress as s
from reference import audit
from run import HERE, digest, sha


def equal(stored, row, skip=()):
    for key, value in row.items():
        if key in skip:
            continue
        if isinstance(value, (float, np.floating)):
            assert math.isclose(float(stored[key]), value, abs_tol=2e-12, rel_tol=2e-12), key
        else:
            assert str(stored[key]) == str(value), (key, stored[key], value)


def artifact(folder, path):
    f = HERE / folder / path
    return json.loads(f.read_text())


def tables(folder):
    tab = pq.read_table(HERE/folder/"weights.parquet", use_threads=False, pre_buffer=False)
    z = tab["z"].to_numpy()
    np.testing.assert_allclose(tab["x"].to_numpy(), k.position(z), atol=1e-14, rtol=1e-14)
    w = tab["weight"].to_numpy()
    assert (tab["rep"].to_numpy() == 0).all()
    m = tab["m"].to_numpy()
    name = tab["method"].to_numpy()
    answer = {}
    for val in set(m):
        for label in set(name):
            mask = (m == val) & (name == label)
            if mask.any():
                assert np.isclose(w[mask].sum(), 1.0, rtol=0, atol=1e-12)
                answer[int(val), label] = (z[mask], w[mask])
    return answer


def verify(strict=False):
    exact = 0

    def retained(old, z, w, expected):
        assert digest(*old) == expected
        for x, y in zip(old, (z, w), strict=True):
            np.testing.assert_allclose(x, y, atol=2e-12, rtol=2e-12)

    main, analysis, challenge = (HERE / f for f in ("results", "assessment", "challenge"))
    a.integrity(main)
    proof = artifact("assessment", "accounting.json")
    assert proof["manifest"] == sha(main/"manifest.json")
    original = analysis / "analysis.py.txt"
    assert proof["program"] == sha(original)
    assert original.read_bytes().split(b'if __name__ ==')[0] == (
        HERE / "analysis.py").read_bytes().split(b'if __name__ ==')[0]
    mappings = [(proof["tables"], analysis), (artifact("challenge", "manifest.json")["outputs"], challenge),
                (artifact("challenge", "plan.json")["inputs"], HERE)]
    for files, base in mappings:
        for name, expected in files.items():
            assert sha(base/name) == expected
    for label, records in zip(["answers", "balance", "overlap"], audit(), strict=True):
        for saved, replay in zip(a.read(main/(label+".csv")), records, strict=True):
            equal(saved, replay)
    core = a.read(main/"runs.csv")
    stages = iter(a.read(main/"stages.csv"))
    weights = tables("results")
    for saved in core:
        m, n, rep = [int(saved[q]) for q in ("m", "n", "rep")]
        method = saved["method"]
        z, w, counts, replay = k.sample(method, m, n, rep)
        exact += int(digest(z, w) == saved["output_sha"])
        equal(saved, {**counts, **k.diagnose(method, m, z, w)})
        for stage in replay:
            equal(next(stages), dict(m=m, method=method, n=n, rep=rep, **stage))
        if not rep and n == max(k.BUDGETS):
            retained(weights.pop((m, method)), z, w, saved["output_sha"])
    assert not weights and next(stages, None) is None
    metrics = iter(a.read(analysis/"metrics.csv"))
    selected = {}
    for saved in a.read(analysis/"summary.csv"):
        m, method, n = int(saved["m"]), saved["method"], int(saved["n"])
        valid = method not in {"missing", "no_reverse", "no_jac", "screen_only"}
        calculated = a.group(core, m, method, n, valid)
        equal(saved, calculated[0], {"gate_s", "gate_cpu_s", "total_wall_s", "total_cpu_s",
                                     "occ_ess_per_h", "mse_ess_per_h"})
        # Reuse the observed gate cost; replaying timing is not meaningful.
        if int(saved["passed"]):
            gate_adjust = (float(saved["gate_s"]) - calculated[0]["gate_s"]) / k.REPS
            calculated[0]["total_wall_s"] = calculated[0]["wall_s"] + float(saved["gate_s"])
            selected.setdefault((m, method), (*calculated[:3], calculated[3]+gate_adjust, calculated[4]))
        for item in calculated[1]:
            equal(next(metrics), item)
    assert next(metrics, None) is None
    for row in a.read(analysis / "comparisons.csv"):
        replay = a.compare(int(row["m"]), row["reference"], row["method"], selected, proof["fixed_s"])
        equal(row, replay)
    weights = tables("challenge")
    extra = a.read(challenge/"runs.csv")
    for saved in extra:
        n, rep = int(saved["n"]), int(saved["rep"])
        name, case = saved["method"], saved["case"]
        z = s.propose(name, n, rep)
        w, recalculated = s.evaluate(case, name, z)
        equal(saved, recalculated)
        exact += int(digest(z, w) == saved["sha"])
        if not rep and n == max(s.SIZES):
            retained(weights.pop((4, name+"_"+case)), z, w, saved["sha"])
    assert not weights
    for saved in a.read(challenge/"summary.csv"):
        n, case, name = int(saved["n"]), saved["case"], saved["method"]
        rows = [x for x in extra if x["n"] == str(n) and x["case"] == case and x["method"] == name]
        assert len(rows) == s.REPEATS
        y = np.array([[float(r["pb"]), float(r["p_window"])] for r in rows])
        loss = np.abs(y - s.solution(case))
        idx = np.random.default_rng([s.ROOT2, n]).integers(s.REPEATS, size=(9999, s.REPEATS))
        upper = np.quantile(loss[idx].mean(1), 1-.05/8, axis=0)
        ok = sum(float(r["ess_ratio"]) >= .08 and float(r["max_weight"]) <= .05
                 and float(r["ess_inner"]) >= 10 for r in rows)
        equal(saved, dict(ok_n=ok, pb_ucb=upper[0], window_ucb=upper[1],
                          no_hit_theory=s.no_hit(case, name, n),
                          passed=int(ok >= 30 and (upper <= [.02, .015]).all())))
    print(f"Byte-identical replays: {exact}/{len(core)+len(extra)}")
    if strict:
        assert exact == len(core) + len(extra)
    print(f"Full replay OK: {len(core)} initial + {len(extra)} challenge runs, all weights and gates.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--strict", action="store_true")
    verify(parser.parse_args().strict)
