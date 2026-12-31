"""CPU replay of V16 measurements, finite design expectations, and charged time."""

# ruff: noqa: E402
from time import perf_counter

START = perf_counter()

import argparse
import importlib
import itertools
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
import trial16 as t

v = t.v
HERE = t.HERE
RESULT = HERE / "analysis"
V11 = HERE.parent / "v11"
METRICS = ("local", "full", "held", "open_fraction")
with patch.dict(sys.modules), patch.object(sys, "path", [str(V11), *sys.path]):
    for name in ("collective", "report"):
        sys.modules.pop(name, None)
    r = importlib.import_module("report")


def verify_table(observed, expected):
    for actual, item in zip(observed, expected, strict=True):
        assert actual.keys() == item.keys()
        for k, value in item.items():
            if isinstance(value, (float, np.floating)):
                np.testing.assert_allclose(float(actual[k]), value, rtol=1e-9, atol=1e-11)
            else:
                assert str(actual[k]) == str(value), k


def job(folder, i, receipt):
    name = "pilot" if i < 0 else t.tag(i)
    path = folder / (name + ".json")
    assert v.digest(path) == receipt
    log = v.read(path)
    assert log["index"] == i and log["digest"] == v.digest(folder / (name + ".npz"))
    assert log["cpu"] == {"Threads": "2", "DeterministicForces": "true"}
    assert log["system"] == v.read(t.V11 / "generate-0.json")["system"]
    assert log["allocation"] == (v.digest(folder / "allocation.json") if i >= 0 else None)
    shots = log["shots"]
    order = [(k, 0) for k in range(16)] if i < 0 else [(i, 1), (i, 2)]
    intervals = 4 if i < 0 else 40
    assert sum(row["elapsed_s"] for row in shots) <= log["simulation_s"]
    for row, (idx, stage) in zip(shots, order, strict=True):
        assert row["seed"] == t.seed(idx, stage, 0) and row["noise"] == t.seed(idx, stage, 1)
        assert (row["index"], row["stage"], row["steps"]) == (idx, stage, intervals * 50)
        assert row["elapsed_s"] > 0
    with np.load(folder / (name + ".npz")) as z:
        assert all(np.isfinite(z[key]).all() for key in z.files)
        paths, energy = z["paths"], z["thermo"]
        assert paths.shape == (len(shots), intervals + 1, 56, 3)
        assert energy.shape == (len(shots), intervals + 1, 2)
        assert z["ends"].shape == (len(shots), 797, 3)
        ca = np.load(v.A)["ca"]
        np.testing.assert_array_equal(z["ends"][:, ca], paths[:, -1])
        expected = t.starting_points()[[k for k, _ in order]][:, ca]
        np.testing.assert_allclose(paths[:, 0], expected, rtol=0, atol=1e-5)
    return paths, energy, log


def freeze_check(folder):
    lock = v.read(folder / "allocation.json")
    for name in ("freeze.json", "pilot.npz", "pilot.json", "design.csv", "pairs.csv"):
        assert v.digest(folder / name) == lock["files"][name]
    assert v.read(folder / "freeze.json") == t.frozen()
    assert lock["order"] == np.random.default_rng(t.ROOT + 1).permutation(16).tolist()
    pilot = job(folder, -1, lock["files"]["pilot.json"])
    decisions, pairs = t.allocate(*pilot[:2])
    verify_table(t.rows(folder / "design.csv"), decisions)
    verify_table(t.rows(folder / "pairs.csv"), pairs)
    return pilot, decisions, pairs


def axes():
    assert (
        v.digest(r.model.REF) == "d927904a45d288f891ae2ea9b261f236c200df299ef0700c0f958fe71a74d126"
    )
    refs = np.load(r.model.REF)["refs"][2:]
    contacts = r.model.contacts()
    edges = v.read(t.V11 / "edges.json")
    used = {(e["i"], e["j"]) for e in edges}
    withheld = np.array([p for p in contacts if tuple(p) not in used])
    assert (len(contacts), len(withheld)) == (1185, 1155)
    return [(p, r.learn_axis(refs, p)) for p in (contacts, withheld)]


def first_pass(state):
    """Record detection frames. An unobserved exit before entry is not at risk."""
    opened = state == 1
    if len(opened) < 2 or not np.isin(state, [-1, 0, 1]).all():
        raise ValueError("invalid classification")
    entry = next((j for j in range(1, len(state)) if opened[j - 1] and opened[j]), None)
    leave = (
        None
        if entry is None
        else next(
            (j for j in range(entry + 2, len(state)) if not opened[j - 1] and not opened[j]), None
        )
    )
    back = (
        None
        if leave is None
        else next((j for j in range(leave + 2, len(state)) if opened[j - 1] and opened[j]), None)
    )
    return dict(
        initial_open=int(opened[0]),
        first_open_ps="" if entry is None else entry / 10,
        open_censored=int(entry is None),
        exit_at_risk=int(entry is not None),
        first_exit_ps="" if leave is None else leave / 10,
        exit_censored=int(leave is None),
        exit_followup_ps=""
        if entry is None
        else ((len(opened) - 1 if leave is None else leave) - entry) / 10,
        first_return_ps="" if back is None else back / 10,
        observed_open_fraction=float(opened[1:].mean()),
        state_trace="".join({1: "O", 0: "I", -1: "C"}[z] for z in state),
    )


def segments(batch, ref, projections):
    paths, thermal, record = batch
    x = paths.astype(float)
    state = r.model.states(x)
    stats, _, _, _ = r.ev.measure(x, ref, "v16", 0.1)
    scores = [r.score(x, pairs, axis) for pairs, axis in projections]
    output = []
    for j, s in enumerate(record["shots"]):
        p = stats[j]
        row = dict(
            candidate_id=t.tag(s["index"]),
            phase="pilot" if s["stage"] == 0 else "validation",
            replica=max(0, s["stage"] - 1),
            seed=s["seed"],
            noise_seed=s["noise"],
            duration_ps=s["steps"] * 0.002,
            steps=s["steps"],
            run_s=s["elapsed_s"],
            **first_pass(state[j]),
            physical=int(p["structure"]),
            final3=int(p["final3"]),
            score_1185=float(scores[0][j, -3:].min()),
            score_1155=float(scores[1][j, -3:].min()),
            score_1185_initial=float(scores[0][j, 0]),
            score_1155_initial=float(scores[1][j, 0]),
            end_temperature_K=float(thermal[j, -1, 1]),
            peak_temperature_K=float(thermal[j, :, 1].max()),
            initial_potential_kj_mol=float(thermal[j, 0, 0]),
            end_potential_kj_mol=float(thermal[j, -1, 0]),
        )
        for key in (
            "min_adj_nm",
            "max_adj_nm",
            "nonadj_nm",
            "end_native",
            "end_rmsd_nm",
            "end_rg_nm",
            "c_to_o",
            "o_to_c",
        ):
            row[key] = p[key]
        output.append(row)
    return output


def outcomes(rows):
    local = all(z["physical"] and z["final3"] for z in rows)
    return dict(
        local=int(local),
        full=int(local and min(z["score_1185"] for z in rows) >= 0.5),
        held=int(local and min(z["score_1155"] for z in rows) >= 0.5),
        open_fraction=float(np.mean([z["observed_open_fraction"] for z in rows])),
    )


def candidate(initial, pre, deep, cost):
    assert len(deep) == 2 and len(pre) == 1
    row = dict(initial, cold_s=cost)
    for prefix, group in (("pilot", pre), ("truth", deep)):
        for name, num in outcomes(group).items():
            row[prefix + "_" + name] = num
    for mode in t.MODES:
        weight = initial["pick_" + mode] / initial["p_" + mode]
        row["weight_" + mode] = weight
        for k in METRICS:
            row[f"ht_{mode}_{k}"] = weight * row["truth_" + k]
    return row


def enumerate_policy(mode, rows, pairs):
    """Probability distribution over the exact 6^4 independent block draws."""
    prob = np.array([s["probability"] for s in pairs if s["mode"] == mode]).reshape(4, 6)
    np.testing.assert_allclose(prob.sum(1), 1.0)
    index = np.asarray(list(itertools.product(range(6), repeat=4)))
    likelihood = prob[np.arange(4), index].prod(1)
    np.testing.assert_allclose(likelihood.sum(), 1)
    mask = t.INCIDENCE[index].reshape(-1, 16)
    p = np.array([s["p_" + mode] for s in rows])
    np.testing.assert_allclose(likelihood @ mask, p)
    assert np.min(p) >= 0.125 - 1e-12 and (mask.sum(1) == 8).all()
    draws = [i for i, s in enumerate(rows) if s["pick_" + mode]]
    assert len(draws) == 8
    info = []
    cost_per_candidate = np.asarray([s["cold_s"] for s in rows])
    for metric in METRICS:
        y = np.array([s["truth_" + metric] for s in rows])
        counts = mask @ y
        ht = mask @ (y / p) / 16
        goal = y.mean()
        np.testing.assert_allclose(likelihood @ ht, goal, atol=1e-12)
        avg = likelihood @ counts
        realized = sum(rows[i][f"ht_{mode}_{metric}"] for i in draws) / 16
        realized_naive = y[draws].mean()
        info.append(
            dict(
                mode=mode,
                metric=metric,
                pool_mean=goal,
                observed_sum=y[draws].sum(),
                observed_raw=realized_naive,
                observed_ht=realized,
                raw_error=realized_naive - goal,
                ht_error=realized - goal,
                expected_sum=avg,
                expected_raw=avg / 8,
                expected_ht=likelihood @ ht,
                raw_bias=avg / 8 - goal,
                raw_mse=likelihood @ ((counts / 8 - goal) ** 2),
                ht_variance=likelihood @ ((ht - goal) ** 2),
                zero_probability=likelihood[counts == 0].sum(),
                expected_propagation_s=likelihood @ (mask @ cost_per_candidate),
            )
        )
    return info


def validate_source(folder):
    wall = v.read(folder / "completed.json")
    assert wall["allocation"] == v.digest(folder / "allocation.json")
    order = v.read(folder / "allocation.json")["order"]
    assert [row["index"] for row in wall["ledger"]] == order
    assert sorted(order) == list(range(16))
    return wall


def verify_evaluation_inputs():
    files = [
        HERE / "score16.py",
        V11 / "report.py",
        V11 / "collective.py",
        HERE.parent / "v8/evaluate.py",
        r.model.REF,
        t.V11 / "edges.json",
        V11 / "analysis/costs.json",
        V11 / "analysis/clocks.csv",
    ]
    for b in range(4):
        files += [t.V11 / f"generate-{b}.json"]
    return {str(p.relative_to(HERE.parents[1])): v.digest(p) for p in files}


def accounting(wall, candidates, analysis_s):
    legacy = v.read(V11 / "analysis/costs.json")["generate"]
    old_clocks = [r for r in t.rows(V11 / "analysis/clocks.csv") if r["arm"] == "generate"]
    # Partial historical accounting is separate from the entire V11 batch.
    prep = legacy["dev_training_s"] + sum(
        float(c[k]) for c in old_clocks for k in ("setup_s", "generate_s", "screen_s")
    )
    full = legacy["total_s"]
    total = sum(j["cold_s"] for j in wall["ledger"])
    shared = wall["elapsed_s"] - total
    bookkeeping = shared - wall["pilot_s"] - wall["setup_s"] - wall["dispatch_s"]
    assert bookkeeping >= 0
    fees = dict(
        observed_all_jobs_s=wall["elapsed_s"],
        controller_s=bookkeeping,
        input_and_freeze_s=wall["setup_s"],
        pilot_s=wall["pilot_s"],
        allocation_s=wall["dispatch_s"],
        analysis_s=analysis_s,
        all_s=wall["elapsed_s"] + analysis_s,
        legacy_generation_components_s=prep,
        legacy_all_v11_s=full,
    )
    for mode in t.MODES:
        selected = [r for r in candidates if r["pick_" + mode]]
        charged = sum(j["cold_s"] for j in selected)
        fee = shared + charged + analysis_s
        fees[mode + "_s"] = fee
        fees[mode] = dict(
            steps=3200 + 32000,
            selected_s=charged,
            not_selected_s=total - charged,
            expected_s=shared + analysis_s + sum(j["p_" + mode] * j["cold_s"] for j in candidates),
            with_generation_components_s=fee + prep,
            with_entire_v11_s=fee + full,
        )
    fees["uniform_excluding_pilot_s"] = fees["uniform_s"] - wall["pilot_s"]
    fees["full_excluding_pilot_and_lottery_s"] = (
        fees["all_s"] - wall["pilot_s"] - wall["dispatch_s"]
    )
    return fees


def analyze(folder, dest=None):
    wall = validate_source(folder)
    pilot, decisions, pairs = freeze_check(folder)
    starter = np.load(v.A)
    ref = starter["x0"][starter["ca"]]
    projection = axes()
    pre = segments(pilot, ref, projection)
    records = list(pre)
    entries = []
    logs = []
    for i in range(16):
        worker = next(row for row in wall["ledger"] if row["index"] == i)
        data = job(folder, i, worker["receipt"])
        deep = segments(data, ref, projection)
        records.extend(deep)
        row = candidate(decisions[i], [pre[i]], deep, worker["cold_s"])
        entries.append(row)
        log = data[2]
        assert sum(log[k] for k in ("setup_s", "simulation_s", "archive_s")) < worker["cold_s"]
        logs.append(
            dict(
                candidate_id=t.tag(i),
                execution_index=wall["ledger"].index(worker),
                cold_s=worker["cold_s"],
                setup_s=log["setup_s"],
                simulation_s=log["simulation_s"],
                archive_s=log["archive_s"],
                receipt=worker["receipt"],
            )
        )
    assert len({z[k] for z in records for k in ("seed", "noise_seed")}) == 96
    assert sum(z["steps"] for z in records) == 67200
    result = {mode: enumerate_policy(mode, entries, pairs) for mode in t.MODES}
    checks = {}
    for a, b in zip(result["adaptive"], result["uniform"], strict=True):
        assert a["metric"] == b["metric"]
        checks[a["metric"]] = bool(
            a["expected_sum"] > b["expected_sum"] + 1e-12
            and a["ht_variance"] <= b["ht_variance"] + 1e-12
        )
    validation = [r for r in records if r["phase"] == "validation"]
    summary = dict(
        candidates=16,
        pilot_steps=3200,
        long_steps=64000,
        successes={k: sum(row["truth_" + k] for row in entries) for k in METRICS[:3]},
        entered=sum(1 - r["open_censored"] for r in validation),
        initially_open=sum(r["initial_open"] for r in validation),
        exited=sum(1 - r["exit_censored"] for r in validation),
        returned=sum(r["first_return_ps"] != "" for r in validation),
        physical=sum(r["physical"] for r in validation),
        final_open3=sum(r["final3"] for r in validation),
        closed_to_open=sum(r["c_to_o"] for r in validation),
        open_to_closed=sum(r["o_to_c"] for r in validation),
        improves_both=checks,
        supports_100x=False,
    )
    tables = dict(
        candidates=entries,
        segments=records,
        clocks=logs,
        expectation=result["adaptive"] + result["uniform"],
    )
    if dest:
        dest.mkdir(parents=True, exist_ok=False)
        for label, rows in tables.items():
            t.table(dest / (label + ".csv"), rows)
        v.save(dest / "decision.json", summary)
        inputs = verify_evaluation_inputs()
        fee = accounting(wall, entries, perf_counter() - START)
        v.save(dest / "costs.json", fee)
        v.save(
            dest / "manifest.json",
            dict(
                completed=v.digest(folder / "completed.json"),
                inputs=inputs,
                files={p.name: v.digest(p) for p in sorted(dest.iterdir())},
            ),
        )
        print(fee)
    return summary, tables


def verify(folder=t.OUT, dest=RESULT):
    frozen = v.read(dest / "manifest.json")
    assert frozen["completed"] == v.digest(folder / "completed.json")
    assert frozen["inputs"] == verify_evaluation_inputs()
    for k, h in frozen["files"].items():
        assert v.digest(dest / k) == h
    fresh, tables = analyze(folder)
    assert v.read(dest / "decision.json") == fresh
    for k, records in tables.items():
        verify_table(t.rows(dest / (k + ".csv")), records)
    charged = v.read(dest / "costs.json")
    rebuilt = accounting(validate_source(folder), tables["candidates"], charged["analysis_s"])
    assert charged == rebuilt
    return fresh


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--src", type=Path, default=t.OUT)
    cli.add_argument("--dest", type=Path, default=RESULT)
    arg = cli.parse_args()
    print(verify(arg.src, arg.dest) if arg.check else analyze(arg.src, arg.dest)[0])
