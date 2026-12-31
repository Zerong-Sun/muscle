"""Post-run V8 scoring. Only this module reads the public mdCATH reference."""

# ruff: noqa: E402
from time import perf_counter

START = perf_counter()

import argparse
import csv
from pathlib import Path

import numpy as np
import trial as t

HERE = t.HERE
REFERENCE = t.INTERNAL / "data/1gcyA02.npz"
RESULT = HERE / "analysis"
ARMS = ("direct", "generate")
LABEL = {0: "middle", 1: "open", -1: "closed"}


def table(path, rows):
    with path.open("x", newline="") as fp:
        out = csv.DictWriter(fp, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def read_rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def classify(d):
    if not np.isfinite(d).all() or d.shape[-1] != 3:
        raise ValueError("three finite contact distances required")
    return (d >= 0.83).all(-1).astype(int) - (d < 0.77).all(-1).astype(int)


def events(state, stride, tag):
    """Count transitions only within one unbiased segment. Never join replicates."""
    if not np.isin(state, [-1, 0, 1]).all():
        raise ValueError("unknown state")
    edge = np.r_[0, np.nonzero(np.diff(state))[0] + 1, len(state)]
    runs = []
    entered = []
    for i, j in zip(edge[:-1], edge[1:], strict=True):
        s = int(state[i])
        confirmed = s != 0 and j - i >= 2
        if confirmed and (not entered or s != entered[-1]):
            entered.append(s)
        runs.append(
            dict(
                path=tag,
                state=LABEL[s],
                first=int(i),
                last=int(j - 1),
                frames=int(j - i),
                span_ps=float(j - i - 1) * stride,
                left_edge=bool(i == 0),
                right_edge=bool(j == len(state)),
                confirmed=bool(confirmed),
            )
        )
    switches = np.diff(entered)
    return dict(
        path=tag,
        frames=len(state),
        stride_ps=stride,
        closed=int(np.sum(state == -1)),
        opened=int(np.sum(state == 1)),
        middle=int(np.sum(state == 0)),
        first_core=LABEL[entered[0]] if entered else "none",
        c_to_o=int(np.sum(switches == 2)),
        o_to_c=int(np.sum(switches == -2)),
        roundtrip=bool(len(switches) >= 2),
        final3=bool(np.all(state[-3:] == 1) and len(state) >= 3),
        any3=any(r["state"] == "open" and r["frames"] >= 3 for r in runs),
    ), runs


def align(x, ref):
    a = x.astype(float) - x.astype(float).mean(-2, keepdims=True)
    b = ref - ref.mean(0)
    u, _, vh = np.linalg.svd(a.swapaxes(-1, -2) @ b)
    u[..., :, -1] *= np.linalg.det(u @ vh)[..., None]
    return a @ (u @ vh), b


def measure(paths, ref, label, stride):
    assert paths.ndim == 4 and paths.shape[-2:] == (56, 3) and np.isfinite(paths).all()
    # Framewise quantities and a non-target structural comparison.
    x, b = align(paths, ref)
    rmsd = np.sqrt(np.sum((x - b) ** 2, axis=-1).mean(-1))
    rg = np.sqrt(np.sum(x * x, axis=-1).mean(-1))
    ij = t.PAIRS
    d = np.linalg.norm(x[..., ij[:, 0], :] - x[..., ij[:, 1], :], axis=-1)
    state = classify(d)
    i, j = np.triu_indices(56, k=3)
    d0 = np.linalg.norm(ref[i] - ref[j], axis=-1)
    native = (j - i >= 4) & (d0 < 0.77)
    excluded = np.array([(u, v) in set(map(tuple, ij)) for u, v in zip(i, j, strict=True)])
    pairs = np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1)
    retained = (pairs[..., native] <= 0.95).mean(-1)
    adjacent = np.linalg.norm(np.diff(x, axis=-2), axis=-1)
    a_min = adjacent.min((1, 2))
    a_max = adjacent.max((1, 2))
    other = pairs.min((1, 2))
    qualify = (a_min >= 0.28) & (a_max <= 0.44) & (other >= 0.25) & (retained[:, -1] >= 0.70)
    summary = []
    logs = []
    for k in range(len(x)):
        tag = f"{label}-{k}" if label == "reference" else f"{label}-{k // 8}-{(k // 2) % 4}-{k % 2}"
        stats, spans = events(state[k], stride, tag)
        logs.extend(spans)
        summary.append(
            dict(
                **stats,
                min_adj_nm=float(a_min[k]),
                max_adj_nm=float(a_max[k]),
                nonadj_nm=float(other[k]),
                end_native=float(retained[k, -1]),
                end_rmsd_nm=float(rmsd[k, -1]),
                end_rg_nm=float(rg[k, -1]),
                end_contact_nm=float(d[k, -1].mean()),
                structure=bool(qualify[k]),
            )
        )
    obs = dict(
        mean_rmsd_nm=float(rmsd.mean()),
        mean_rg_nm=float(rg.mean()),
        mean_native=float(retained.mean()),
        mean_contact_nm=float(d.mean()),
        n_native=int(native.sum()),
        native_nontarget=int((native & ~excluded).sum()),
        near_nontarget=int(((d0 >= 0.77) & (d0 < 1.2) & (j - i >= 4) & ~excluded).sum()),
    )
    for k in (
        "frames",
        "closed",
        "opened",
        "middle",
        "c_to_o",
        "o_to_c",
        "roundtrip",
        "structure",
        "final3",
        "any3",
    ):
        obs[k] = sum(r[k] for r in summary)
    for s in ("open", "closed"):
        spans = [r["span_ps"] for r in logs if r["confirmed"] and r["state"] == s]
        obs[s + "_episodes"] = len(spans)
        obs[s + "_median_span_ps"] = float(np.median(spans)) if spans else 0.0
        obs[s + "_max_span_ps"] = max(spans, default=0.0)
        obs[s + "_edge_episodes"] = sum(
            r["confirmed"] and r["state"] == s and (r["left_edge"] or r["right_edge"]) for r in logs
        )
    occup = (pairs < 0.8).mean((0, 1))
    masks = dict(
        native=native & ~excluded, near=(d0 >= 0.77) & (d0 < 1.2) & (j - i >= 4) & ~excluded
    )
    return summary, logs, obs, {name: occup[m] for name, m in masks.items()}


def verify_records(folder):
    wall = t.read(folder / "wall.json")
    freeze = t.read(folder / "freeze.json")
    assert t.digest(folder / "freeze.json") == wall["freeze"]
    assert freeze["source"] == t.source() and freeze["seed"] == t.ROOT
    assert [(v["block"], v["arm"]) for v in wall["ledger"]] == t.ORDER
    assert t.digest(REFERENCE) == "d927904a45d288f891ae2ea9b261f236c200df299ef0700c0f958fe71a74d126"
    return wall


def load_arm(folder, wall, arm, ca, base):
    clocks = []
    trajectories = []
    thermals = []
    slots = []
    for row in wall["ledger"]:
        if row["arm"] != arm:
            continue
        b = row["block"]
        file = folder / f"{arm}-{b}.json"
        assert row["sha"] == t.digest(file)
        q = t.read(file)
        assert q["digest"] == t.digest(file.with_suffix(".npz"))
        assert q["arm"] == arm and q["block"] == b and q["steps"] == 5200
        assert q["context"] == "CPU" and q["props"]["Threads"] == "2"
        assert q["energy_diff"] <= 0.05 and q["force_relative"] <= 1e-5
        clock = {k: v for k, v in q.items() if k.endswith("_s") and k != "segment_s"}
        assert 0 < sum(clock.values()) <= row["seconds"]
        clocks.append(
            dict(
                arm=arm,
                block=b,
                wall_s=row["seconds"],
                **clock,
                system=q["system"],
                steps=q["steps"],
            )
        )
        with np.load(file.with_suffix(".npz"), allow_pickle=False) as z:
            assert all(np.isfinite(z[k]).all() for k in z.files)
            paths = z["paths"]
            n = 13 if arm == "generate" else 14
            assert paths.shape == (4, 2, n, 56, 3) and z["thermo"].shape == (4, 2, n, 2)
            x = z["candidates"]
            assert x.shape == (4, 797, 3)
            assert z["ends"].shape == (4, 2, 797, 3)
            np.testing.assert_array_equal(paths[:, :, -1], z["ends"][:, :, ca])
            np.testing.assert_allclose(
                paths[:, :, 0], np.repeat(x[:, None, ca], 2, axis=1), atol=1e-5, rtol=0
            )
            if arm == "direct":
                np.testing.assert_array_equal(x, np.repeat(base[None], 4, axis=0))
                assert len(z["guide"]) == 0
            else:
                assert z["guide"].shape == (8, 56, 3)
                np.testing.assert_array_equal(z["guide"][1::2], x[:, ca].astype(np.float32))
            orig = np.linalg.norm(x[:, ca[t.PAIRS[:, 0]]] - x[:, ca[t.PAIRS[:, 1]]], axis=2)
            np.testing.assert_allclose(orig, z["distances"])
            np.testing.assert_array_equal(classify(orig) == 1, z["opened"])
            for j, ds in enumerate(orig):
                slots.append(
                    dict(
                        arm=arm,
                        block=b,
                        slot=j,
                        target_nm=t.TARGETS[j] if arm == "generate" else 0.0,
                        d1=float(ds[0]),
                        d2=float(ds[1]),
                        d3=float(ds[2]),
                        start=LABEL[classify(ds)],
                    )
                )
            trajectories.extend(paths.reshape(-1, n, 56, 3))
            thermals.append(z["thermo"])
    return np.stack(trajectories), np.stack(thermals), slots, clocks


def summarize(paths, ref, arm, thermal, slots, external):
    segments, runs, obs, occup = measure(paths, ref, arm, 0.1)
    for i, s in enumerate(slots):
        pair = segments[2 * i : 2 * i + 2]
        for criterion in ("final3", "any3"):
            s[criterion] = all(u[criterion] and u["structure"] for u in pair)
        s["first_ok"] = pair[0]["final3"] and pair[0]["structure"]
        s["repeat_ok"] = pair[1]["final3"] and pair[1]["structure"]
    for field in ("final3", "any3", "first_ok", "repeat_ok"):
        obs["slots_" + field] = sum(s[field] for s in slots)
    obs["start_open"] = sum(s["start"] == "open" for s in slots)
    obs["start_middle"] = sum(s["start"] == "middle" for s in slots)
    for name in ("native", "near"):
        obs[name + "_contact_mae"] = float(np.abs(occup[name] - external[name]).mean())
    obs["mean_final_temperature_K"] = float(thermal[:, :, :, -1, 1].mean())
    obs["max_temperature_K"] = float(thermal[..., 1].max())
    return segments, runs, obs


def accounting(wall, slots, shared, individual):
    subprocess = sum(f["seconds"] for f in wall["ledger"])
    controller = wall["elapsed_s"] - subprocess
    assert controller >= 0 and min(individual.values()) > 0 and shared > 0
    charges = {}
    for arm in ARMS:
        elapsed = [r["seconds"] for r in wall["ledger"] if r["arm"] == arm]
        group_costs = np.cumsum(elapsed) + controller + shared + individual[arm]
        charges[arm] = dict(
            cold_s=float(sum(elapsed)),
            controller_s=controller,
            shared_analysis_s=shared,
            individual_analysis_s=individual[arm],
            cumulative_s=group_costs.tolist(),
            total_s=float(group_costs[-1]),
        )
    cap = min(row["total_s"] for row in charges.values())
    for arm in ARMS:
        budget = charges[arm]
        ng = sum(1 for k in budget["cumulative_s"] if k <= cap)
        eligible = [s for s in slots if s["arm"] == arm and s["block"] < ng]
        budget.update(
            common_cap_s=cap,
            blocks_in_cap=ng,
            slots_in_cap=len(eligible),
            final3_in_cap=sum(r["final3"] for r in eligible),
            any3_in_cap=sum(r["any3"] for r in eligible),
        )
    return charges


def evaluate(folder, dest=None):
    wall = verify_records(folder)
    packet = np.load(t.A)
    x0, ca = packet["x0"], packet["ca"]
    ref = x0[ca]
    x = np.load(REFERENCE)["refs"]
    assert x.shape == (5, 400, 56, 3)
    segments, runs, reference, external = measure(x, ref, "reference", 1000.0)
    if dest is not None:
        dest.mkdir(parents=True, exist_ok=False)
    summary = dict(reference=reference)
    slots = []
    costs = []
    individual = {}
    for arm in ARMS:
        tick = perf_counter()
        p, thermal, tests, clocks = load_arm(folder, wall, arm, ca, x0)
        rows, episodes, obs = summarize(p, ref, arm, thermal, tests, external)
        summary[arm] = obs
        segments.extend(rows)
        runs.extend(episodes)
        slots.extend(tests)
        costs.extend(clocks)
        individual[arm] = perf_counter() - tick
    assert len({r["system"] for r in costs}) == 1
    results = dict(segments=segments, residences=runs, slots=slots, clocks=costs)
    if dest is not None:
        for key, data in results.items():
            table(dest / (key + ".csv"), data)
        t.save(dest / "summary.json", summary)
        fees = accounting(
            wall, slots, perf_counter() - START - sum(individual.values()), individual
        )
        t.save(dest / "costs.json", fees)
        t.save(
            dest / "manifest.json",
            dict(
                wall=t.digest(folder / "wall.json"),
                analysis=t.digest(Path(__file__)),
                reference=t.digest(REFERENCE),
                files={p.name: t.digest(p) for p in sorted(dest.iterdir())},
            ),
        )
        print(fees)
    return summary, results


def check(folder=t.OUT, result=RESULT):
    log = t.read(result / "manifest.json")
    assert log["wall"] == t.digest(folder / "wall.json")
    assert log["analysis"] == t.digest(Path(__file__))
    assert log["reference"] == t.digest(REFERENCE)
    for k, d in log["files"].items():
        assert d == t.digest(result / k)
    summary, tables = evaluate(folder)
    recorded = t.read(result / "summary.json")
    for key, stats in summary.items():
        assert recorded[key].keys() == stats.keys()
        for name, value in stats.items():
            np.testing.assert_allclose(value, recorded[key][name], rtol=1e-9, atol=1e-11)
    for name, rows in tables.items():
        for actual, expected in zip(read_rows(result / (name + ".csv")), rows, strict=True):
            assert actual.keys() == expected.keys()
            for field, value in expected.items():
                if isinstance(value, (float, np.floating)):
                    np.testing.assert_allclose(float(actual[field]), value, rtol=1e-9, atol=1e-11)
                else:
                    assert actual[field] == str(value)
    costs = t.read(result / "costs.json")
    fees = accounting(
        t.read(folder / "wall.json"),
        tables["slots"],
        costs["direct"]["shared_analysis_s"],
        {arm: costs[arm]["individual_analysis_s"] for arm in ARMS},
    )
    assert costs == fees
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--src", type=Path, default=t.OUT)
    parser.add_argument("--dest", type=Path, default=RESULT)
    parser.add_argument("--check", action="store_true")
    opt = parser.parse_args()
    print(check(opt.src, opt.dest) if opt.check else evaluate(opt.src, opt.dest)[0])
