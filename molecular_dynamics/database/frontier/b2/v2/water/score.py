"""Score frozen water coordinates with NumPy. Running without --write is read-only."""

import argparse
import csv
import io
import json
import os
from collections import Counter
from pathlib import Path

import numpy as np
from add_control import extra
from run import DATA, DEFAULT, HERE, STRIDE, V1, N, digest, inputs, source

C = json.loads((HERE / "criteria.json").read_text())


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def distances(frames, pairs):
    i, j = pairs
    return np.linalg.norm(frames[..., i, :] - frames[..., j, :], axis=-1)


def changed(base, frames, pairs):
    lo, hi = C["open_from_lt_nm"], C["open_to_ge_nm"]
    a, b = distances(base, pairs), distances(frames, pairs)
    return ((a < lo) & (b >= hi)) | ((a >= hi) & (b < lo))


def group(pairs, mask):
    return (
        int(mask.sum()) >= C["min_group_pairs"]
        and np.unique(pairs[:, mask]).size >= C["min_unique_sites"]
    )


def signed_volume(x, indices):
    ca, n, c, cb = (x[..., a, :] for a in indices)
    return (np.cross(n - ca, c - ca) * (cb - ca)).sum(-1)


def rg(x):
    return np.sqrt(((x - x.mean(-2, keepdims=True)) ** 2).sum(-1).mean(-1))


def displacement(base, frames):
    s = C["skip_ends"]
    p, q = base[s:-s], frames[..., s:-s, :]
    p = p - p.mean(0)
    q = q - q.mean(-2, keepdims=True)
    u, _, v = np.linalg.svd(q.swapaxes(-1, -2) @ p)
    u[..., :, -1] *= np.sign(np.linalg.det(u @ v))[..., None]
    return np.linalg.norm(q @ (u @ v) - p, axis=-1).max(-1)


def interior(n):
    e = C["skip_ends"]
    return np.array(np.triu_indices(n - 2 * e, C["min_sep"])) + e


def audit(folder, row, case, base):
    """Verify topology, full-solvent endpoints and saved solute frames."""
    file = folder / (row["run"] + ".npz")
    check(row["sha256"] == digest(file), "Bad file digest: " + str(file))
    x, ca = source(case)
    n = len(x)
    with np.load(file) as z:
        frames, hydrated = z["protein"], z["hydrated"]
        atoms = z["atom"][:n]
        res = z["residue_index"][:n]
        temp, u = z["temperature_K"], z["energy_kj_mol"]
        bonds = z["bonds"]
        np.testing.assert_array_equal(ca, z["ca"])
        np.testing.assert_array_equal(ca, np.flatnonzero(atoms == "CA"))
        np.testing.assert_array_equal(z["step"], np.arange(0, N + 1, STRIDE))
        np.testing.assert_allclose(
            (x - x.mean(0)) @ z["rotation"], hydrated[:n], rtol=0, atol=1e-11
        )
        np.testing.assert_allclose(z["rotation"].T @ z["rotation"], np.eye(3), atol=1e-12)
        np.testing.assert_allclose(np.linalg.det(z["rotation"]), 1.0)
        np.testing.assert_array_equal(z["relaxed"][:n], frames[0])
        np.testing.assert_array_equal(z["end"][:n], frames[-1])
        check(
            hydrated.shape == z["end"].shape == z["relaxed"].shape == (row["atoms"], 3),
            "Missing solvent coordinates",
        )
        check(
            all(
                np.isfinite(z[k]).all()
                for k in ("hydrated", "relaxed", "end", "protein", "energy_kj_mol", "temperature_K")
            ),
            "Nonfinite",
        )
        check(np.linalg.det(z["box"]) > 0 and row["water"] > 0, "Empty cell")
        check(
            frames.shape == (N // STRIDE + 1, n, 3) and len(frames) == len(temp) == len(u),
            "Trajectory shape mismatch",
        )
    bonds = bonds[(bonds < n).all(1)]
    expected = np.loadtxt(DATA / (case["domain"] + ".bonds"), dtype=int)
    np.testing.assert_array_equal(bonds, expected)
    chirals = []
    for k in np.unique(res):
        ix = np.flatnonzero(res == k)
        names = dict(zip(atoms[ix], ix, strict=True))
        if "CB" in names:
            chirals.append([names[a] for a in ("CA", "N", "C", "CB")])
    ids = np.asarray(chirals).T
    xyz = np.concatenate((hydrated[None, :n], frames))
    flips = (signed_volume(x, ids) * signed_volume(xyz, ids) <= 0).sum(-1)
    ss = bonds[(atoms[bonds] == "SG").all(1)].T
    max_ss = distances(xyz, ss).max(axis=1, initial=0)
    trace = xyz[:, ca]
    min_ca = distances(trace, np.triu_indices(len(ca), 1)).min(-1)
    max_adj = np.linalg.norm(np.diff(trace, axis=1), axis=-1).max(-1)
    rg_dev = abs(rg(trace) / rg(base) - 1)
    ok = (
        (flips <= C["chiral_flip_limit"])
        & (max_ss <= C["ss_length_max_nm"])
        & (min_ca >= C["ca_min_nm"])
        & (max_adj <= C["adjacent_ca_max_nm"])
        & (rg_dev <= C["max_abs_relative_rg"])
    )
    row.update(
        velocity_seed=row["seed"] + 2,
        thermostat_seed=row["seed"] + 1,
        data_path=file.name,
        parent_id=case.get("record_id", case["domain"] + "_A"),
        array_key="protein",
        coordinate_unit="nm",
        timestep_ps=C["dt_ps"],
        save_interval_ps=C["dt_ps"] * STRIDE,
        split="development",
        temperature_K=320,
        ph_missing=True,
        force_field="ff14SB",
        solvent="TIP3P",
        integrator="LangevinMiddle",
        platform="CPU",
        gpu_device_s=0,
        min_K=temp.min(),
        max_K=temp.max(),
        initial_K=temp[0],
        tail_mean_K=temp[-C["tail_samples"] :].mean(),
        tail_min_K=temp[-C["tail_samples"] :].min(),
        tail_max_K=temp[-C["tail_samples"] :].max(),
        max_chiral_flips=flips.max(),
        max_ss_nm=max_ss.max() if ss.size else None,
        ss_bonds=ss.shape[1],
        min_ca_nm=min_ca.min(),
        max_adjacent_nm=max_adj.max(),
        max_rg_change=rg_dev.max(),
        intact=int(ok.all()),
        valid_structure=bool(ok.all()),
        valid_population=False,
        valid_time=False,
        valid_force=False,
    )
    return trace, ok


def labels(pairs, mask):
    return " ".join(f"{i + 1}-{j + 1}" for i, j in pairs[:, mask].T)


def summarize_case(case, base, paths, details):
    """Masks always refer to identical residue identities and signed directions."""
    key, domain = case["key"], case["domain"]
    control = domain + "_A"
    is_a = case["kind"] == "A"
    pairs = interior(len(base))
    if not is_a:
        pairs = np.array([list(map(int, p.split("-"))) for p in case["pairs"].split()]).T - 1
        check(
            np.all(pairs[1] - pairs[0] >= C["min_sep"])
            and pairs.min() >= C["skip_ends"]
            and pairs.max() < len(base) - C["skip_ends"],
            "Invalid pair set",
        )
    meta = dict(domain=domain, key=key, kind=case["kind"], source=case.get("record_id", ""))
    if any((name, rep) not in paths for name in (key, control) for rep in (1, 2)):
        return [dict(**meta, step=step, error="missing_replica") for step in C["checkpoints"]]
    z, ok = (np.stack(a) for a in zip(paths[key, 1], paths[key, 2], strict=True))
    az, aok = (np.stack(a) for a in zip(paths[control, 1], paths[control, 2], strict=True))
    masks, controls = changed(base, z, pairs), changed(base, az, pairs)
    # Frame 0 is hydrated. Frame 1 is relaxed, at zero MD time.
    hydrated = masks[:, 0].all(0)
    relaxed = hydrated & masks[:, 1].all(0)
    if not is_a:
        check(hydrated.all() and group(pairs, hydrated), "Does not match the v1 list")
    shift = displacement(base, z)
    result = []
    for step in C["checkpoints"]:
        end = 2 + step // STRIDE
        tail = slice(end - C["tail_samples"], end)
        within = ok[:, :end].all()
        control_ok = aok[:, :end].all()
        replica = masks[:, tail].all(1)
        common = replica.all(0)
        at_a = controls[:, tail].all(axis=(0, 1))
        stage = common if is_a else common & relaxed
        strict = masks[:, :end].all(axis=(0, 1))
        same = bool(within and group(pairs, stage))
        disp = min(shift[:, tail].min(), shift[:, :2].min()) if not is_a else shift[:, tail].min()
        loss = ""
        if not same and not is_a:
            loss = (
                "integrity" if not within else "relaxation" if not group(pairs, relaxed) else "md"
            )
        r = dict(
            **meta,
            step=step,
            ps=step * C["dt_ps"],
            error="",
            intact=int(within),
            monitored_pairs=pairs.shape[1],
            hydrated_pairs=int(hydrated.sum()),
            relaxed_pairs=int(relaxed.sum()),
            relaxed_group=int(group(pairs, relaxed)),
            rep1_tail=int(group(pairs, replica[0])),
            rep2_tail=int(group(pairs, replica[1])),
            same_tail_group=int(group(pairs, common)),
            kept_pairs=int(stage.sum()),
            same_group=int(same),
            retained_pair_ids=labels(pairs, stage),
            large=int(same and disp > C["large_gt_nm"]),
            min_max_shift_nm=float(disp),
            all_samples=int(within and group(pairs, strict)) if not is_a else None,
            a_tail_pairs=int(at_a.sum()),
            a_tail_group=int(control_ok and group(pairs, at_a)),
            a_tail_pair_ids=labels(pairs, at_a),
            loss=loss,
        )
        result.append(r)
        if not is_a and step == N:
            for k, (i, j) in enumerate(pairs.T):
                details.append(
                    dict(
                        domain=domain,
                        key=key,
                        i=i + 1,
                        j=j + 1,
                        change="open" if np.linalg.norm(base[i] - base[j]) < 0.77 else "close",
                        hydrated=int(hydrated[k]),
                        relaxed=int(relaxed[k]),
                        rep1_tail=int(replica[0, k]),
                        rep2_tail=int(replica[1, k]),
                        kept=int(stage[k]),
                        every_sample=int(strict[k]),
                        a_tail=int(at_a[k]),
                    )
                )
    return result


def analyze(folder):
    plan = json.loads((folder / "plan.json").read_text())
    check(plan["code"] == digest(HERE / "run.py"), "Runner differs from version used")
    supplement = json.loads((folder / "control_plan.json").read_text())
    check(
        supplement["code"] == digest(HERE / "add_control.py")
        and supplement["runner"] == plan["code"],
        "Changed control runner",
    )
    cases, paths = inputs()
    check(plan["cases"] == cases, "Changed cases")
    check(plan["source"] == {os.path.relpath(p, HERE): digest(p) for p in paths}, "Changed inputs")
    other, files = extra()
    check(
        [other] == supplement["cases"]
        and supplement["source"] == {os.path.relpath(p, HERE): digest(p) for p in files},
        "Changed fifth control",
    )
    cases.append(other)
    plan["jobs"] += supplement["jobs"]
    bykey = {case["key"]: case for case in cases}
    check(len(bykey) == len(cases) == 22, "Missing cases")
    bases = {}
    for n in {c["domain"] for c in cases}:
        with np.load(V1 / "inputs" / (n + ".npz")) as z:
            bases[n] = z["x0"][z["ca"]]
    paths, costs, details, scores = {}, [], [], []
    check(
        len(plan["jobs"]) == 44
        and len({s + d for _, _, s in plan["jobs"] for d in (0, 1, 2)}) == 132,
        "Repeated seed",
    )
    check(
        {(k, r) for k, r, _ in plan["jobs"]} == {(k, r) for k in bykey for r in (1, 2)},
        "Incomplete grid",
    )
    for key, rep, seed in plan["jobs"]:
        tag = f"{key}_{rep}"
        row = json.loads((folder / (tag + ".json")).read_text())
        check(
            (key, rep, seed, tag) == (row["key"], row["rep"], row["seed"], row["run"]),
            "Job mismatch",
        )
        costs.append(row)
        if not row["error"]:
            check(row["steps"] == N and (key, rep) not in paths, "Repeated or incomplete job")
            paths[key, rep] = audit(folder, row, bykey[key], bases[row["domain"]])
    for case in cases:
        scores.extend(summarize_case(case, bases[case["domain"]], paths, details))
    panel = []
    for name in sorted(bases):
        for step in C["checkpoints"]:
            same = [r for r in scores if r["domain"] == name and r["step"] == step]
            sub = [r for r in same if r["kind"] == "review"]
            a = next(r for r in same if r["kind"] == "A")
            totals = {
                k: sum(r.get(k, 0) for r in sub)
                for k in (
                    "monitored_pairs",
                    "relaxed_pairs",
                    "kept_pairs",
                    "relaxed_group",
                    "same_group",
                    "large",
                    "all_samples",
                    "a_tail_group",
                )
            }
            panel.append(
                dict(
                    domain=name,
                    step=step,
                    starts=len(sub),
                    failures=sum(bool(r["error"]) for r in sub),
                    **totals,
                    control_any_group=a.get("same_group"),
                )
            )
    return dict(runs=costs, scores=scores, pairs=details, domains=panel)


def render(rows):
    stream = io.StringIO()
    fields = list(dict.fromkeys(k for row in rows for k in row))
    out = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
    out.writeheader()
    for row in rows:
        out.writerow(
            {k: f"{v:.6f}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()}
        )
    return stream.getvalue()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", nargs="?", type=Path, default=DEFAULT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    root = args.folder
    result = analyze(root)
    for name, rows in result.items():
        target = root / (name + ".csv")
        content = render(rows)
        if args.write:
            with target.open("x", newline="") as f:
                f.write(content)
        else:
            check(target.read_text() == content, "Changed table: " + name)
    durations = [
        json.loads((root / f).read_text())["wall_s"] for f in ("clock.json", "control_clock.json")
    ]
    print(
        "runs",
        len(result["runs"]),
        "failures",
        sum(bool(r["error"]) for r in result["runs"]),
        "wall_s_each_batch",
        durations,
        "cpu_s",
        sum(r["cpu_s"] for r in result["runs"]),
    )
    for step in C["checkpoints"]:
        r = [x for x in result["scores"] if x["kind"] == "review" and x["step"] == step]
        print(
            step,
            len(r),
            {
                k: sum(x.get(k, 0) for x in r)
                for k in ("relaxed_group", "same_group", "large", "all_samples", "a_tail_group")
            },
            Counter(x.get("loss", "error") for x in r),
        )


if __name__ == "__main__":
    main()
