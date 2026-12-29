"""B1 v2. Read only public records. Separate short-time diagnostics from state labels."""

import argparse
import csv
import hashlib
import json
import platform
import time
from collections import Counter
from datetime import datetime
from pathlib import Path

import numpy as np
import pyarrow
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
FRONT = HERE.parents[2]
ROOT = FRONT.parents[2]
B2 = FRONT / "b2/v1"
RUN = B2 / "results/2026-12-29_B2_001"
A2 = FRONT / "a2/v1/results/2026-12-29"
C5 = FRONT / "c5/v1"
CFG = json.loads((HERE / "design.json").read_text())
B = CFG["b2"]
C = CFG["c5"]
MASK = dict(valid_structure=False, valid_time=False, valid_population=False, valid_force=False)
INPUTS = {}
TIMES = []


def tick():
    return time.perf_counter(), time.process_time()


def elapsed(t):
    return dict(wall_s=time.perf_counter() - t[0], cpu_s=time.process_time() - t[1])


def check(ok, label):
    if not ok:
        raise ValueError(label)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def source(path, expected=None):
    name = str(path.relative_to(ROOT))
    digest = sha(path)
    check(digest == INPUTS.setdefault(name, digest), name)
    if expected is not None:
        check(digest == expected, name)
    return path


def read(path):
    return json.loads(source(path).read_text())


def rows(path):
    with source(path).open() as f:
        return list(csv.DictReader(f))


def save(path, tab):
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(tab[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(tab)


def interior(n):
    skip = B["exclude_terminal_residues"]
    return np.array(np.triu_indices(n - 2 * skip, B["min_sequence_separation"])) + skip


def shifted(ref, x, pairs):
    i, j = pairs
    d0 = np.linalg.norm(ref[i] - ref[j], axis=-1)
    d = np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1)
    lo, hi = B["cut_nm"] - B["buffer_nm"], B["cut_nm"] + B["buffer_nm"]
    return ((d0 < lo) & (d >= hi)) | ((d0 >= hi) & (d < lo))


def group(pairs, mask):
    return bool(mask.sum() >= B["min_pairs"] and np.unique(pairs[:, mask]).size >= B["min_sites"])


def rg(x):
    return np.sqrt(np.mean(np.sum((x - x.mean(axis=-2, keepdims=True)) ** 2, axis=-1), axis=-1))


def ids(pairs, mask):
    return " ".join(f"{i + 1}-{j + 1}" for i, j in pairs[:, mask].T)


def trace(pairs, signature, bits, rg_ok):
    # Intersection is monotone. Later pairs cannot repair an earlier loss.
    check(len(bits) and group(pairs, signature), "invalid initial group")
    kept = signature.copy()
    loss = None
    flag = []
    for k, (frame, ok) in enumerate(zip(bits, rg_ok, strict=True), 1):
        kept &= frame
        if loss is None and not (ok and group(pairs, kept)):
            loss = k
        flag.append(bool(ok and group(pairs, signature & frame)))
    return dict(
        entry_observed=False,
        last_intact_prefix_ps=round((loss - 1 if loss else len(bits)) * B["frame_interval_ps"], 3),
        first_loss_ps=None if loss is None else round(loss * B["frame_interval_ps"], 3),
        right_censored=loss is None,
        observed_until_ps=round(len(bits) * B["frame_interval_ps"], 3),
        group_at_last=flag[-1],
        group_again_after_loss=bool(loss and any(flag[loss:])),
        changes_01="".join(str(int(x)) for x in flag),
    )


def validate_segment(r):
    check(
        r["valid_structure"]
        and not any(r[k] for k in ("valid_time", "valid_population", "valid_force")),
        "A2 masks",
    )
    check(
        r["continuous"]
        and r["protocol"] == "short_md"
        and r["solvent"] == "OBC2"
        and r["temperature_K"] == B["temperature_K"]
        and r["coordinate_unit"] == "nm"
        and r["force_field"] == "ff14SB"
        and r["time_unit"] == "ps"
        and r["steps"] in (100, 200)
        and r["frames"] * 20 == r["steps"]
        and r["segment_start_ps"] == B["frame_interval_ps"]
        and r["segment_end_ps"] == r["frames"] * B["frame_interval_ps"]
        and r["timestep_ps"] == 0.002
        and r["save_interval_ps"] == B["frame_interval_ps"]
        and r["frame_steps"] == list(range(20, r["steps"] + 1, 20)),
        "B2 lineage/clock",
    )


def load_records():
    audit = read(A2 / "b2-01/ingest.json")
    check(audit["added_valid"]["valid_time"] == 0, "A2 changed")
    for f in (RUN / "segments.parquet", A2 / "run-01/records.parquet"):
        source(f, audit["inputs"][str(f.relative_to(ROOT))])
    parents = {
        r["record_id"]: r
        for r in pq.read_table(A2 / "run-01/records.parquet").to_pylist()
        if r["kind"] == "preparation"
    }
    records = pq.read_table(RUN / "segments.parquet").to_pylist()
    check(len(records) == audit["added"]["segment"], "A2 B2 count")
    for r in records:
        validate_segment(r)
    by_id = {r["parent_id"]: r for r in records}
    check(len(by_id) == len(records), "duplicate branch")
    return parents, by_id


def branches(dest):
    parents, by_id = load_records()
    manifest = {
        f: h
        for h, f in (
            line.split("  ") for line in source(B2 / "SHA256SUMS").read_text().splitlines()
        )
    }
    plan = read(RUN / "challenge/plan.json")
    check(
        (plan["steps"], plan["stride"], plan["dt_ps"], plan["replicas"]) == (500, 20, 0.002, 2),
        "plan",
    )
    endpoints = {int(r["index"]): r for r in rows(RUN / "replicated.csv") if int(r["step"]) == 500}
    review = {int(r["index"]): r for r in rows(RUN / "review.csv")}
    paths = []
    starts = []
    seen = set()
    for k, case in enumerate(plan["branches"]):
        t = tick()
        n, pool, seed, i = (case[f] for f in ("domain", "pool", "seed", "id"))
        rid = f"b2/v1/{n}/{seed}/{pool}/{i}"
        parent = "internal/" + n + "/prep"
        r = by_id[rid]
        check(
            parents[parent]["sequence_hash"] == r["sequence_hash"] and r["split"] == "development",
            rid,
        )
        path = source(RUN / r["data_path"], r["source_sha256"])
        with (
            np.load(source(B2 / "inputs" / (n + ".npz"))) as inp,
            np.load(path) as traj,
            np.load(source(path.parent / "pool.npz")) as proposals,
        ):
            ca = inp["ca"]
            ref = inp["x0"][ca]
            raw, placed = proposals["ca_xyz"][i], traj["placed"][ca]
            h = hashlib.sha256(traj["placed"].tobytes()).hexdigest()
            series = [traj["ca_xyz"]]
        metadata = [read(path.with_suffix(".json"))]
        files = [path]
        check(
            h == endpoints[k]["placed_sha256"]
            and metadata[0]["velocity_seed"] == r["velocity_seed"]
            and metadata[0]["steps"] == r["steps"]
            and metadata[0]["id"] == i
            and len(series[0]) == r["frames"],
            rid,
        )
        for replica in (1, 2):
            f = RUN / f"challenge/case_{k:03d}_{replica}.npz"
            item = read(f.with_suffix(".json"))
            check(item["index"] == k and item["rep"] == replica and item["steps"] == 500, rid)
            files.append(f)
            metadata.append(item)
            with np.load(source(f)) as z:
                series.append(z["ca_xyz"])
        check(len({m["velocity_seed"] for m in metadata}) == 3, rid)
        pairs = interior(len(ref))
        tail = np.concatenate(([raw, placed], series[0][2:5], series[1][-3:], series[2][-3:]))
        tail_mask = shifted(ref, tail, pairs).all(0)
        ok = group(pairs, tail_mask) and bool(
            (abs(rg(tail) / rg(ref) - 1) <= B["max_rg_change"]).all()
        )
        check(
            ids(pairs, tail_mask) == endpoints[k]["pair_ids"]
            and ok == (k in review)
            and int(ok) == int(endpoints[k]["same_group"]),
            rid,
        )
        if ok:
            check(review[k]["record_id"] == rid and review[k]["placed_sha256"] == h, rid)
        # Define the group from raw and placed only. No trajectory frames enter it.
        signature = shifted(ref, tail[:2], pairs).all(0)
        check(
            group(pairs, signature)
            and (abs(rg(tail[:2]) / rg(ref) - 1) <= B["max_rg_change"]).all(),
            rid,
        )
        all_kept = signature.copy()
        prefix = True
        for j, (x, m, file) in enumerate(zip(series, metadata, files, strict=True)):
            check(np.isfinite(x).all() and len(x) * 20 == m["steps"] and not m["error"], rid)
            changes = shifted(ref, x, pairs)
            radii = abs(rg(x) / rg(ref) - 1) <= B["max_rg_change"]
            stats = trace(pairs, signature, changes, radii)
            prefix &= stats["right_censored"]
            all_kept &= changes.all(0)
            paths.append(
                dict(
                    case=k,
                    start_id=rid,
                    placed_sha256=h,
                    branch=j,
                    input_path=str(file.relative_to(RUN)),
                    velocity_seed=m["velocity_seed"],
                    stream_seed=m["stream_seed"],
                    frames=len(x),
                    temperature_K=B["temperature_K"],
                    step_ps=0.002,
                    frame_interval_ps=B["frame_interval_ps"],
                    starts_inside=True,
                    **stats,
                    valid_time=False,
                )
            )
        continuous = bool(
            prefix
            and group(pairs, all_kept)
            and (abs(rg(tail[:2]) / rg(ref) - 1) <= B["max_rg_change"]).all()
        )
        check(not continuous or ok, rid)
        tag = "local_only" if continuous else "tail_only" if ok else "not_reproduced"
        starts.append(
            dict(
                case=k,
                start_id=rid,
                prepared_parent=parent,
                sequence_hash=r["sequence_hash"],
                domain=n,
                pool=pool,
                seed=seed,
                method=r["method"],
                placed_sha256=h,
                duplicate_start=h in seen,
                initial_pairs=ids(pairs, signature),
                tail_pairs=ids(pairs, tail_mask),
                all_frames_pairs=ids(pairs, all_kept),
                b2_tail_pass=ok,
                all_frames_group=continuous,
                a1_count_tail=bool(
                    ok and tail_mask.sum() >= CFG["a1_public_control"]["necessary_pairs_only"]
                ),
                a1_count_all=bool(
                    continuous
                    and all_kept.sum() >= CFG["a1_public_control"]["necessary_pairs_only"]
                ),
                verdict=tag,
                state="unknown",
                **MASK,
            )
        )
        seen.add(h)
        TIMES.append(dict(stage="B2", item=rid, **elapsed(t)))
    for path, digest in INPUTS.items():
        if (ROOT / path).is_relative_to(B2) and (ROOT / path).name != "SHA256SUMS":
            check(manifest[str((ROOT / path).relative_to(B2))] == digest, path)
    check(len(review) == 17 and len(starts) == 36 and len(seen) == 35, "B2 cohort changed")
    save(dest / "starts.csv", starts)
    save(dest / "branches.csv", paths)
    return starts, paths


def rmsd(frames, ref):
    x = frames.astype(float)
    x -= x.mean(-2, keepdims=True)
    y = ref - ref.mean(0)
    u, _, v = np.linalg.svd(x.swapaxes(-2, -1) @ y)
    u[..., :, -1] *= np.linalg.det(u @ v)[..., None]
    return np.sqrt(np.mean(np.sum((x @ (u @ v) - y) ** 2, axis=-1), axis=-1))


def rolling_all(x, count=3):
    return np.lib.stride_tricks.sliding_window_view(x, count, axis=1).all(-1)


def public_controls(dest):
    t = tick()
    public = read(FRONT / "a1/v1/results/2026-12-29/run-01/public/split.json")
    check(public["unit"] == "nm", "A1 unit")
    results = []
    for case in public["cases"]:
        if "b_nm" in case:
            continue
        x = np.asarray(case["a_nm"])
        pairs = interior(len(x))
        moved = x.copy()
        moved[:3, 0] += 0.4
        moved[-3:, 0] -= 0.4
        rigid = x @ np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]]) + 1
        for name, y in [("copy", x), ("rigid", rigid), ("terminal_only", moved)]:
            n = int(shifted(x, y, pairs).sum())
            check(n == 0, name)
            results.append(
                dict(
                    public_id=case["id"],
                    control=name,
                    whole_chain_rmsd_nm=float(rmsd(y, x)),
                    interior_changes=n,
                    propose_state=False,
                )
            )
    check(len(results) == 36, "A1 public start count")
    save(dest / "negative_controls.csv", results)
    TIMES.append(dict(stage="A1", item="public_starts", **elapsed(t)))


def water_shell(waters, ref, box):
    delta = waters[::3, None, :] - ref[None, :, :]
    delta -= box * np.rint(delta / box)
    return (delta**2).sum(-1) <= C["shell_nm"] ** 2


def water_batch(label, raw, paired, n, first):
    t = tick()
    seal = read(raw / "sealed.json")
    for f in (
        "frames.npz",
        "start.npz",
        "baths.npz",
        "freeze.json",
        "runs.csv",
        "environments.csv",
    ):
        source(raw / f, seal["sha256"][f])
    freeze = read(raw / "freeze.json")
    if label == "primary":
        protocol = read(source(raw / "inputs.json", seal["sha256"]["inputs.json"]))["protocol"]
    else:
        protocol = freeze["protocol"]
        parent = C5 / "physical/results/2026-12-29/C5-physical-001"
        source(parent / "sealed.json", freeze["first_seal"])
        check(freeze["radius_nm"] == read(parent / "freeze.json")["radius_nm"], "C5 fixed radius")
    check(
        protocol["step_ps"] * protocol["sample_steps"] == C["frame_interval_ps"]
        and protocol["temperature_K"] == C["temperature_K"]
        and protocol["windows_ps"][-1] == round(C["frames"] * C["frame_interval_ps"], 3)
        and protocol["draws"] == C["draws_per_block"]
        and protocol["shell_nm"] == C["shell_nm"],
        "C5 protocol",
    )
    radius = freeze["radius_nm"]
    with np.load(raw / "start.npz") as z:
        gro = source(FRONT.parents[1] / "data/v1/warm.gro").read_text().splitlines()[2:584]
        ca = [j for j, line in enumerate(gro) if line[10:15].strip() == "CA"]
        ref = z["explicit"][ca]
        box = z["box"]
        check(len(ca) == 35 and np.all(z["mass"][584::3] > 15), "C5 atom order")
    env = {(int(r["block"]), r["arm"]): r for r in rows(raw / "environments.csv")}
    runs = {int(r["id"]): r for r in rows(raw / "runs.csv")}
    pairs = [r for r in rows(paired) if r["contrast"] == "water"]
    check(
        len(pairs) == n * C["draws_per_block"]
        and {(int(r["block"]), int(r["draw"])) for r in pairs}
        == {(i, j) for i in range(first, first + n) for j in range(C["draws_per_block"])},
        "C5 pairing",
    )
    with np.load(raw / "frames.npz") as z:
        frames = z["ca"]
    with np.load(raw / "baths.npz") as z:
        baths = [z[f"water{arm}"] for arm in [0, 1]]
    TIMES.append(dict(stage="C5-load", item=label, **elapsed(t)))
    blocks, details = [], []
    for block in range(first, first + n):
        t = tick()
        shell = []
        for arm in [0, 1]:
            bath = baths[arm][block - first]
            h = hashlib.sha256(bath.tobytes()).hexdigest()
            check(
                env[block, f"water{arm}"]["hash"] == h
                and bath.shape == (2761 * 3, 3)
                and np.isfinite(bath).all(),
                "C5 bath hash",
            )
            shell.append(water_shell(bath, ref, box))
        near = [m.any(1) for m in shell]
        block_row = dict(
            batch=label,
            block=block,
            oxygen_0=int(near[0].sum()),
            oxygen_1=int(near[1].sum()),
            changed_members=int((near[0] ^ near[1]).sum()),
            ca_sites_changed_count=int((shell[0].sum(0) != shell[1].sum(0)).sum()),
            seed_0=env[block, "water0"]["seed"],
            seed_1=env[block, "water1"]["seed"],
        )
        group_pairs = [r for r in pairs if int(r["block"]) == block]
        ids_pair = np.array([[int(r["control_id"]), int(r["variant_id"])] for r in group_pairs])
        x = frames[ids_pair.flatten()].astype(float)
        check(x.shape == (24, C["frames"], 35, 3) and np.isfinite(x).all(), "C5 frames")
        d = rmsd(x, ref)
        flips = shifted(ref, x, interior(len(ref)))
        need = CFG["a1_public_control"]["necessary_pairs_only"]
        hit = (d >= radius).any(1)
        held = rolling_all(d >= radius).any(1)
        any_three = (flips.sum(-1) >= need).any(1)
        held_three = (rolling_all(flips).sum(-1) >= need).any(1)
        for j, (entry, (a, b)) in enumerate(zip(group_pairs, ids_pair, strict=True)):
            obs = [runs[int(a)], runs[int(b)]]
            check(
                [r["arm"] for r in obs] == ["water0", "water1"]
                and all(
                    r["block"] == str(block)
                    and r["draw"] == entry["draw"]
                    and r["seed"] == entry["seed"]
                    for r in obs
                )
                and entry["valid_state_clock"] == "False"
                and obs[0]["x_hash"] == obs[1]["x_hash"]
                and obs[0]["v_hash"] == obs[1]["v_hash"],
                "C5 lineage",
            )
            for arm, key in enumerate(["control", "variant"]):
                k = 2 * j + arm
                check(
                    int(hit[k]) == int(entry[key + "_hit"])
                    and abs(d[k].max() - float(entry[key + "_peak_nm"])) < 1e-8,
                    "C5 response",
                )
                details.append(
                    dict(
                        batch=label,
                        block=block,
                        draw=entry["draw"],
                        seed=entry["seed"],
                        arm=obs[arm]["arm"],
                        run_id=obs[arm]["id"],
                        temperature_K=C["temperature_K"],
                        window_ps=protocol["windows_ps"][-1],
                        frame_interval_ps=C["frame_interval_ps"],
                        peak_nm=float(d[k].max()),
                        radius_nm=radius,
                        hit=bool(hit[k]),
                        three_frame_hit=bool(held[k]),
                        above_at_last=bool(d[k, -1] >= radius),
                        any_three_pairs=bool(any_three[k]),
                        persistent_three_pairs=bool(held_three[k]),
                        decision="short_response_only",
                        **MASK,
                    )
                )
        block_row.update(
            launch_pairs=len(group_pairs),
            any_hit=int(hit.sum()),
            three_frame_hit=int(held.sum()),
            discordant=int((hit[0::2] ^ hit[1::2]).sum()),
            any_three_pairs=int(any_three.sum()),
            persistent_three_pairs=int(held_three.sum()),
        )
        blocks.append(block_row)
        TIMES.append(dict(stage="C5-" + label, item=block, **elapsed(t)))
    return blocks, details


def water(dest):
    one = water_batch(
        "primary",
        C5 / "physical/results/2026-12-29/C5-physical-001",
        C5 / "results/2026-12-29/C5-001/paired.csv",
        24,
        0,
    )
    two = water_batch(
        "replication",
        C5 / "replication/results/2026-12-29/C5-water-002",
        C5 / "replication/results/2026-12-29/C5-check-002/paired.csv",
        48,
        24,
    )
    save(dest / "water_blocks.csv", one[0] + two[0])
    save(dest / "water_launches.csv", one[1] + two[1])
    rng = np.random.default_rng(C["seed"])
    summary = []
    for panel, _ in (one, two):
        counts = np.array([r["discordant"] for r in panel])
        draws = (
            rng.choice(counts, (C["bootstrap_blocks"], len(counts))).mean(1) / C["draws_per_block"]
        )
        lo, hi = np.quantile(draws, [0.025, 0.975])
        r = dict(
            batch=panel[0]["batch"],
            blocks=len(panel),
            discordance=float(counts.mean() / C["draws_per_block"]),
            q025=float(lo),
            q975=float(hi),
            median_oxygen_members_changed=float(np.median([r["changed_members"] for r in panel])),
            median_residues_changed=float(np.median([r["ca_sites_changed_count"] for r in panel])),
        )
        for key in (
            "launch_pairs",
            "discordant",
            "any_hit",
            "three_frame_hit",
            "any_three_pairs",
            "persistent_three_pairs",
        ):
            r[key] = sum(v[key] for v in panel)
        summary.append(r)
    save(dest / "water_summary.csv", summary)
    return summary


def run(dest):
    t = tick()
    stamp = datetime.now().astimezone().isoformat()
    dest.mkdir(parents=True, exist_ok=False)
    TIMES.clear()
    INPUTS.clear()
    source(HERE / "design.json", source(HERE / "DESIGN.sha256").read_text().split()[0])
    public_controls(dest)
    starts, paths = branches(dest)
    summary = water(dest)
    save(dest / "costs.csv", TIMES)
    report = dict(
        start=stamp,
        python=platform.python_version(),
        numpy=np.__version__,
        pyarrow=pyarrow.__version__,
        code_sha256=sha(Path(__file__)),
        inputs=INPUTS,
        outputs={f.name: sha(f) for f in sorted(dest.iterdir())},
        b2=dict(
            starts=len(starts),
            distinct=len(set(s["placed_sha256"] for s in starts)),
            outcome=Counter(s["verdict"] for s in starts),
            paths=len(paths),
            frames=sum(p["frames"] for p in paths),
        ),
        c5=summary,
        new_gpu_h=0,
        fee=None,
        **elapsed(t),
    )
    (dest / "audit.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(report["b2"], report["c5"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    run(parser.parse_args().dest)
