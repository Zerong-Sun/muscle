"""Read-only B3 audit of the archived B2 mixed development paths and B1 release."""

import argparse
import csv
import hashlib
import json
import os
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FRONTIER = HERE.parents[2]
B2 = FRONTIER / "b2/v1"
ROOT = B2 / "results/2026-12-29_B2_001"
CH = ROOT / "challenge"
B1 = FRONTIER / "b1/v1"
RELEASE = B1 / "results/2026-12-29"
DATA = FRONTIER / "internal/data"
B3 = FRONTIER / "b3/v1"
ARCHIVE = HERE / "results/2026-12-29/r01"
sys.path.insert(0, str(B3))
from model import WIDTH, Geometry, distances, norm, rms  # noqa: E402


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def records(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def read(path):
    return json.loads(path.read_bytes())


def hash_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fingerprint(x):
    return hashlib.sha256(x.tobytes()).hexdigest()


def verify_map(index, files):
    for key, sha in read(index).items():
        if key in files:
            require(hash_file(index.parent / key) == sha, f"changed file {key}")
    require(set(files) <= set(read(index)), "unlocked source")


def write(path, rows):
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow(
                {
                    k: f"{v:.8f}" if isinstance(v, (float, np.floating)) else v
                    for k, v in row.items()
                }
            )


def common_group(g, x):
    """B2 criterion independent of B3 gates. Require the *same* pairs throughout x."""
    d = distances(x, g.core)
    lo, hi = 0.8 - 0.03, 0.8 + 0.03
    keep = (((g.d0 < lo) & (d >= hi)) | ((g.d0 >= hi) & (d < lo))).all(axis=0)

    def rg(z):
        return np.sqrt((norm(z - z.mean(axis=-2, keepdims=True)) ** 2).mean(axis=-1))

    valid = np.all(abs(rg(x) / rg(g.a) - 1) <= 0.12)
    return keep, bool(valid and group(g.core, keep))


def group(pairs, keep):
    return keep.sum() >= 2 and np.unique(pairs[:, keep]).size >= 4


def eligible_proxy(g, x):
    ok, retained, _, distance = g.features(x)
    return ok & (retained >= 0.70) & (distance <= 0.60)


def orientation(x, sites):
    p, q, r, s = np.moveaxis(x[..., sites, :], -2, 0)
    return np.einsum("...i,...i->...", np.cross(q - p, r - p), s - p)


def atom_groups(domain, ca):
    lines = [
        line
        for line in (DATA / f"{domain}.pdb").read_text().splitlines()
        if line.startswith(("ATOM", "HETATM"))
    ]
    ids = [line[22:26] for line in lines]
    atoms = [line[12:16].strip() for line in lines]
    np.testing.assert_array_equal(ca, [k for k, atom in enumerate(atoms) if atom == "CA"])
    residues = {ids[k] for k in ca[3:-3]}
    all_heavy = np.array([k for k, line in enumerate(lines) if line[76:78].strip() != "H"])
    heavy = np.array([k for k in all_heavy if ids[k] in residues])
    lookup = {(ids[k], atom): k for k, atom in enumerate(atoms)}
    sites = np.array(
        [
            [lookup[ids[k], atom] for atom in ("CA", "N", "C", "CB")]
            for k in ca
            if (ids[k], "CB") in lookup
        ]
    )
    return heavy, sites, all_heavy


def compression(a, x, atoms):
    """Check B2 heavy atom compression from all unordered pairs, including caps."""
    i, j = atoms[np.array(np.triu_indices(len(atoms), 1))]
    d = norm(a[i] - a[j])
    keep = d > 0.22
    i, j, limit = i[keep], j[keep], np.minimum(0.24, d[keep])
    return np.array([max(0.0, (limit - norm(z[i] - z[j])).max()) for z in x])


def atom_rms(x, ref, ca, heavy):
    """Fit the same interior CA frame for both CA and heavy-atom displacement."""
    a, b = x[ca[3:-3]], ref[ca[3:-3]]
    u, _, vt = np.linalg.svd((a - a.mean(0)).T @ (b - b.mean(0)))
    u[:, -1] *= np.sign(np.linalg.det(u @ vt))
    delta = (x - a.mean(0)) @ (u @ vt) - (ref - b.mean(0))
    return [float(np.sqrt((norm(delta[ids]) ** 2).mean())) for ids in (ca[3:-3], heavy)]


def independent(x, y):
    """Separate proposal streams only. All B2 records still share the A2 preparation."""
    return (
        x["seed"] != y["seed"]
        and x["stream"] != y["stream"]
        and x["placed_hash"] != y["placed_hash"]
        and x["raw_hash"] != y["raw_hash"]
        and rms(x["placed"], y["placed"]) > 1e-6
        and rms(x["raw"], y["raw"]) > 1e-6
    )


def entered_from_outside(other, center):
    # For a *new* arrival the unprepared and placed candidate must both start outside.
    return rms(other["placed"], center) > WIDTH and rms(other["raw"], center) > WIDTH


def read_mixed(name, g, ca, atom_a, checks, costs):
    roots, proposal_rows = [], []
    heavy, sites, all_heavy = atom_groups(name, ca)
    chirality = orientation(atom_a, sites)
    for seed in (22001, 22002):
        folder = ROOT / f"{name}_{seed}_mixed"
        verify_map(folder / "frozen.json", ["pool.npz", "picks.json"])
        picks = read(folder / "picks.json")
        with np.load(folder / "pool.npz", allow_pickle=False) as f:
            np.testing.assert_array_equal(f["ca"], ca)
            raw = f["xyz"]
            np.testing.assert_array_equal(raw[:, ca], f["ca_xyz"])
        require(len(raw) == len(picks["info"]) == 64, "pool size")
        ca_proxy = eligible_proxy(g, raw[:, ca])
        peak = compression(atom_a, raw, all_heavy)
        np.testing.assert_allclose(
            peak, [p["compression_nm"] for p in picks["info"]], atol=1e-10, rtol=0
        )
        np.testing.assert_array_equal(
            peak > 0.05, [p["rejection_reason"] == "clash" for p in picks["info"]]
        )
        chosen = {}
        for pick in picks["selected"]:
            if pick["steps"] == 100:
                chosen.setdefault(pick["id"], []).append(pick["policy"])
        run = read(folder / "physical.json")
        gen = read(folder / "generation.json")
        require(sorted(chosen) == run["ids"], "incomplete union")
        costs.append(
            dict(
                domain=name,
                seed=seed,
                generation_s=gen["total_s"],
                generation_cpu_s=gen["cpu_s"],
                physical_s=run["total_s"],
                physical_cpu_s=run["cpu_s"],
                setup_in_physical_s=run["setup_s"],
            )
        )
        for i, meta in enumerate(picks["info"]):
            require(meta["id"] == i, "proposal order")
            proposal_rows.append(
                dict(
                    domain=name,
                    seed=seed,
                    id=i,
                    method=meta["method"],
                    ca_proxy=int(ca_proxy[i]),
                    peak_nm=peak[i],
                    b2_valid=int(meta["eligible"]),
                    reason=meta["rejection_reason"],
                    selected=int(i in chosen),
                )
            )
        for i, policies in sorted(chosen.items()):
            prefix = folder / f"md_{i:02d}"
            meta = read(prefix.with_suffix(".json"))
            require(not meta["error"] and meta["id"] == i and meta["steps"] >= 100, "bad dynamics")
            require(picks["info"][i]["eligible"], "rejected proposal selected")
            with np.load(prefix.with_suffix(".npz"), allow_pickle=False) as f:
                xyz = f["xyz"][:5].astype(float)
                placed = f["placed"]
                frames = f["ca_xyz"][:5]
                np.testing.assert_allclose(xyz[:, ca], frames, atol=1e-6, rtol=0)
            branch = (name, seed, i)
            signed = orientation(np.concatenate(([raw[i], placed], xyz)), sites)
            original = np.concatenate(([raw[i, ca], placed[ca]], frames[-3:]))
            _, group_ok = common_group(g, original)
            require((branch in checks) == group_ok, "challenge plan disagrees with recomputation")
            row = dict(
                domain=name,
                seed=seed,
                id=i,
                method=picks["info"][i]["method"],
                pivot=picks["info"][i]["pivot"],
                policies=" ".join(policies),
                stream=meta["stream_seed"],
                velocity=meta["velocity_seed"],
                raw_hash=fingerprint(raw[i]),
                placed_hash=fingerprint(placed),
                chirality_flips=int((signed * chirality <= 0).sum()),
                raw_rms_nm=rms(raw[i, ca], g.a),
                placed_rms_nm=rms(placed[ca], g.a),
                placement_to_endpoint_nm=rms(frames[-1], placed[ca]),
                original_gate=g.gate(frames[-3:], frames[-1]),
                b2_group=int(group_ok),
                index=checks.get(branch),
                steps_run=meta["steps"],
                physical_s=meta["wall_s"],
                physical_cpu_s=meta["cpu_s"],
            )
            roots.append(
                dict(**row, raw=raw[i, ca], placed=placed[ca], frames=frames, full=xyz[-1])
            )
    return roots, proposal_rows, heavy, sites


def challenge(name, g, ca, atom_a, heavy, sites, roots, plan):
    windows, launches = [], []
    archived = {
        (int(r["index"]), int(r["step"])): r
        for r in records(ROOT / "replicated.csv")
        if r["pool"] == "mixed" and r["domain"] == name
    }
    for root in roots:
        k = root["index"]
        if k is None:
            continue
        replicas = []
        for rep in (1, 2):
            prefix = CH / f"case_{k:03d}_{rep}"
            clock = read(prefix.with_suffix(".json"))
            require(
                clock["index"] == k
                and clock["rep"] == rep
                and not clock["error"]
                and clock["steps"] == 500,
                "challenge launch",
            )
            with np.load(prefix.with_suffix(".npz"), allow_pickle=False) as data:
                x, final = data["ca_xyz"], data["last_xyz"]
            require(x.shape == (25, *g.a.shape) and np.isfinite(final).all(), "bad challenge")
            np.testing.assert_array_equal(final[ca], x[-1])
            ca_err, heavy_err = atom_rms(final, root["full"], ca, heavy)
            flips = int((orientation(final, sites) * orientation(atom_a, sites) <= 0).sum())
            launches.append(
                dict(
                    domain=name,
                    seed=root["seed"],
                    id=root["id"],
                    index=k,
                    rep=rep,
                    stream=clock["stream_seed"],
                    velocity=clock["velocity_seed"],
                    wall_s=clock["wall_s"],
                    cpu_s=clock["cpu_s"],
                    ca_endpoint_nm=ca_err,
                    heavy_endpoint_nm=heavy_err,
                    chirality_flips=flips,
                )
            )
            replicas.append(x)
        for field in ("velocity", "stream"):
            require(
                len({root[field], launches[-1][field], launches[-2][field]}) == 3, "shared seeds"
            )
        endpoint = root["frames"][-1]
        others = [y for y in roots if independent(root, y)]
        candidates = [y for y in others if y["original_gate"] == "pass"]
        closest = min((rms(y["frames"][-3:], endpoint).max() for y in candidates), default=None)
        other = closest is not None and closest <= WIDTH
        matches = [y for y in candidates if rms(y["frames"][-3:], endpoint).max() <= WIDTH]
        start = min((rms(y["placed"], endpoint) for y in matches), default=None)
        different = [y for y in matches if entered_from_outside(y, endpoint)]
        for step in plan["windows"]:
            n = step // 20
            tail = [x[n - 3 : n] for x in replicas]
            used = np.concatenate([[root["raw"], root["placed"]], root["frames"][-3:], *tail])
            all_saved = np.concatenate(
                [[root["raw"], root["placed"]], root["frames"], *(x[:n] for x in replicas)]
            )
            keep, match = common_group(g, used)
            _, continuous = common_group(g, all_saved)
            check = archived[k, step]
            require(
                int(check["same_group"]) == match
                and int(check["common_pairs"]) == keep.sum()
                and check["placed_sha256"] == root["placed_hash"],
                "mismatched B2 review",
            )
            flags = [g.gate(z, endpoint) for z in tail]
            passes = root["original_gate"] == "pass" and flags == ["pass", "pass"]
            windows.append(
                dict(
                    domain=name,
                    index=k,
                    seed=root["seed"],
                    id=root["id"],
                    step=step,
                    ps=step * 0.002,
                    placed_hash=root["placed_hash"],
                    b2_same=int(match),
                    all_saved=int(continuous),
                    local_gate=root["original_gate"],
                    launch1=flags[0],
                    launch2=flags[1],
                    three_gates=int(passes),
                    other_pool=len(others),
                    nearest_other_nm=closest,
                    three_plus_other=int(passes and other),
                    other_start_nm=start,
                    other_raw_nm=min((rms(y["raw"], endpoint) for y in matches), default=None),
                    other_outside=int(passes and bool(different)),
                    tail=np.stack(tail),
                    keep=keep,
                    root=root,
                )
            )
    for row in windows:
        shared = [
            z
            for z in windows
            if z["step"] == row["step"]
            and z["b2_same"]
            and row["b2_same"]
            and independent(row["root"], z["root"])
            and group(g.core, z["keep"] & row["keep"])
        ]
        row["overlap_indices"] = " ".join(str(z["index"]) for z in shared)
        row["overlap_and_close"] = int(
            any(
                rms(z["root"]["frames"][-3:], row["root"]["frames"][-1]).max() <= WIDTH
                for z in shared
            )
        )
        mutual = [
            z
            for z in shared
            if row["three_plus_other"]
            and z["three_plus_other"]
            and rms(z["root"]["frames"][-3:], row["root"]["frames"][-1]).max() <= WIDTH
            and rms(row["root"]["frames"][-3:], z["root"]["frames"][-1]).max() <= WIDTH
        ]
        row["reciprocal"] = " ".join(str(z["index"]) for z in mutual)
        row["other_replicas_worst_nm"] = min(
            (rms(z["tail"], row["root"]["frames"][-1]).max() for z in mutual), default=None
        )
    return windows, launches


def summarize(name, roots, proposals, windows, launches, b1, max_frames, min_frames):
    stats = []
    for step in (100, 200, 500):
        current = [w for w in windows if w["step"] == step]

        def unique(field=None, subset=current):
            return len({w["placed_hash"] for w in subset if not field or w[field]})

        stats.append(
            dict(
                domain=name,
                ps=step * 0.002,
                raw=len(proposals),
                ca_proxy=sum(p["ca_proxy"] for p in proposals),
                ca_but_rejected=sum(p["ca_proxy"] and not p["b2_valid"] for p in proposals),
                eligible=sum(p["b2_valid"] for p in proposals),
                selected=len(roots),
                b3_first=sum(x["original_gate"] == "pass" for x in roots),
                challenged=len(current),
                placements=unique(),
                same_rows=sum(x["b2_same"] for x in current),
                same_unique=unique("b2_same"),
                all_saved_unique=unique("all_saved"),
                contact_overlap_unique=unique("overlap_indices"),
                contact_and_close_unique=unique("overlap_and_close"),
                local_and_two_unique=unique("three_gates"),
                with_other_unique=unique("three_plus_other"),
                from_outside_unique=unique("other_outside"),
                b1_external=b1["b1_decision"],
                b1_time=b1["b1_valid_time"],
                max_b2_frames=max_frames,
                b1_min_frames=min_frames,
                b1_length_eligible=max_frames >= min_frames,
                challenge_wall_s=sum(r["wall_s"] for r in launches),
            )
        )
    return stats


def audit(out):
    start, cpu = time.perf_counter(), time.process_time()
    out.mkdir(exist_ok=False, parents=True)
    plan = read(CH / "plan.json")
    require(
        (plan["windows"], plan["stride"], plan["dt_ps"], plan["replicas"])
        == ([100, 200, 500], 20, 0.002, 2),
        "protocol changed",
    )
    selected = {
        (r["domain"], r["seed"], r["id"]): k
        for k, r in enumerate(plan["branches"])
        if r["pool"] == "mixed"
    }
    verify_map(ROOT / "mixed.physical.json", set(read(ROOT / "mixed.physical.json")))
    verify_map(ROOT / "mixed.lock.json", set(read(ROOT / "mixed.lock.json")))
    files = {"plan.json", "clock.json"}
    for k in selected.values():
        files.update(f"case_{k:03d}_{r}.{ext}" for r in (1, 2) for ext in ("npz", "json"))
    verify_map(CH / "locked.json", files)
    b1 = {r["case"]: r for r in records(RELEASE / "05-handoff/crosswalk.csv")}
    minimum = read(B1 / "protocol.json")["min_frames_per_replica"]
    require(plan["steps"] // plan["stride"] < minimum, "revisit B1 eligibility")
    domains, proposals, branches, windows, launches, costs = [], [], [], [], [], []
    sources = [
        Path(__file__).resolve(),
        HERE / "checks.py",
        B3 / "model.py",
        B3 / "PROTOCOL.md",
        B2 / "challenge.py",
        B2 / "physical.py",
        B2 / "collective_b2.py",
        ROOT / "mixed.physical.json",
        ROOT / "mixed.lock.json",
        ROOT / "mixed.clock.json",
        CH / "locked.json",
        ROOT / "replicated.csv",
        ROOT / "parents.csv",
        B1 / "protocol.json",
        RELEASE / "05-handoff/crosswalk.csv",
        B2 / "design.json",
    ]
    for desc in records(ROOT / "parents.csv"):
        name = desc["domain"]
        require(desc["parent_id"] == f"internal/{name}/prep", "unexpected preparation lineage")
        inp = B2 / "inputs" / f"{name}.npz"
        require(
            hash_file(inp) == desc["input_sha256"] and desc["b2_split"] == "development",
            "unknown preparation",
        )
        sources.extend([inp, DATA / f"{name}.pdb"])
        with np.load(inp, allow_pickle=False) as z:
            at, ca = z["x0"], z["ca"]
        g = Geometry(at[ca])
        roots, props, heavy, sites = read_mixed(name, g, ca, at, selected, costs)
        wins, reps = challenge(name, g, ca, at, heavy, sites, roots, plan)
        domains.extend(
            summarize(
                name,
                roots,
                props,
                wins,
                reps,
                b1[name + "_320K"],
                plan["steps"] // plan["stride"],
                minimum,
            )
        )
        proposals.extend(props)
        branches.extend(
            {k: v for k, v in x.items() if k not in ("raw", "placed", "frames", "full")}
            for x in roots
        )
        windows.extend(
            {k: v for k, v in w.items() if k not in ("root", "keep", "tail")} for w in wins
        )
        launches.extend(reps)
    require(len(launches) == len(selected) * 2, "lost branches")
    seeds = []
    for rec in costs:
        name, seed = rec["domain"], rec["seed"]
        by_seed = [w for w in windows if w["domain"] == name and w["seed"] == seed]
        for step in plan["windows"]:
            subset = [w for w in by_seed if w["step"] == step]
            seeds.append(
                dict(
                    domain=name,
                    seed=seed,
                    ps=step * 0.002,
                    branches=len(subset),
                    same=sum(w["b2_same"] for w in subset),
                    throughout=sum(w["all_saved"] for w in subset),
                    three=sum(w["three_gates"] for w in subset),
                    other=sum(w["three_plus_other"] for w in subset),
                    outside=sum(w["other_outside"] for w in subset),
                )
            )
    for key, rows in (
        ("domains", domains),
        ("seeds", seeds),
        ("proposals", proposals),
        ("branches", branches),
        ("windows", windows),
        ("launches", launches),
        ("costs", costs),
    ):
        write(out / f"{key}.csv", rows)
    manifest = dict(
        sources={os.path.relpath(p, HERE): hash_file(p) for p in sources},
        tables={p.name: hash_file(p) for p in sorted(out.glob("*.csv"))},
        python=sys.version,
        numpy=np.__version__,
        cpu_s=time.process_time() - cpu,
        wall_s=time.perf_counter() - start,
    )
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(
        "Mixed development replay:",
        len(proposals),
        "proposals,",
        len(branches),
        "paths,",
        len(launches),
        "restarts.",
        Counter(w["local_gate"] for w in windows if w["step"] == 500),
    )


def verify():
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "check"
        audit(path)
        expected, actual = read(ARCHIVE / "manifest.json"), read(path / "manifest.json")
        for group_name in ("sources", "tables"):
            require(expected[group_name] == actual[group_name], group_name)
        for name, sha in expected["tables"].items():
            require(hash_file(ARCHIVE / name) == sha, name)
        print("Source and replay checks passed.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.out:
        audit(args.out)
    else:
        verify()
