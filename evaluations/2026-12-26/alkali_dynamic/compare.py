"""Verify the realized trajectories and enumerate the measured libraries for three arms."""

import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
work = here.parents[2] / "outputs/alkali-dynamic"
old = here.parent / "alkali_sampling"
aa = "ACDEFGHIKLMNPQRSTVWYX"
arms = ["standard", "static", "dynamic"]
proteins = ["BPN", "GlcDH", "XynR", "BacPelA", "BSP165"]
strength = 0.5


def write(name, data):
    with (here / (name + ".csv")).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def score(mass, y):
    vals = mass @ y
    return dict(
        zip(arms, vals, strict=True),
        dynamic_minus_static=vals[2] - vals[1],
        dynamic_minus_standard=vals[2] - vals[0],
    )


def group(x):
    return "-".join(str(i) for i in x)


def check_draws(d, key, scope, read, cache, variants, y, data, fasta):
    ctl = read(f"{key}_{scope}_control.json")
    dyn = read(f"{key}_{scope}_dynamic.json")
    assert len(ctl) == len(dyn) == 32
    paths = []
    wt = "".join(d["seq"][i] for i in d["positions"])
    for a, b in zip(ctl, dyn, strict=True):
        assert all(a[k] == b[k] for k in ("order", "seed", "index"))
        row = {**a, **b}
        paths.append(row)
        st = list(wt)
        for j in a["order"]:
            c = "".join(st)
            prefix_same = all(a["static"][k] == st[k] for k in a["order"][: a["order"].index(j)])
            live = np.array(cache[c, j]["bias"])
            if prefix_same:
                raw = np.array(a["static_p"][j]) * np.exp(
                    strength * (live - np.array(d["bias"][j]))
                )
                np.testing.assert_allclose(raw / raw.sum(), b["dynamic_p"][j], atol=1e-5)
            st[j] = b["dynamic"][j]
        data["draws"].append(
            dict(
                protein=key,
                scope=scope,
                seed=a["seed"],
                rep=a["index"],
                order=group(a["order"]),
                **{m: row[m] for m in arms},
                **{
                    m + "_pct": y[variants.index(row[m])] if row[m] in variants else ""
                    for m in arms
                },
            )
        )
    counts = [Counter(r[m] for r in paths) for m in arms]
    paired = sum(all(r[m] in variants for m in arms) for r in paths)
    mass = np.array([[cnt[v] / 32 for v in variants] for cnt in counts])
    if scope == "panel":
        assert paired == 32
    data["samples"].append(
        dict(
            protein=key,
            scope=scope,
            measured_triples=paired,
            max_probability_change=max(
                float(np.abs(np.array(r["dynamic_p"]) - np.array(r["static_p"])).max())
                for r in paths
            ),
            probability_changed_draws=sum(r["dynamic_p"] != r["static_p"] for r in paths),
            static_changes=sum(r["standard"] != r["static"] for r in paths),
            dynamic_changes=sum(r["standard"] != r["dynamic"] for r in paths),
            dynamic_vs_static=sum(r["static"] != r["dynamic"] for r in paths),
            **{k: (v if paired == 32 else "") for k, v in score(mass, y).items()},
        )
    )
    for c in sorted(set().union(*counts)):
        data["counts"].append(
            dict(
                protein=key,
                scope=scope,
                parent=wt,
                code=c,
                variant=d["labels"].get(c, ""),
                residual_pct=y[variants.index(c)] if c in variants else "",
                **{m: cnt[c] for m, cnt in zip(arms, counts, strict=True)},
            )
        )
        seq = list(d["seq"])
        for j, a in zip(d["positions"], c, strict=True):
            seq[j] = a
        fasta.extend(
            [
                f">{key}_{scope}_{c} "
                + " ".join(f"{m}={cnt[c]}" for m, cnt in zip(arms, counts, strict=True)),
                "".join(seq),
            ]
        )
    return paths


def analyze(key, archive, read, data, fasta):
    d = json.loads(archive[key + ".json"])
    variants = list(d["labels"])
    alts = d["allowed"]
    wt = "".join(d["seq"][i] for i in d["positions"])
    labels = {
        batch: np.array([values[c] for c in variants]).mean(axis=1)
        for batch, values in d["measured"].items()
    }
    y = np.mean(list(labels.values()), axis=0)
    cache = {(r["background"], r["site"]): r for r in read(key + "_rows.json")}
    held = read(key + "_heldout.json")
    for (c, j), row in cache.items():
        for idx, _, a, m, z, b, _ in row["details"]:
            if a in alts[j] and c in variants:
                data["rescoring"].append(
                    dict(
                        protein=key,
                        background=c,
                        sequence_pos=idx,
                        site_index=j,
                        choice=a,
                        M2_delta=m,
                        ESM_delta=z,
                        static_direction=d["bias"][j][aa.index(a)],
                        dynamic_direction=b,
                        heldout_direction=held[c][j][alts[j].index(a)],
                    )
                )
    panel = check_draws(d, key, "panel", read, cache, variants, y, data, fasta)
    check_draws(d, key, "open", read, cache, variants, y, data, fasta)
    graphs = json.loads(archive[key + "_exact.json"])
    max_error = 0.0
    for mode in ["frozen", "heldout"]:
        masses = []
        for r, g in zip(panel, graphs, strict=True):
            assert g["variants"] == variants and all(
                g[k] == r[k] for k in ("seed", "index", "order")
            )
            paths = np.ones((3, len(variants)))
            for v, code in enumerate(variants):
                state = list(wt)
                for j in r["order"]:
                    current = "".join(state)
                    cols = [aa.index(a) for a in alts[j]]
                    if mode == "frozen":
                        shifts = [np.array(cache[s, j]["bias"])[cols] for s in (wt, current)]
                    else:
                        shifts = [held[s][j] for s in (wt, current)]
                    raw = np.array(g["standard"][j][v])
                    probs = raw * np.exp(strength * np.array([np.zeros_like(raw), *shifts]))
                    probs /= probs.sum(axis=1, keepdims=True)
                    paths[:, v] *= probs[:, alts[j].index(code[j])]
                    if mode == "frozen":
                        for k, m in enumerate(arms):
                            if r[m] == code:
                                max_error = max(
                                    max_error,
                                    np.max(abs(probs[k] - np.array(r[m + "_p"][j])[cols])),
                                )
                    state[j] = code[j]
            np.testing.assert_allclose(paths.sum(axis=1), 1.0, atol=1e-5)
            paths /= paths.sum(axis=1, keepdims=True)
            np.testing.assert_allclose(paths[0], g["0.1_standard"], atol=1e-10)
            np.testing.assert_allclose(
                paths[1], g["0.1_matrix" if mode == "frozen" else "0.1_heldout"], atol=1e-9
            )
            masses.append(paths)
        mass = np.mean(masses, axis=0)
        data["expected"].append(dict(protein=key, mode=mode, **score(mass, y)))
        for k, v in enumerate(variants):
            data["probabilities"].append(
                dict(
                    protein=key,
                    mode=mode,
                    code=v,
                    variant=d["labels"][v],
                    **dict(zip(arms, mass[:, k], strict=True)),
                )
            )
        for batch, z in labels.items():
            ph, c, h = d["conditions"][batch]
            data["conditions"].append(
                dict(
                    protein=key, mode=mode, batch=batch, ph=ph, celsius=c, hours=h, **score(mass, z)
                )
            )
        if key == "BSP165":
            for order in [[0, 1], [1, 0], None]:
                ii = [i for i, g in enumerate(graphs) if order is None or g["order"] == order]
                prob = np.mean([masses[i] for i in ii], axis=0)[:, variants.index("RG")]
                data["bsp165"].append(
                    dict(
                        mode=mode,
                        first_site="all" if order is None else [91, 226][order[0]],
                        n=len(ii),
                        **{
                            m + "_n": sum(panel[i][m] == "RG" for i in ii)
                            if mode == "frozen"
                            else ""
                            for m in arms
                        },
                        **dict(zip(arms, prob, strict=True)),
                    )
                )
    print(key, "max conditional error", max_error)
    assert max_error < 1e-5


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--replay", action="store_true")
    replay = parser.parse_args().replay
    archive = json.loads(gzip.decompress((old / "traces.json.gz").read_bytes()))
    path = here / "dynamic.json.gz"
    saved = json.loads(gzip.decompress(path.read_bytes())) if replay else {}

    def read(name):
        if not replay:
            saved[name] = json.loads((work / name).read_text())
        return saved[name]

    data = defaultdict(list)
    fasta = []
    for key in proteins:
        analyze(key, archive, read, data, fasta)
    for mode in ["sample", "frozen", "heldout"]:
        rows = (
            [r for r in data["samples"] if r["scope"] == "panel"]
            if mode == "sample"
            else [r for r in data["expected"] if r["mode"] == mode]
        )
        for num in [5, 4]:
            assert [r["protein"] for r in rows] == proteins
            data["aggregate"].append(
                dict(
                    mode=mode,
                    proteins=num,
                    **{
                        m: np.mean([r[m] for r in rows[:num]])
                        for m in [*arms, "dynamic_minus_static", "dynamic_minus_standard"]
                    },
                )
            )
    for name, rows in data.items():
        write(name, rows)
    (here / "sequences.fasta").write_text("\n".join(fasta) + "\n")
    if not replay:
        path.write_bytes(
            gzip.compress(json.dumps(saved, sort_keys=True, allow_nan=False).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
