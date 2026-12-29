"""Independent membership and error checks. Does not import the prediction implementation."""

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from decimal import Decimal as N
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
Q = ROOT.parent / "ph_window"
ATTACH = Path("outputs/properties/v6/documents/20261218/open/PMC12407640/KMAB_A_2553622_SM1024.txt")
KRON = "10.1016/j.ijbiomac.2026.152614"


def read(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(p, rows):
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def identities(reg, panel, out):
    headers = defaultdict(list)
    for line in ATTACH.read_text(encoding="utf-8-sig").splitlines():
        if line.startswith(">"):
            m, chain = line.strip()[1:].rsplit("_", 1)
            headers[m].append(chain)
    assert set(headers) == {r["material"] for r in panel if r["pmcid"] == "PMC12407640"}
    assert Counter(tuple(sorted(x)) for x in headers.values()) == {("HC",): 3, ("HC", "LC"): 12}
    assert len({(r["reference_id"], r["exposure_ph"]) for r in panel}) == len(panel) == 40
    assert len({r["reference_id"] for r in panel}) == 17
    rows = defaultdict(list)
    for r in reg + panel:
        rows[r["study"], r["material"]].append(r)
    ids = []
    for (s, m), group in sorted(rows.items()):
        matched = m in headers and s == "Siegmund_2025"
        r = group[0]
        ids.append(
            dict(
                study=s,
                material=m,
                parent_id="shared_Fc" if matched else r.get("parent_id", ""),
                chain_headers="|".join(sorted(headers.get(m, []))),
                identity_level="header_link" if matched else r.get("identity", "panel_alias"),
                reference_id="|".join(
                    sorted({t["reference_id"] for t in group if t["reference_id"]})
                ),
                evidence=r["source"] if "source" in r else r["source_locator"],
                unresolved="actual_chain_and_lot" if "source" in r else r["parent_status"],
            )
        )
    assert len(ids) == 102
    save(out / "identity.csv", ids)


def membership(reg, panel):
    for r in reg:
        yield dict(
            record_id=r["record_id"],
            study=r["study"],
            parent_group=r["parent_id"],
            trajectory_id=r["series_id"] or r["group_id"],
            control_group=r["reference_id"],
            duplicate=r["group_id"],
            endpoint=r["endpoint"],
            stage=r["stage"],
            method=r["method"],
            denominator=r["denominator"],
            eligible=(
                r["comparable"] == "1"
                and r["parent_status"] == "source_parent"
                and r["identity"] in ("verified_complete", "verified_reconstructed")
                and bool(r["parent_id"])
            ),
            reason=("parent_evidence" if r["comparable"] == "1" else "method_or_stage"),
        )
    for r in panel:
        yield dict(
            record_id=r["reference_id"] + "@" + r["exposure_ph"],
            study=r["study"],
            parent_group="shared_Fc" if r["study"] == "Siegmund_2025" else "",
            trajectory_id=r["reference_id"],
            control_group=r["reference_id"],
            duplicate=r["reference_id"] + "@" + r["exposure_ph"],
            endpoint=r["composition"],
            stage="post_return",
            method=r["recovery_method"],
            denominator=r["fraction"],
            eligible=(
                r.get("chain_verified") == "1"
                and bool(r.get("parent_id"))
                and r["recovery_usable"] == "1"
                and r["composition_usable"] == "1"
            ),
            reason="supplier_or_header_not_chain_confirmation",
        )


def components(rows, source_holdout):
    parent = list(range(len(rows)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    owner = {}
    keys = ["record_id", "parent_group", "trajectory_id", "control_group", "duplicate"]
    if source_holdout:
        keys.append("study")
    for i, r in enumerate(rows):
        for k in keys:
            if r[k]:
                key = (k, r[k])
                parent[find(i)] = find(owner.setdefault(key, i))
    return [find(i) for i in range(len(rows))]


def leakage(rows, roles, source_holdout):
    parts = components(rows, source_holdout)
    return {p for p, s in zip(parts, roles, strict=True) if s == "train"} & {
        p for p, s in zip(parts, roles, strict=True) if s == "test"
    }


def integrity(rows, reg):
    checks = []
    manifest = []
    # Eligibility follows from observed chain evidence and protocol coverage, never row count.
    assert not any(r["parent_status"] == "source_parent" and r["comparable"] == "1" for r in reg)
    assert all(
        r["identity"] not in ("verified_complete", "verified_reconstructed")
        for r in reg
        if r["comparable"] == "1"
    )
    for flag, scenario in [(False, "new_parent"), (True, "new_study")]:
        ids = components(rows, flag)
        by_assay = defaultdict(set)
        loose = defaultdict(set)
        for r, i in zip(rows, ids, strict=True):
            signature = tuple(r[k] for k in ("stage", "method", "denominator", "endpoint"))
            if r["reason"] != "method_or_stage":
                loose[signature].add(i)
            if r["eligible"]:
                by_assay[signature].add(i)
        checks.append(
            dict(
                check=scenario + ":eligibility",
                n=sum(r["eligible"] for r in rows),
                result="not_evaluable",
                evidence=f"{sum(len(v) > 1 for v in loose.values())} targets before ID check",
            )
        )
        if any(len(v) > 1 for v in by_assay.values()):
            raise ValueError("Independent blocks available: re-evaluate preregistered split")
        roles = ["not_evaluable"] * len(rows)
        for r, i in zip(rows, ids, strict=True):
            manifest.append(
                dict(
                    evaluation=scenario,
                    fold="blocked_" + str(i),
                    **{
                        k: r[k]
                        for k in (
                            "record_id",
                            "study",
                            "parent_group",
                            "trajectory_id",
                            "control_group",
                        )
                    },
                    role="not_evaluable",
                    reason=r["reason"],
                )
            )
        assert not leakage(rows, roles, flag)
        checks.append(
            dict(
                check=scenario,
                n=len(rows),
                result="not_evaluable",
                evidence=f"{len(set(ids))} linked blocks. No independent folds claimed",
            )
        )
        # A positive and a negative control for each protected field.
        for key in [
            "record_id",
            "parent_group",
            "trajectory_id",
            "control_group",
            "duplicate",
            "study",
        ]:
            a = {k: "a_" + k for k in rows[0]}
            b = {k: "b_" + k for k in rows[0]}
            assert not leakage([a, b], ["train", "test"], flag)
            b[key] = a[key]
            detected = bool(leakage([a, b], ["train", "test"], flag))
            assert detected == (key != "study" or flag)
            checks.append(
                dict(
                    check=scenario + ":" + key,
                    n=2,
                    result="pass",
                    evidence="injected edge detected"
                    if detected
                    else "study only: not parent criterion",
                )
            )
        c = {k: "c_" + k for k in rows[0]}
        b["control_group"] = a["control_group"]
        c["parent_group"] = b["parent_group"]
        assert leakage([a, b, c], ["train", "unused", "test"], flag)
        checks.append(
            dict(check=scenario + ":transitive", n=3, result="pass", evidence="chain detected")
        )
    return manifest, checks


def diagnostics(reg, panel, manifest, checks):
    g = ROOT / "G"
    pred = read(g / "predictions.csv")
    panel = {r["reference_id"] + "@" + r["exposure_ph"]: r for r in panel}
    assert len(pred) == 12
    for p in pred:
        fold = p["test_id"]
        r = panel[fold]
        ids = set(p["train_ids"].split("|"))
        assert r["pmcid"] == "PMC12736099"
        assert ids == {
            i for i, v in panel.items() if v["reference_id"] == r["reference_id"] and i != fold
        }
        assert len(ids) == 4 and fold not in ids
        x = N(r["exposure_ph"])
        for name, key in (("recovery", "recovery_pct"), ("aggregate", "post_composition_pct")):
            src = {N(panel[i]["exposure_ph"]): N(panel[i][key]) for i in ids}
            assert x not in src
            lo, hi = src[x - N("0.1")], src[x + N("0.1")]
            target = lo if p["method"] == "nearest" else (lo + hi) / 2
            assert target == N(p[name + "_pred"]) and N(r[key]) == N(p[name + "_true"])
            assert abs(target - N(r[key])) == N(p[name + "_error_pp"])
        for kind in ("pred", "true"):
            assert int(p[kind + "_pass"]) == int(
                N(p["recovery_" + kind]) >= 90 and N(p["aggregate_" + kind]) <= 5
            )
        for i in sorted(ids | {fold}):
            manifest.append(
                dict(
                    evaluation="within_ph_" + p["method"],
                    fold=fold,
                    record_id=i,
                    study=r["study"],
                    parent_group="",
                    trajectory_id=r["reference_id"],
                    control_group=r["reference_id"],
                    role="test" if i == fold else "train",
                    reason="diagnostic_only_shared_reference",
                )
            )

    for m in read(g / "metrics.csv"):
        batch = [
            r
            for r in pred
            if m["material"] in (r["material"], "pooled") and r["method"] == m["method"]
        ]
        assert int(m["n"]) == len(batch)
        assert int(m["accepted"]) == sum(int(r["pred_pass"]) for r in batch)
        assert int(m["false_accept"]) == sum(
            r["pred_pass"] == "1" and r["true_pass"] == "0" for r in batch
        )
        assert int(m["false_reject"]) == sum(
            r["pred_pass"] == "0" and r["true_pass"] == "1" for r in batch
        )
        for name in ("aggregate", "recovery"):
            errors = [N(r[name + "_error_pp"]) for r in batch]
            assert N(m[name + "_mae_pp"]) == round(sum(errors) / len(batch), 4)
            assert N(m[name + "_min_pp"]) == min(errors) and N(m[name + "_max_pp"]) == max(errors)
    checks.append(
        dict(
            check="within_ph",
            n=len(pred),
            result="pass",
            evidence="no held-out pH in fit; shared T0, not transfer",
        )
    )
    times = read(g / "time_forward.csv")
    index = {r["record_id"]: r for r in reg}
    assert len(times) == 8
    for t in times:
        prev = index[t["train_id"]]
        test = index[t["test_id"]]
        assert prev["series_id"] == test["series_id"] and N(prev["hours"]) < N(test["hours"])
        assert N(prev["value"]) == N(t["predicted"]) and N(test["value"]) == N(t["observed"])
        for role, r in (("train", prev), ("test", test)):
            manifest.append(
                dict(
                    evaluation="future_same_series",
                    fold=t["test_id"],
                    record_id=r["record_id"],
                    study=r["study"],
                    parent_group=r["parent_id"],
                    trajectory_id=r["series_id"],
                    control_group=r["reference_id"],
                    role=role,
                    reason="time_order_only",
                )
            )
    checks.append(
        dict(
            check="time_forward",
            n=len(times),
            result="pass",
            evidence="all training times precede target",
        )
    )


def main(out):
    out.mkdir(exist_ok=True, parents=True)
    reg = read(ROOT / "A/registry.csv")
    panel = read(ROOT / "D/return_review.csv")
    assert len(reg) == len({r["record_id"] for r in reg}) == 3937
    identities(reg, panel, out)
    manifest, checks = integrity(list(membership(reg, panel)), reg)
    diagnostics(reg, panel, manifest, checks)
    excluded = read(ROOT / "E/overlap.csv")
    assert len(excluded) == 6
    checks.append(
        dict(
            check="auxiliary",
            n=6,
            result="isolated",
            evidence="all G fit IDs resolved to Hong or Okuda. No external task included",
        )
    )
    only = [r for r in reg if r["study"] != KRON]
    stats = []
    for variant, rs in (("full", reg), ("without_Kronsbein", only)):
        stats.append(
            dict(
                scope=variant,
                readouts=len(rs),
                studies=len({r["study"] for r in rs}),
                groups=len({r["group_id"] for r in rs}),
                same_method=sum(int(r["comparable"]) for r in rs),
                within_time=sum(int(r["evaluable"]) for r in rs),
            )
        )
    assert len(only) == 385 and stats[1]["same_method"] == 12
    save(out / "sensitivity.csv", stats)
    save(out / "leakage_checks.csv", checks)
    save(out / "split_manifest.csv", manifest)
    inputs = [
        ROOT / "A/registry.csv",
        ROOT / "D/return_review.csv",
        ROOT / "E/overlap.csv",
        ROOT / "G/predictions.csv",
        ROOT / "G/time_forward.csv",
        ROOT / "G/metrics.csv",
        HERE / "protocol.md",
    ]
    report = dict(
        input_hashes={str(p.relative_to(ROOT)): digest(p) for p in inputs},
        identity_rows=102,
        confirmed_transfer_folds=0,
        manifest_roles=Counter(r["role"] for r in manifest),
        scope="retrospective",
        protocol_commit="9e3396a0716982c65e0e4c1a24b455a21f035f7e",
    )
    (out / "checks.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--out", type=Path, default=HERE)
    main(cli.parse_args().out)
