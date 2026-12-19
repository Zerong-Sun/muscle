"""Check the fixed 181 synthetic TPR results, preserving missing endpoints."""

import csv
import json
from collections import Counter
from hashlib import sha256
from statistics import median

import numpy as np
from ch1_stage2_screen import ALPHABET, MODULES, SCENARIOS, WINDOW, read_mpnn
from ch1_stage2_template import ROOT, WORK, read_panel

BASE = ROOT / "outputs/alkaliprotein/ligand-2026-12-15"
OUT = BASE / "stage2"
NOM = "nominal_0p1m"
ALT = "caption_1m_sensitivity"
EPS = 1e-10
STATES = ("2FO7", "2HYZ", "mono0", "mono1")
CONTROLS = {"Q11T": "model_control", "Q11P": "rule_control", "Q11I": "checkpoint_control"}


def save(name, obj):
    (OUT / name).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def write_table(name, rows):
    with (OUT / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def digest(f):
    return sha256(f.read_bytes()).hexdigest()


def checked_context(s, mask, active, logp, parent):
    idx = np.arange(240)
    expected = (idx >= 4) & (idx < 109)
    if (
        s.shape != (240,)
        or not np.array_equal(s, [ALPHABET.index(r) for r in parent])
        or not np.array_equal(mask, np.ones(240))
        or not np.array_equal(active, expected)
        or logp.shape != (8, 240, 21)
        or not np.isfinite(logp).all()
        or not np.allclose(np.exp(logp[:, expected]).sum(axis=2), 1, atol=3e-6, rtol=0)
    ):
        raise ValueError("Incorrect parent, chain indexing, mask or probability normalization")
    return logp[:, expected]


def inputs():
    parent, history = read_panel()
    path = WORK / "synthetic_tpr_single_substitutions.csv"
    if digest(path) != "55bc8dea069aa00a894d3d0e288d796ef05d8c359e09173c466e992740bb253b":
        raise ValueError("Unexpected screen version")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    expected = {
        f"{parent[i - 1]}{i}{a}" for i in WINDOW for a in ALPHABET[:-1] if a != parent[i - 1]
    }
    if len(rows) != 1995 or {r["change"] for r in rows} != expected:
        raise ValueError("Invalid reference screen")
    prior = json.loads((WORK / "results.json").read_text())
    historical = []
    for h, item in zip(history, prior["historical"], strict=True):
        if item["id"] != h["construct_id"] or item["scopes"][NOM] != item["scopes"][ALT]:
            raise ValueError("Historical alignment or scenario mismatch")
        historical.append(
            {**{k: v for k, v in h.items() if k != "sequence"}, "scores": item["scopes"]}
        )
    save("history_with_qualifiers.json", historical)
    local, hashes = read_mpnn(parent)
    if prior["input_scores_sha256"] != hashes or prior["base"][NOM] != prior["base"][ALT]:
        raise ValueError("Review previous archive")
    contexts = {}
    for i in range(2):
        for chk in ("020", "010"):
            name = f"context_{i}_{chk}"
            file = OUT / name / f"conditional_probs_only/ref181_mono_model_{i}.npz"
            with np.load(file, allow_pickle=False) as f:
                contexts[name] = checked_context(
                    f["S"], f["mask"], f["design_mask"], f["log_p"], parent
                )
    folds = {}
    for name in STATES:
        data = json.loads((OUT / f"fold_{name}.json").read_text())
        part = name in STATES[:2]
        source = (
            WORK / f"{name}_tpr_projection.pdb"
            if part
            else BASE
            / "boltz_results_ref181_mono/predictions/ref181_mono"
            / f"ref181_mono_model_{name[-1]}.pdb"
        )
        mapping = data["fold_ddg_kcal_mol"]
        if (
            digest(source) != data["source_sha256"]
            or set(mapping) != expected
            or data["identity_controls"] != (105 if part else 240)
            or not np.isfinite(list(mapping.values())).all()
        ):
            raise ValueError("Incomparable folding estimates")
        folds[name] = mapping
    return prior["base"], rows, local, contexts, folds


def chemical(base, row):
    data = {}
    accepted = True
    for name in SCENARIOS:
        before = base[name]
        scores = {}
        supported = {m: before[m]["mean"] for m in MODULES if before[m]["mean"] is not None}
        for m in MODULES:
            denom = 239 if m == "M2" else 240
            delta = row[f"{name}_{m}_delta"]
            if name == NOM and any(
                row[f"{name}_{m}_{suffix}"] != row[f"{ALT}_{m}_{suffix}"]
                for suffix in ("coverage", "delta")
            ):
                raise ValueError("Scenario difference")
            coverage = float(row[f"{name}_{m}_coverage"])
            if (coverage > 0) != (m in supported):
                accepted = False
            if delta:
                if m not in supported or coverage <= 0:
                    raise ValueError("Unmatched delta")
                scores[m] = supported[m] + float(delta)
                accepted &= float(delta) <= EPS
            elif m in supported:
                accepted = False
            if name == NOM:
                data[f"{m}_score"] = scores.get(m)
                data[f"{m}_delta"] = float(delta) if delta else None
                data[f"{m}_n"] = round(coverage * denom)
                data[f"{m}_change_n"] = round((coverage - before[m]["coverage"]) * denom)
        if name == NOM:
            data["max_score"] = max(scores.values()) if len(scores) == 4 else None
            data["max_delta"] = (
                data["max_score"] - max(supported.values()) if len(scores) == 4 else None
            )
            data["equal_mean_delta"] = (
                sum(scores[m] - supported[m] for m in MODULES) / 4 if len(scores) == 4 else None
            )
    data["chem"] = bool(accepted and data["M1_delta"] is not None and data["M1_delta"] < -EPS)
    data["max_sensitivity"] = bool(
        accepted and data["max_delta"] is not None and data["max_delta"] < -EPS
    )
    if data["chem"] != (row["chemistry_pass"] == "True"):
        raise ValueError("Chemical gate not reproduced")
    return data


def summarize_group(group):
    return {
        "n": len(group),
        "positions": len({x["position"] for x in group}),
        "full_model_positive": sum(x["full"] for x in group),
        "max_better": sum(x["max_delta"] is not None and x["max_delta"] < -EPS for x in group),
        "any_count_loss": sum(any(x[f"{m}_change_n"] < 0 for m in MODULES) for x in group),
        "M1_count_loss": sum(x["M1_change_n"] < 0 for x in group),
        "all_local_draws": sum(x["local_positive_n"] == 32 for x in group),
        "all_full_draws": sum(x["full_positive_n"] == 32 for x in group),
        "fold_negative_both_full": sum(x["fold_full_max"] < 0 for x in group),
        "fold_below_minus_half_both_full": sum(x["fold_full_max"] < -0.5 for x in group),
        "full_sign_reversal": sum(x["fold_full_min"] < 0 < x["fold_full_max"] for x in group),
        "median_full_fold": median(x["fold_full_mid"] for x in group) if group else None,
    }


def build():
    base, rows, local, contexts, folds = inputs()
    results = []
    for row in rows:
        pos = int(row["position"])
        name = row["change"]
        data = {"change": name, "position": pos, **chemical(base, row)}
        for label, outputs in (("local", local), ("full", contexts)):
            deltas = []
            for key, values in outputs.items():
                p = values[:, pos - 5, :]
                delta = p[:, ALPHABET.index(row["alt"])] - p[:, ALPHABET.index(row["parent"])]
                d = median(delta.tolist())
                n = int(np.count_nonzero(delta > 0))
                if label == "local" and (
                    abs(d - float(row[f"{key}_log_odds"])) > EPS
                    or n != int(row[f"{key}_positive_passes"])
                ):
                    raise ValueError("Archive probability mismatch")
                data[f"{key}_log_odds"] = d
                data[f"{key}_positive_n"] = n
                deltas.append((d, n))
            data[label] = min(x[0] for x in deltas) > 0
            data[label + "_min"] = min(x[0] for x in deltas)
            data[label + "_positive_n"] = sum(x[1] for x in deltas)
        if data["local"] != (row["positive_on_both_checkpoints_and_backbones"] == "True"):
            raise ValueError("Mismatch in local group")
        data["group"] = {
            (True, True): "intersection",
            (True, False): "rules_only",
            (False, True): "local_model_only",
            (False, False): "neither",
        }[data["chem"], data["local"]]
        data["control"] = CONTROLS.get(name)
        for k in STATES:
            data["fold_" + k] = folds[k][name]
        full = [folds[k][name] for k in STATES[2:]]
        data.update(
            fold_full_min=min(full),
            fold_full_max=max(full),
            fold_full_mid=median(full),
            fold_full_span=max(full) - min(full),
            rosetta_fold_ddg=None,
            binding_ddg=None,
            maskrgnn=None,
            measured_post_DBC10=None,
        )
        results.append(data)
    groups = {
        k: [r for r in results if r["group"] == k] for k in sorted({x["group"] for x in results})
    }
    both = groups["intersection"]
    if len(both) != 10 or len({x["position"] for x in both}) != 5:
        raise ValueError("Expected 10 original entries at five positions")
    eligible = [x for x in results if x["chem"] and x["full"]]
    stable = [x for x in both if x["full"] and x["fold_full_max"] < 0]
    alternate = [x for x in results if x["max_sensitivity"] and x["local"] and x["full"]]
    summary = {
        "baseline": base,
        "total": len(results),
        "groups": {k: summarize_group(v) for k, v in groups.items()},
        "chem_and_full": summarize_group(eligible),
        "chem_and_all_structures": summarize_group([x for x in both if x["full"]]),
        "chem_and_all_structures_negative_fold": [x["change"] for x in stable],
        "also_lower_max": [x["change"] for x in stable if x["max_delta"] < -EPS],
        "both_contexts_by_chemistry": dict(
            Counter(f"{int(x['local'])}{int(x['full'])}" for x in results if x["chem"])
        ),
        "no_ph_resolution": True,
        "exploratory_max_rule": {
            "chemistry_only_count": sum(x["max_sensitivity"] for x in results),
            "with_local_and_full": summarize_group(alternate),
            "codes": [x["change"] for x in alternate],
        },
        "binding_ddg": None,
        "rosetta_ddg": None,
        "maskrgnn": None,
        "functional_validation": None,
    }
    write_table("reconciled.csv", results)
    write_table("max_sensitivity.csv", alternate)
    write_table(
        "comparators.csv", [x for x in results if x["control"] or x["group"] == "intersection"]
    )
    save("review.json", summary)
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2))
