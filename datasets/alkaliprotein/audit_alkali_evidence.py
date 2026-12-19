"""Reconcile fixed historical data and model comparisons, returning aggregates only."""

import argparse
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean, median

import audit_affinity_ligands as affinity
import audit_frozen_performance as frozen
import audit_legacy_evidence as legacy
import audit_mechanism_sites as sites
import audit_scale_diagnostics as diagnostics
from mechanisms import MODULES, score_construct
from verify_dataset import verify

OUTPUTS = Path(__file__).resolve().parents[2] / "outputs"
ARCHIVE = OUTPUTS / "alkaliprotein"
CURRENT = affinity.DATABASE
REPORT = ARCHIVE / "review-2026-12-13"
SYNTHETIC_BLI = ("synthetic_tpr_ch1_affinity", "synthetic_three_helix_haptoglobin_affinity")


def concordance(correct, tied, total):
    if not 0 <= tied <= total or not 0 <= correct <= total - tied:
        raise ValueError("Invalid concordance counts")
    return {
        "correct": correct,
        "tied": tied,
        "wrong": total - correct - tied,
        "total": total,
        "decided_share": (total - tied) / total if total else None,
        "among_decided": correct / (total - tied) if total > tied else None,
        "all_strict": correct / total if total else None,
        "half_credit": (correct + tied / 2) / total if total else None,
    }


def measure(scores, observed):
    """Lower scores should accompany higher retention. Do not break numerical ties."""
    if not all(math.isfinite(v) for v in [*scores, *observed]):
        raise ValueError("Non-finite comparison")
    x = [round(v, 12) for v in scores]
    points = [dict(score=a, capacity=b) for a, b in zip(x, observed, strict=True)]
    counts = affinity.pair_accuracy(points)
    leave_one_out = [
        affinity.spearman(x[:i] + x[i + 1 :], observed[:i] + observed[i + 1 :])
        for i in range(len(x))
    ]
    valid = [v for v in leave_one_out if v is not None]
    return {
        "distinct": len(set(x)),
        "rho": affinity.spearman(x, observed),
        "leave_one_row_out_rho_range": [min(valid), max(valid)] if valid else None,
        "pairs": concordance(**counts) if counts else None,
    }


def within_domain(panel):
    """Read original unrounded pair tallies. Rows exported in JSON are rounded."""
    domains = panel["by_domain"]
    if sum(g["variants"] for g in domains.values()) != len(panel["rows"]):
        raise ValueError("Inconsistent domain sizes")
    counts = defaultdict(list)
    for row in panel["rows"]:
        counts[row["domain"]].append(row)
    result = {}
    for label, field in (
        ("M1_mean", "full_score"),
        ("M1_component", "asn_deamidation"),
        ("count", None),
    ):
        data = {}
        for key, group in domains.items():
            members = counts[key]
            reference = measure([r["asn_count"] for r in members], [r["capacity"] for r in members])
            pairs = group[field]["pairs"] if field else reference["pairs"]
            if pairs["total"] != reference["pairs"]["total"]:
                raise ValueError("Pair denominator differs across features")
            data[key] = concordance(pairs["correct"], pairs["tied"], pairs["total"])

        def pool(keys, data=data):
            return concordance(
                *(sum(data[k][f] for k in keys) for f in ("correct", "tied", "total"))
            )

        largest = max(data, key=lambda k: data[k]["total"])
        result[label] = {
            "all": pool(data),
            "domain_macro_half_credit": fmean(v["half_credit"] for v in data.values()),
            "largest_domain_pairs": data[largest]["total"],
            "without_largest": pool(set(data) - {largest}),
            "largest_domain_rho": (
                domains[largest][field]["spearman"]
                if field
                else affinity.spearman(
                    [r["asn_count"] for r in counts[largest]],
                    [r["capacity"] for r in counts[largest]],
                )
            ),
        }
    return {"rows": len(panel["rows"]), "domains": len(domains), "metrics": result}


def archived_a(path):
    """Recount published comparisons in the archived report, with no candidate generation."""
    html = path.read_text(encoding="utf-8")
    tables = []
    for table in re.findall(r"<table.*?>(.*?)</table>", html, re.S)[:6]:
        rows = []
        for row in re.findall(r"<tr.*?>(.*?)</tr>", table, re.S):
            cells = re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", row, re.S)
            rows.append([re.sub(r"<[^>]*>", "", s).strip() for s in cells])
        tables.append(rows)
    if len(tables) != 6 or tables[5][0][-1] != "化学先验" or tables[3][0][-1] != "蛋白碱敏分":
        raise ValueError("Unexpected historical table schema")
    directions = tables[0][1:] + tables[1][1:]
    nulls = tables[2][1:]
    capacities = tables[3][1:]
    scores = {r[0]: float(r[-1].split("（")[0]) for r in tables[5][1:]}
    (later,) = [score for key, score in scores.items() if key.startswith("Z-")]
    if not directions or any(row[5] not in {"一致", "相反或未拉开"} for row in directions):
        raise ValueError("Unknown ordering label")
    return {
        "source": "archived_html_display_precision",
        "direction_flags": sum(r[5] == "一致" for r in directions),
        "direction_pairs": len(directions),
        "strict_from_printed_scores": sum(float(r[2]) < float(r[4]) for r in directions),
        "neutral_unchanged_at_print_precision": sum(float(r[1]) == float(r[2]) for r in nulls),
        "neutral_total": len(nulls),
        "table2_rows": len(capacities),
        "table2": measure([float(r[2]) for r in capacities], [float(r[1]) for r in capacities]),
        "max_prior_b_z_later": [scores["1BDD"], scores["2SPZ"], later],
        "blind_recovery": None,
    }


def synthetic_replay(tables):
    """Retrospective sensitivity only, confined to the two historical synthetic BLI tables."""
    exposures = {r["exposure_id"]: r for r in tables["exposures"]}
    statuses = {r["construct_id"]: r["sequence_status"] for r in tables["constructs"]}
    chains = defaultdict(list)
    for row in tables["chains"]:
        chains[row["construct_id"]].append(row["sequence"])
    out = {}
    for family in SYNTHETIC_BLI:
        rows = [
            r
            for r in tables["observations"]
            if r["family_id"] == family
            and r["task_id"] == "bli_binding_response"
            and affinity.direct_point(r)
        ]
        protocols = {
            (r["study_id"], r["exposure_id"], r["readout_id"], r["denominator"]) for r in rows
        }
        if len(protocols) != 1 or any(
            len(chains[r["construct_id"]]) != 1 or statuses[r["construct_id"]] != "reference_only"
            for r in rows
        ):
            raise ValueError("The historical BLI panel identity has changed")
        e = exposures[rows[0]["exposure_id"]]
        if e["alkali"] != "NaOH" or e["ph"] or e["temperature_c"]:
            raise ValueError("Revisit nominal assumption after metadata changes")
        y = [float(r["value"]) for r in rows]
        panel = {
            "rows": len(y),
            "median_percent": median(y),
            "range_percent": [min(y), max(y)],
            "reference_only": True,
            "measured_ph": None,
            "measured_temperature_c": None,
        }
        for scenario, ph in (
            ("as_recorded", None),
            ("nominal_ph_sensitivity", affinity.naoh_ph(float(e["alkali_molar"]))),
        ):
            results = [
                score_construct(
                    chains[r["construct_id"]][0], exposure={"ph": ph, "alkali": "sodium_hydroxide"}
                )
                for r in rows
            ]
            priors = [r["chemical_prior"] for r in results]
            comparisons = {}
            for key in MODULES:
                x = [r["modules"][key]["protein_score"] for r in results]
                covered = sum(bool(p["module_coverage"][key]) for p in priors)
                comparisons[key] = {
                    "supported_rows": covered,
                    "metrics": measure(x, y) if covered == len(y) else None,
                }
            maxima = [r["score"] for r in priors]
            comparisons["max"] = measure(maxima, y) if None not in maxima else None
            panel[scenario] = {
                "ph": ph,
                "attributions": dict(Counter(r["module"] or r["attribution"] for r in priors)),
                "comparisons": comparisons,
            }
        out[family] = panel
    return out


def site_checks():
    lu = {}
    for k, p in sites.lu_panel().items():
        lu[k] = {
            key: p[key]
            for key in (
                "all_131_mabs",
                "mabs_with_a_reported_site",
                "motif_baseline_all_mabs",
                "spearman_score_vs_reported_pp",
            )
        }
        lu[k]["contrast"] = "reported_vs_unlabelled"
    delmar = diagnostics._delmar_rows()
    groups = {"all": delmar, "validation_subset": [r for r in delmar if r["split"] == "validation"]}
    comparison = {}
    for name, panel in groups.items():
        labels = [r["label"] for r in panel]
        comparison[name] = {
            "n": len(panel),
            "reported": sum(labels),
            "auc": diagnostics.auc([r["score"] for r in panel], labels),
            "baseline_auc": diagnostics.auc([r["ng"] for r in panel], labels),
        }
    return {
        "lu": lu,
        "delmar": comparison,
        "chain_linkage": sites.database_inventory(),
        "m3_single_protein": {
            k: v
            for k, v in sites.racemization_panel().items()
            if k in {"sites", "positives", "proteins", "pooled_auc", "top1_hit", "top1_chance"}
        },
    }


def run_audit():
    parent_file = ARCHIVE / "affinity-ligands/summary.json"
    old_file = OUTPUTS / "alkali-score-panel/als/index.html"
    prior = json.loads(parent_file.read_text(encoding="utf-8"))
    grade = ARCHIVE / "scale-diagnostics/diagnostics.json"
    archive = json.loads(grade.read_text())
    review = {}
    for path in (ARCHIVE / "release-v0.6.2", ARCHIVE / "local-v0.6.2-affitin", CURRENT):
        tables = verify(path)
        review[path.name] = {"tables": len(tables), "observations": len(tables["observations"])}
    replay = synthetic_replay(tables)
    frozen_report = frozen.run_audit(OUTPUTS)
    legacy_report = legacy.run_audit(OUTPUTS)
    if frozen_report["database"]["observations"] != len(tables["observations"]):
        raise ValueError("Snapshot size mismatch")
    files = [
        old_file,
        grade,
        parent_file,
        CURRENT / "manifest.json",
        sites.EXPANSION,
        sites.DELMAR,
        OUTPUTS / legacy.TRAINING,
        *(OUTPUTS / path for path in legacy.ARCHIVES.values()),
    ]
    return {
        "schema": "alkaliprotein.evidence_review.v1",
        "status": "retrospective_only",
        "snapshots": review,
        "rules_sha256": {
            f.name: hashlib.sha256(f.read_bytes()).hexdigest()
            for f in [
                sites.HERE / "validation/deamidation_coefficient_model.json",
                *sorted((sites.HERE / "validation/mechanisms").glob("*.json")),
            ]
        },
        "sha256": {
            str(f.relative_to(OUTPUTS)): hashlib.sha256(f.read_bytes()).hexdigest() for f in files
        },
        "sites": site_checks(),
        "composition_in_sample_r2": {
            key: v["r2"] for key, v in archive["B_composition"]["composition_fit"].items()
        },
        "protein_l": within_domain(prior["protein_l"]),
        "protein_a": archived_a(old_file),
        "synthetic_bli": replay,
        "direct_panels": affinity.database_panels(),
        "frozen": frozen_report,
        "legacy": legacy_report,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=REPORT / "evidence.json")
    output = parser.parse_args().output
    report = run_audit()
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    print(output)
