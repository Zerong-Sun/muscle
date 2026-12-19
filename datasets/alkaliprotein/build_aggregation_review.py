"""Versioned 2026-12-13 aggregate-only review. Reads archives and never updates source DBs."""

import json
import math
import sqlite3
from contextlib import closing
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import audit_aggregation as pairing
import audit_blend_limits as limits
import audit_ch1_folds as ch1
import audit_external_scope as external
import audit_frozen_performance as frozen
import audit_matched_modalities as modalities
import audit_reviewed_endpoints as reviewed
import duckdb

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
OUTPUTS = ROOT / "outputs"
DATE = "2026-12-13"
REPORT = OUTPUTS / "alkaliprotein" / f"aggregation-review-{DATE}"
PROTOCOL = ROOT / "prd/alkali" / f"aggregation_protocol_{DATE}.md"
PLAN_HASH = "126963cc424a8e05982b646a8439085f5944be5f6a22057d0d07d65d013f8d37"
HF_REVISION = "fcbab36a6a096b0be9cd9fb55bb3cc8b65c55a38"
SCHEMA = "alkaliprotein.aggregate_audit.v1"
PUBLIC_KEYS = ("metadata", "binding", "public_endpoints", "external")
DDL = {
    "documents": "section TEXT PRIMARY KEY, body TEXT NOT NULL, digest TEXT NOT NULL",
    "coverage": """scenario TEXT, family TEXT, observations INTEGER, m1 INTEGER, m2 INTEGER,
            m3 INTEGER, m4 INTEGER, complete INTEGER, PRIMARY KEY (scenario, family),
            CHECK (complete BETWEEN 0 AND observations)""",
    "ranking": """scenario TEXT, family TEXT, method TEXT, status TEXT NOT NULL,
            correct INTEGER, tied INTEGER, opposite INTEGER, pairs INTEGER,
            concordance DOUBLE, spearman DOUBLE, PRIMARY KEY (scenario, family, method),
            FOREIGN KEY (scenario, family) REFERENCES coverage(scenario, family),
            CHECK (pairs=correct+tied+opposite), CHECK (concordance BETWEEN 0 AND 1),
            CHECK ((status='assessed' AND pairs>0 AND concordance IS NOT NULL)
                OR (status='incomplete_coverage' AND pairs IS NULL AND concordance IS NULL))""",
    "within_fold_ch1": """method TEXT PRIMARY KEY, pairs INTEGER, correct INTEGER,
            tied INTEGER, opposite INTEGER, concordance DOUBLE, fold_macro_concordance DOUBLE,
            fold_macro_mae_pp DOUBLE, CHECK (pairs=correct+tied+opposite),
            CHECK (concordance BETWEEN 0 AND 1)""",
    "interval_mae": """cohort TEXT, endpoint TEXT, protocol TEXT, method TEXT,
            observations INTEGER, studies INTEGER, study_macro_pp DOUBLE NOT NULL,
            group_macro_pp DOUBLE, worst_study_pp DOUBLE,
            PRIMARY KEY (cohort,endpoint,protocol,method),
            CHECK (study_macro_pp>=0 AND observations>=studies AND studies>0)""",
    "retrospective_bounds": """method TEXT PRIMARY KEY, frozen_pp DOUBLE NOT NULL,
            monotone_floor_pp DOUBLE NOT NULL, CHECK (frozen_pp+1e-8>=monotone_floor_pp)""",
    "decisions": "criterion TEXT PRIMARY KEY, outcome TEXT NOT NULL, explanation TEXT NOT NULL",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def encoded(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, allow_nan=False, indent=2) + "\n"


def rule_files():
    return [
        *HERE.glob("mechanisms/*.py"),
        *HERE.glob("validation/mechanisms/*.json"),
        HERE / "mechanism_library/catalog.csv",
        HERE / "alkali_lability_score.py",
        HERE / "alkali_deamidation_coefficient.py",
        HERE / "validation/deamidation_coefficient_model.json",
    ]


def inputs():
    sources = [
        *rule_files(),
        HERE / "alkali_risk_score.py",
        HERE / "integrity_scores.py",
        HERE / "verify_dataset.py",
        HERE / "audit_legacy_evidence.py",
    ]
    for mod in (pairing, limits, ch1, external, frozen, modalities, reviewed):
        sources.append(Path(mod.__file__))
    sources.append(Path(__file__))
    return {str(p.relative_to(HERE)): digest(p) for p in sources}


def collect():
    reference = REPORT / "hf-reference"
    if digest(PROTOCOL) != PLAN_HASH or digest(reference / "manifest.json") != pairing.RELEASE:
        raise ValueError("Unexpected protocol or HF reference")
    hashes = inputs()
    d = {
        "metadata": {
            "schema": SCHEMA,
            "date": DATE,
            "plan_sha256": PLAN_HASH,
            "data_revision": HF_REVISION,
            "retrospective": True,
            "rules_sha256": sha256(
                encoded(
                    {
                        str(p.relative_to(HERE)): hashes[str(p.relative_to(HERE))]
                        for p in rule_files()
                    }
                ).encode()
            ).hexdigest(),
        },
        "binding": pairing.run_audit(OUTPUTS),
        "public_endpoints": reviewed.run_audit(OUTPUTS),
        "external": external.run_audit(reference / "external_validation/2026-12-09"),
        "frozen": frozen.run_audit(OUTPUTS),
        "structure": modalities.run_audit(OUTPUTS),
        "limits": limits.run_audit(OUTPUTS),
        "ch1_folds": ch1.run_audit(OUTPUTS),
        "code_hashes": hashes,
    }
    if hashes != inputs() or digest(PROTOCOL) != PLAN_HASH:
        raise ValueError("Source changed during review")
    validate(d)
    return d


def validate(d):
    if (
        d["binding"]["release_manifest_sha256"]
        != d["public_endpoints"]["checks"]["snapshot_manifest_sha256"]
    ):
        raise ValueError("Release mismatch")
    fold = d["ch1_folds"]
    if (
        fold["status"] != "retrospective_reference_chains_only"
        or fold["identical_links"] != 16
        or fold["within_fold_pairs"] != 18
        or any(not m or m["total"] != 18 for m in fold["methods"].values())
    ):
        raise ValueError("Incomplete historical same-fold panel")
    a = d["frozen"]["performance"][frozen.ENZYME][frozen.STRICT]
    b = d["structure"]
    stats = b["coverage"]
    if (
        a["observations"] != stats["full"]["rows"]
        or a["observations"] != d["limits"]["observations"]
        or a["studies"] != d["limits"]["studies"]
        or a["groups"] != d["limits"]["strict_groups"]
        or stats["matched"]["rows"] + stats["missing"]["rows"] != a["observations"]
    ):
        raise ValueError("Cohorts differ")
    for k, alias in [
        ("esm35", "esm35m"),
        ("esm150", "esm150m"),
        ("conditions", "conditions"),
        ("physchem", "conditions_sequence"),
    ]:
        if not math.isclose(
            a["study_macro_interval_mae_pp"][k],
            b["full"]["study_macro_mae_pp"][alias],
            abs_tol=1e-9,
        ):
            raise ValueError("Archived full baselines differ")
    if not math.isclose(
        d["frozen"]["strict_paired"]["delta_pp"],
        b["full"]["paired"]["esm35m"]["group_delta_pp"],
        abs_tol=1e-9,
    ):
        raise ValueError("Paired summaries differ")
    for name, scenario in d["binding"]["scenarios"].items():
        for family, panel in scenario["panels"].items():
            expected = pairing.PANELS[family] if name == "nominal_ph_sensitivity" else 0
            if panel["complete"] != expected or bool(panel["methods"]["equal"]) != bool(expected):
                raise ValueError("Inconsistent coverage decision")
        for key, v in scenario["summary"].items():
            data = [r["methods"][key] for r in scenario["panels"].values()]
            if not all(data):
                if v is not None:
                    raise ValueError("Unexpected aggregation with a missing panel")
                continue
            rates = []
            for row in data:
                if row["total"] != sum(row[k] for k in ("correct", "tied", "wrong")):
                    raise ValueError("Pair count mismatch")
                rate = (row["correct"] + 0.5 * row["tied"]) / row["total"]
                if rate != row["half_credit"]:
                    raise ValueError("Incorrect tie scoring")
                rates.append(rate)
            if v["macro"] != sum(rates) / 2 or v["worst"] != min(rates):
                raise ValueError("Incorrect aggregation")
    if (
        any(
            m and m["beats_controls_on_both"]
            for m in d["binding"]["scenarios"]["nominal_ph_sensitivity"]["summary"].values()
        )
        or d["limits"]["per_observation_convex_floor_pp"] < 20
        or d["external"]["all_three_domain_groups"]
        or d["external"]["prospective_rows"]
    ):
        raise ValueError("Change to a release conclusion requires review")


def tables(d):
    result = {name: [] for name in DDL}
    for name, section in d.items():
        body = encoded(section)
        result["documents"].append((name, body, sha256(body.encode()).hexdigest()))
    for scene, v in d["binding"]["scenarios"].items():
        for family, r in v["panels"].items():
            result["coverage"].append(
                (scene, family, r["rows"], *(r["covered"][c] for c in pairing.CODES), r["complete"])
            )
            for key, m in r["methods"].items():
                fields = ("correct", "tied", "wrong", "total", "half_credit", "rho")
                result["ranking"].append(
                    (
                        scene,
                        family,
                        key,
                        "assessed" if m else "incomplete_coverage",
                        *((m or {}).get(f) for f in fields),
                    )
                )
    for name, m in d["ch1_folds"]["methods"].items():
        result["within_fold_ch1"].append(
            (
                name,
                m["total"],
                m["correct"],
                m["tied"],
                m["wrong"],
                m["half_credit"],
                m["fold_macro_half_credit"],
                m["mae_pp"],
            )
        )
    for section in ("public_endpoints", "frozen"):
        for task, protocols in d[section]["performance"].items():
            for protocol, panel in protocols.items():
                for model, err in panel["study_macro_interval_mae_pp"].items():
                    result["interval_mae"].append(
                        (
                            section,
                            task,
                            protocol,
                            model,
                            panel["observations"],
                            panel["studies"],
                            err,
                            None,
                            None,
                        )
                    )
    s = d["structure"]
    for name in ("full", "matched", "missing", "full_on_matched", "fallback"):
        cov = s["coverage"][{"fallback": "full", "full_on_matched": "matched"}.get(name, name)]
        group = s[name]
        for model, err in group["study_macro_mae_pp"].items():
            result["interval_mae"].append(
                (
                    name,
                    s["endpoint"],
                    s["protocol"],
                    model,
                    cov["rows"],
                    cov["study_id"],
                    err,
                    group["group_macro_mae_pp"][model],
                    group["worst_study_mae_pp"][model],
                )
            )
    for label, metric in d["limits"]["by_model"].items():
        result["retrospective_bounds"].append(
            (label, metric["frozen_mae_pp"], metric["monotone_min_pp"])
        )
    result["decisions"] = [
        (
            "chemical_to_binding",
            "withhold",
            "No tested combination beat all controls in both panels",
        ),
        (
            "enzyme_under_20_pp",
            "unmet",
            "Even the label-informed convex envelope misses the target",
        ),
        (
            "application_point_score",
            "withhold",
            "No triply matched domains in the external archive",
        ),
        ("prospective", "unavailable", "No prospective observations in this audit"),
    ]
    return result


def check_archive(path, expected):
    sqlite = path.suffix == ".sqlite"
    db = (
        sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)
        if sqlite
        else duckdb.connect(str(path), read_only=True)
    )
    with closing(db):
        if sqlite and (
            db.execute("PRAGMA integrity_check").fetchall() != [("ok",)]
            or db.execute("PRAGMA foreign_key_check").fetchall()
        ):
            raise ValueError("SQLite integrity failure")
        for name in DDL:
            rows = db.execute(f"SELECT * FROM {name}").fetchall()
            if sorted(rows) != sorted(expected[name]):
                raise ValueError(f"Archive mismatch in {name}")


def save_archive(path, data):
    sqlite = path.suffix == ".sqlite"
    db = sqlite3.connect(path) if sqlite else duckdb.connect(str(path))
    with closing(db):
        if sqlite:
            db.execute("PRAGMA foreign_keys=ON")
        db.execute("BEGIN")
        for name, ddl in DDL.items():
            db.execute(f"CREATE TABLE {name} ({ddl})")
            placeholders = ",".join("?" for _ in data[name][0])
            db.executemany(f"INSERT INTO {name} VALUES ({placeholders})", data[name])
        db.commit()
    check_archive(path, data)


def build():
    d = collect()
    values = tables(d)
    files = ["review.json", "public-summary.json", "evaluation.sqlite", "evaluation.duckdb"]
    with TemporaryDirectory(dir=REPORT) as directory:
        scratch = Path(directory)
        (scratch / "review.json").write_text(encoded(d))
        (scratch / "public-summary.json").write_text(encoded({k: d[k] for k in PUBLIC_KEYS}))
        for name in files[2:]:
            save_archive(scratch / name, values)
        for name in files:
            (scratch / name).replace(REPORT / name)
    return {k: len(v) for k, v in values.items()}


if __name__ == "__main__":
    print(encoded(build()))
