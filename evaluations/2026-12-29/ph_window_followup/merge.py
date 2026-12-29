"""Join the audited records and produce reproducible evidence counts for both tasks."""

import argparse
import csv
import json
import math
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from pathlib import Path

import duckdb
from isolation import assess, safety_checks
from linkage import HERE, KEYS, ROOT, R, norm, old_db, old_pool, read, save, sha, verify

DEL = "10.1039/d4ob01289e"
BOUND = "10.1021/bi802027g"


def old_inventory(records, folder):
    source_keys = defaultdict(set)
    for r in records:
        source_keys[r["study"]].add(norm(r["study"]))
        if r["pmcid"]:
            source_keys[r["study"]].add(norm(r["pmcid"]))
    matches = defaultdict(set)

    def flag(name, values):
        present = {norm(x) for row in values for x in row if x}
        for k, aliases in source_keys.items():
            if aliases & present:
                matches[k].add(name)

    refs = read(R / "inputs.csv")
    for r in refs:
        verify(sha(ROOT / r["path"]) == r["sha256"], "historical database changed")
    legacy = next(ROOT / r["path"] for r in refs if r["path"].endswith(".sqlite"))
    v10 = next(ROOT / r["path"] for r in refs if r["path"].endswith(".duckdb"))
    with closing(sqlite3.connect(legacy.as_uri() + "?mode=ro", uri=True)) as db:
        for table in ("observations", "frozen_observations", "source_review_registry"):
            flag("legacy_" + table, db.execute("SELECT DISTINCT study_id FROM " + table))
    with duckdb.connect(str(v10), read_only=True) as db:
        for table, col in [
            ("observations", "study_id"),
            ("analytical", "study_id"),
            ("literature_readouts", "doi"),
            ("stability", "doi"),
            ("v10_catalog", "doi,pmcid"),
            ("v10_external_papers", "doi,pmcid"),
            ("v10_all_pairs", "pmcid"),
        ]:
            flag("v10_" + table, db.execute(f"SELECT DISTINCT {col} FROM {table}").fetchall())
    with closing(old_db()) as db:
        for table in (
            "a_registry",
            "a_support",
            "b_recovery_stages",
            "c_alkaline_readouts",
            "d_extension",
            "d_return_review",
            "d_panel_links",
            "f_mixtures",
        ):
            flag(table, db.execute(f"SELECT DISTINCT study FROM {table}"))
        flag(
            "prior_title_only",
            db.execute("SELECT study,pmcid FROM f_screening_log WHERE batch='F02'"),
        )
        before = {}
        for table, key in [
            ("c_alkaline_readouts", "readout_id"),
            ("b_recovery_stages", "record_id"),
        ]:
            before.update(
                {
                    row[key]: (row["study"], row["value"])
                    for row in db.execute("SELECT * FROM " + table)
                }
            )
        for i, row in enumerate(db.execute("SELECT * FROM d_extension ORDER BY rowid"), 1):
            before[f"D/extension.csv:{i}"] = (row["study"], row["value"])
    linked = set()
    for r in records:
        ref = r["old_id"]
        if ref:
            src, val = before[ref]
            verify(
                ref not in linked and norm(src) in source_keys[r["study"]] and val == r["value"],
                "invalid previous reading " + ref,
            )
            linked.add(ref)
        elif matches[r["study"]] - {"prior_title_only"}:
            # The four static acid controls are from a separate source file.
            verify(r["study"] == DEL and "HdT5_HCl/" in r["locator"], "unresolved study overlap")
            verify(
                not any(
                    "HdT5_HCl/" in x["source_locator"] for x in read(R / "B/recovery_stages.csv")
                ),
                "albumin file previously indexed",
            )
    audit = []
    for k in sorted(source_keys):
        group = [r for r in records if r["study"] == k]
        new = [r for r in group if not r["old_id"]]
        audit.append(
            dict(
                study=k,
                sources="|".join(sorted(matches[k])),
                review_rows=len(group),
                linked_old=len(group) - len(new),
                new_rows=len(new),
                unique_claims=len({r["fact_id"] for r in new}),
                author_values=sum(r["quality"] == "exact" for r in new),
                figure_points=sum(r["quality"] == "estimate" for r in new),
            )
        )
    save(folder / "dedup_sources.csv", audit)


def collect():
    records = []
    with (HERE / "exchange.csv").open() as f:
        fields = next(csv.reader(f))
    for k in KEYS[1:]:
        for r in read(HERE / k / "observations.csv"):
            verify(list(r) == fields and r["study"] and r["locator"], "missing evidence")
            r["stream"] = k
            r["fact_id"] = "Huang_Fig8_combined" if r["study"] == BOUND else r["record_id"]
            records.append(r)
    seen = set()
    for r in records:
        key = tuple(
            norm(r[s])
            for s in (
                "study",
                "locator",
                "material",
                "arm",
                "stage",
                "endpoint",
                "ph",
                "delay_h",
                "hours",
                "unit",
                "method",
            )
        )
        verify(key not in seen, "duplicate source value")
        seen.add(key)
    verify(len({r["record_id"] for r in records}) == len(records), "duplicate exchange id")
    return records


def pass_measurement(r):
    return (
        r["identity"] in ("entity", "chain")
        and r["quality"] == "exact"
        and r["rights"] == "open"
        and all(r[k] for k in ("method", "endpoint", "denominator", "unit", "value", "context_id"))
        and math.isfinite(float(r["value"]))
    )


def evaluate(group, task, *, aliquot_verified=False):
    # Missing clocks, uncertain denominator and different subpopulations fail closed.
    enough = [r for r in group if pass_measurement(r)]
    same = (
        len(
            {
                tuple(
                    r[c]
                    for c in (
                        "study",
                        "material",
                        "method",
                        "endpoint",
                        "denominator",
                        "unit",
                        "context_id",
                    )
                )
                for r in enough
            }
        )
        == 1
    )
    if not same:
        return False
    if task == "gradient":
        values = [
            r
            for r in enough
            if (
                r["stage"] == "during"
                or (
                    r["stage"] == "returned"
                    and r["return_ph"]
                    and r["delay_h"]
                    and float(r["delay_h"]) >= 0
                )
            )
            and r["hours"]
            and r["temp_c"]
            and r["ph"]
            and float(r["ph"]) >= 8
            and float(r["hours"]) > 0
        ]
        return (
            len({float(r["ph"]) for r in values}) >= 2
            and len(
                {
                    tuple(r[k] for k in ("hours", "temp_c", "stage", "return_ph", "delay_h"))
                    for r in values
                }
            )
            == 1
        )
    clocked = [
        r
        for r in enough
        if r["stage"] == "baseline"
        or (
            r["ph"]
            and r["hours"]
            and float(r["hours"]) > 0
            and r["temp_c"]
            and (r["stage"] == "during" or (r["return_ph"] and r["delay_h"]))
        )
    ]
    if not aliquot_verified:
        return False
    baselines = {r["record_id"] for r in clocked if r["stage"] == "baseline"}

    def arms(stage):
        return {
            tuple(r[c] for c in ("reference_id", "arm", "ph", "hours", "temp_c"))
            for r in clocked
            if r["stage"] == stage
            and r["reference_id"] in baselines
            and r["arm"]
            and r["context_id"]
            and (stage == "during" or float(r["delay_h"]) >= 0)
        }

    return bool(arms("during") & arms("returned"))


def routes(folder):
    docs = (
        read(HERE / "recovery/sources.csv")
        + read(HERE / "gradient/source_review.csv")
        + read(HERE / "review/sources.csv")
    )
    output = []
    for r in read(R / "routed_leads.csv"):
        doc = next(
            t for t in docs if t["pmcid"] == r["pmcid"] and norm(t["study"]) == norm(r["study"])
        )
        detail = doc.get("limitation") or doc.get("reason") or doc["decision"]
        output.append(
            dict(
                pmcid=r["pmcid"],
                study=r["study"],
                target=r["target"],
                source=r["source"],
                outcome=detail,
                strict_training=0,
            )
        )
    verify(len({r["pmcid"] for r in output}) == 8, "unresolved routes")
    save(folder / "routed.csv", output)


def check_groups(records, folder):
    keyed = {r["record_id"]: r for r in records}
    groups = []

    def register(label, task, ids, limitation):
        block = [keyed[k] for k in ids]
        verify(len(set(r["study"] for r in block)) == 1, "merged studies")
        # Stress test: even granting the unverified aliquot relationship
        # must not produce a positive without an explicit independent review.
        if evaluate(block, task, aliquot_verified=True):
            raise ValueError(
                "new candidate needs primary review before independent split: " + label
            )
        groups.append(
            dict(
                group_name=label,
                task=task,
                study=block[0]["study"],
                count=len(block),
                old_rows=sum(bool(r["old_id"]) for r in block),
                record_ids="|".join(ids),
                stages="|".join(sorted({r["stage"] for r in block})),
                strict=0,
                reason=limitation,
            )
        )

    for i, r in enumerate(read(HERE / "gradient/comparisons.csv"), 1):
        ids = r["record_ids"].split("|")
        if r["matched"] == "1":
            pts = [keyed[k] for k in ids]
            verify(
                len({v["ph"] for v in pts}) >= 2 and min(float(v["ph"]) for v in pts) >= 8,
                "not a gradient",
            )
            verify(
                len(
                    {
                        tuple(
                            v[k]
                            for k in (
                                "study",
                                "material",
                                "temp_c",
                                "hours",
                                "endpoint",
                                "method",
                                "unit",
                                "denominator",
                                "context_id",
                            )
                        )
                        for v in pts
                    }
                )
                == 1,
                "gradient context",
            )
        register("G" + str(i), "gradient", ids, r["scope"] + " " + r["reason"])
    for r in read(HERE / "recovery/groups.csv"):
        ids = list(
            dict.fromkeys(v for key in ("ids", "baseline_ids") for v in r[key].split("|") if v)
        )
        register(r["context_id"], "recovery", ids, r["reason"])
    for s in read(HERE / "review/stages.csv"):
        register(
            "PAE_" + s["arm"],
            "recovery",
            [s[k] for k in ["baseline", "during", "returned"]],
            "shared process baseline and unverified return clock",
        )
    aux = defaultdict(list)
    for r in records:
        if r["stream"] == "review" and (not r["old_id"] or r["quality"] == "conflict"):
            aux[r["context_id"]].append(r["record_id"])
    for c, ids in aux.items():
        register(c, "recovery", ids, keyed[ids[0]]["reason"])
    grouped = {rid for g in groups for rid in g["record_ids"].split("|")}
    for r in records:
        if r["record_id"] not in grouped:
            verify(r["stage"] == "baseline", "missing group: " + r["record_id"])
            register("control_" + r["record_id"], "gradient", [r["record_id"]], "reference only")
    save(folder / "group_checks.csv", groups)


def summarize(records):
    summary = []
    for k in (*KEYS[1:], "total"):
        subset = [r for r in records if r["stream"] == k or k == "total"]
        fresh = [r for r in subset if not r["old_id"]]
        facts = list({r["fact_id"]: r for r in fresh}.values())
        quality = Counter(r["quality"] for r in facts)
        controls = sum(r["stage"] == "baseline" and r["quality"] == "exact" for r in facts)
        verify(
            len(facts) == sum(quality[q] for q in ["exact", "bound", "estimate", "qualitative"]),
            "unknown quality",
        )
        summary.append(
            dict(
                stream=k,
                records=len(subset),
                previous=len(subset) - len(fresh),
                new_links=len(fresh),
                new_facts=len(facts),
                studies_with_new_facts=len({r["study"] for r in fresh}),
                exact=quality["exact"],
                exact_baselines=controls,
                exact_non_baseline=quality["exact"] - controls,
                estimates=quality["estimate"],
                bounds=quality["bound"],
                qualitative=quality["qualitative"],
            )
        )
    return summary


def add_new(records, old):
    known = {r["record_id"] for r in old}
    verify(len(known) == len(old), "duplicate old records")
    keys = set()
    for r in records:
        r["first_occurrence"] = int(not r["old_id"] and r["fact_id"] not in keys)
        keys.add(r["fact_id"])
        if not r["first_occurrence"]:
            continue
        verify(r["record_id"] not in known, "identifier collision")
        cohort = r["parent_group"]
        if cohort == "antibody_Fc":
            cohort = "IgG_related"
        if cohort in ("serum_albumin", "albumin", "HSA", "BSA"):
            cohort = "albumin_related"
        old.append(
            dict(
                record_id=r["record_id"],
                group_id=r["context_id"],
                study=r["study"],
                doi=r["study"],
                material=r["material"],
                prior="",
                identity=r["identity"],
                block=cohort,
                trajectory=r["context_id"],
                control_id=r["reference_id"],
                physical_reading=r["fact_id"],
                secondary="",
                signature="|".join(
                    r[k] for k in ("stage", "method", "endpoint", "denominator", "unit")
                ),
                ph=r["ph"],
                usable_readings=0,
                recovery_ok=0,
                composition_ok=0,
                joint=0,
                multi_site=0,
                admission="excluded",
                reason=r["reason"],
                measurement_increment=1,
            )
        )


def run(folder):
    folder.mkdir(exist_ok=True, parents=True)
    records = collect()
    old_inventory(records, folder)
    routes(folder)
    check_groups(records, folder)
    summary = summarize(records)
    fresh_exact = [
        r
        for r in records
        if not r["old_id"] and r["quality"] == "exact" and r["stage"] != "baseline"
    ]
    timed = [r for r in fresh_exact if r["temp_c"] and r["hours"] and float(r["hours"]) > 0]
    verify(
        len(timed) == 16 and all(r["parent_group"] in ("perilla-PPI", "pork-MP") for r in timed),
        "timing sensitivity",
    )
    for side in ("all", "new"):
        block = [
            r
            for r in records
            if r["quality"] == "exact"
            and r["identity"] in ("entity", "chain")
            and r["stage"] != "baseline"
            and r["hours"]
            and float(r["hours"]) > 0
            and r["temp_c"]
            and (side == "all" or not r["old_id"])
        ]
        verify(
            not any(r["stage"] == "returned" and r["delay_h"] and r["return_ph"] for r in block),
            "unmatched return candidate",
        )
        by_material = defaultdict(set)
        for r in block:
            if r["ph"] and float(r["ph"]) >= 8:
                by_material[(r["study"], r["material"])].add(float(r["ph"]))
        verify(
            all(len(phs) < 2 for phs in by_material.values()),
            "possible gradient without background or licence gate",
        )
    save(folder / "counts.csv", summary)
    breakdown = []
    for key in ["gradient", "recovery", "review", "total"]:
        group = [r for r in fresh_exact if key == "total" or key == r["stream"]]
        with_id = [r for r in group if r["identity"] in ("entity", "chain")]
        breakdown.append(
            dict(
                stream=key,
                exact_non_baseline=len(group),
                identified_entity=len(with_id),
                identified_and_open=sum(r["rights"] == "open" for r in with_id),
                timed_all=sum(r in timed for r in group),
                timed_identified=sum(r in timed for r in with_id),
                training_groups=0,
                validation_groups=0,
            )
        )
    save(folder / "admission.csv", breakdown)
    old = old_pool(folder)
    add_new(records, old)
    save(folder / "evidence.csv", records)
    save(folder / "independence.csv", assess(old))
    save(folder / "artificial_checks.csv", safety_checks())
    save(folder / "membership.csv", old)
    ids = read(HERE / "identity/identity.csv")
    verify(
        all((r["identity"] == "chain") == (r["complete_author_chains"] == "1") for r in ids),
        "chain flag mismatch",
    )
    stats = dict(
        identity=Counter(r["identity"] for r in ids),
        exposure_controls=sum(r["first_occurrence"] and r["stage"] == "baseline" for r in records),
        audit_rows=len(old),
        prior=3977,
        new_fact_count=sum(r["measurement_increment"] for r in old),
        eligibility=Counter(r["admission"] for r in old),
        sources_with_new_data=summary[-1]["studies_with_new_facts"],
    )
    (folder / "integration.json").write_text(json.dumps(stats, indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--out", type=Path, required=True)
    run(cli.parse_args().out)
