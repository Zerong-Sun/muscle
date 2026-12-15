"""Rebuild the public commercial evidence snapshot and EMPTY project forms."""

import argparse
import csv
import json
from decimal import Decimal
from pathlib import Path

import duckdb

if __package__:
    from . import ligand_stage4 as stage4
    from . import score_audit
else:
    import ligand_stage4 as stage4
    import score_audit

s = stage4.BASE
D = Decimal
DATE = "2026-12-15"
SOURCES = s.SOURCE.parent
DEFAULT = s.ROOT / "recomputed_archive"
EXTRA = {x: SOURCES / f"{x}.csv" for x in ("capture", "supplement", "readiness")}


AUDITS = {
    k: SOURCES / f"{k}.csv"
    for k in ("structure_qc", "objects", "model_audit", "score_comparison", "endpoint_status")
}


def csv_out(path, rows):
    rows = list(rows)
    with path.open("w", newline="", encoding="utf-8") as stream:
        w = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def json_out(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2) + "\n")


def normalized(raw):
    for row in raw:
        # The old rt_min field refers to the loading step for the loaded study.
        item = dict(row)
        rt = item.pop("rt_min")
        item["load_rt_min"] = rt if row["study"] in ("A_lifetime", "A_pcc") else ""
        item["assay_rt_min"] = "" if row["study"] == "A_lifetime" else rt
        if row["study"] == "A_lifetime":
            item["context"] += " / separate assay RT not specified"
        yield item


def rounding(values):
    (a, b) = ([D(str(values[m][c]["dbc10_mg_ml"])) for c in ("1", "100")] for m in s.PAIRS["A"])

    def effect(d):
        return float(100 * ((b[1] + d) / (b[0] - d) - (a[1] - d) / (a[0] + d)))

    return {
        "lowest_pp": effect(D("-0.05")),
        "highest_pp": effect(D("0.05")),
        "printed_precision_only": True,
        "is_confidence_interval": False,
    }


def capture(rows):
    reference, alt = s.PAIRS["A"]
    capto, vl = s.PAIRS["L"]
    expected = {
        "A_single": (reference, alt),
        "L_Fab": (capto,),
        "Dong_A": (reference, vl),
        "Dong_B": (reference, vl),
    }
    if len(rows) != sum(map(len, expected.values())):
        raise ValueError("Unexpected number of capture records")
    out = []
    for study, materials in expected.items():
        selected = [r for r in rows if r["study"] == study]
        if {r["material"] for r in selected} != set(materials):
            raise ValueError(f"Unexpected product for {study}")
        s.same(selected, ("url", "analyte"))
        if study.startswith("Dong"):
            s.same(selected, ("load_g_l",))
        for r in selected:
            if r["material"] not in s.PAIRS[r["family"]] or not r["url"].startswith("https://"):
                raise ValueError("Check capture product or source")
            for key in list(r)[4:14]:
                if r[key]:
                    s.number(r, key, percent=key.endswith("_pct"))
            recovered = (
                s.number(r, "load_g_l", positive=True)
                * s.number(r, "yield_pct", positive=True, percent=True)
                / 100
            )
            out.append({**r, "calculated_recovered_g_l": str(recovered)})

    def pair(study):
        return [
            next(r for r in out if r["study"] == study and r["material"] == name)
            for name in expected[study]
        ]

    x, y = [D(r["calculated_recovered_g_l"]) for r in pair("A_single")]
    comparisons = {}
    for study in ("Dong_A", "Dong_B"):
        first, second = pair(study)
        comparisons[study] = {
            k: float(D(second[k]) - D(first[k]))
            for k in ("yield_pct", "sec_monomer_pct", "process_yield_pct")
        }
    return out, {
        "A_single_if_both_pass_equal_bed_only": {
            "recovered_g_l": [float(x), float(y)],
            "break_even_total_cost_ratio": float(y / x),
            "break_even_premium_pct": float(100 * (y / x - 1)),
            "lifetime_cost": None,
        },
        "VL_minus_LX_pp_different_processes": comparisons,
    }


def evidence():
    raw = s.read(s.SOURCE)
    result = s.public_results(raw)
    if len(raw) != 27:
        raise ValueError("Upstream source table changed")
    extra = s.read(EXTRA["supplement"])
    if len(extra) != 17 or len({r["evidence_id"] for r in extra}) != 17:
        raise ValueError("Check supplement records")
    for r in extra:
        if r["qualifier"] == "observed_range" and not (
            s.number(r, "lower_value") <= s.number(r, "upper_value")
        ):
            raise ValueError("Inverted range")
        if not r["url"].startswith("https://") or not r["locator"]:
            raise ValueError("Missing citation")
    single, tradeoffs = capture(s.read(EXTRA["capture"]))
    a = result["A"]
    a["rounding_sensitivity"] = rounding(a["conventional"])
    a["cycle_51_delta_mg_ml"] = round(
        a["conventional"][s.PAIRS["A"][1]]["51"]["dbc10_mg_ml"]
        - a["conventional"][s.PAIRS["A"][0]]["51"]["dbc10_mg_ml"],
        6,
    )
    a["assay_rt_min"] = None
    a["load_rt_min"] = 4
    a["buffer_vs_feed_adjustment"] = None
    result["single_captures"] = tradeoffs
    result["source_rows_by_table"] = {
        "source_registry": len(raw),
        "supplement": len(extra),
        "single_capture": len(single),
    }
    result["source_rows"] = len(raw) + len(extra) + len(single)
    result["source_rows_are_independent_studies"] = False
    result["L"]["capto_feed_80_retention_pct"] = {
        "qualifier": "greater_than",
        "bound": float(
            s.number(next(r for r in extra if r["evidence_id"] == "S09"), "lower_value")
        ),
    }
    result["stage4_status"] = "draft_no_project_measurements"
    result["release_authorized"] = False
    return result, list(normalized(raw)), single, extra


def forms(directory):
    obs, ledger, registry = [], [], []
    for family in s.PAIRS:
        json_out(directory / f"{family}_spec_draft.json", stage4.draft(family))
        for i in range(1, 4):
            block = f"{family}-P{i:02d}"
            registry.append(
                {
                    **dict.fromkeys(stage4.FIELDS, ""),
                    "family": family,
                    "phase": "pilot",
                    "block_id": block,
                }
            )
            for row in s.template():
                if row["family"] == family:
                    obs.append(
                        {
                            **row,
                            "block_id": block,
                            "assay_conc_mg_ml": "",
                            "breakthrough_ml": "",
                            "void_ml": "",
                        }
                    )
            for row in s.template(cost=True):
                if row["family"] == family:
                    ledger.append({**row, "block_id": block, "feed_lot": "", "cip_protocol": ""})
    for name, rows in (("observations", obs), ("costs", ledger), ("registry", registry)):
        csv_out(directory / f"{name}_blank.csv", rows)
    # No hypothetical measurements, invented identities, costs or approval references.
    csv_out(
        directory / "CH1_identity_hold.csv",
        [
            {
                "branch": "CH1",
                "role": role,
                "sample_id": "",
                "identity_ref": "",
                "analyte_lot": "",
                "raw_ref": "",
                "review_ref": "",
                "status": "not_verified",
            }
            for role in ("reference", "comparison", "blank")
        ],
    )
    return {
        "project_observations": obs[0],
        "project_ledger": ledger[0],
        "project_registry": registry[0],
    }


def build(directory):
    if any(
        (directory / name).exists()
        for name in ("stage3", "stage4", "inventory.json", "ligand_stage34.duckdb")
    ):
        raise FileExistsError("Use a fresh output directory")
    directory.mkdir(parents=True, exist_ok=True)
    for name in ("stage3", "stage4"):
        (directory / name).mkdir(exist_ok=True)
    result, registry, captures, extra = evidence()
    data = {
        "source_registry": registry,
        "single_capture": captures,
        "supplement": extra,
        "decisions": s.read(EXTRA["readiness"]),
    }
    for name, rows in data.items():
        csv_out(directory / "stage3" / f"{name}.csv", rows)
    json_out(directory / "stage3/public_comparison.json", result)
    planning = [stage4.planning(sd) for sd in (3, 5, 8, 10)]
    csv_out(directory / "stage4/conditional_sample_sizes.csv", planning)
    fields = forms(directory / "stage4")
    db = directory / "ligand_stage34.duckdb"
    if db.exists():
        raise FileExistsError("Use a new output directory to protect existing data")
    with duckdb.connect(str(db)) as con:
        for name in (*data, "conditional_sample_sizes"):
            folder = "stage3" if name in data else "stage4"
            path = directory / folder / f"{name}.csv"
            con.execute(
                f"create table {name} as select * from read_csv(?,header=true,"
                f"all_varchar={'true' if name in data else 'false'})",
                [str(path)],
            )
        con.execute("""create view public_capture_metrics as select study, family, material,
                    analyte, load_g_l::double as load_g_l, yield_pct::double as yield_pct,
                    calculated_recovered_g_l::double as recovered_g_l,
                    process_yield_pct::double as process_yield_pct, url from single_capture""")
        con.execute("create table public_calculation(version varchar,summary json)")
        con.execute("insert into public_calculation values (?,?)", [DATE, json.dumps(result)])
        for name, header in fields.items():
            ddl = ", ".join(f'"{k}" varchar' for k in header)
            con.execute(f"create table {name} ({ddl})")
        con.execute(
            "create table project_decision(family varchar, review_ref varchar,"
            " input_sha256 json, result json)"
        )
        con.execute("create table specification(family varchar, status varchar, draft json)")
        con.executemany(
            "insert into specification values (?,?,?)",
            [(f, "draft", json.dumps(stage4.draft(f))) for f in s.PAIRS],
        )
        score_audit.validate_panels(s.read(AUDITS["score_comparison"]))
        for table, source in AUDITS.items():
            con.execute(
                f"create table {table} as select * from read_csv(?,header=true)", [str(source)]
            )
        con.execute("""create view assessment as select family,material_scope,
            project_structure,validated_interface,comparison_focus,
            pilot_blocks,confirmation_blocks,decision,reason
            from objects join endpoint_status using (family)""")
        con.execute("""create view score_check as select panel,scenario,method,
            (correct+0.5*tied)/total as recalculated,half_credit,complete,n
            from score_comparison""")
        if con.execute("select count(*) from assessment where decision='hold'").fetchone()[0] != 4:
            raise ValueError("Incomplete review")
        counts = {
            table: con.execute(f"select count(*) from {table}").fetchone()[0]
            for (table,) in con.execute("show tables").fetchall()
        }
    if any(v for k, v in counts.items() if k.startswith("project_")):
        raise ValueError("Unexpected measurements in evidence snapshot")
    json_out(
        directory / "inventory.json",
        {
            "date": DATE,
            "table_or_view_rows": counts,
            "source_sha256": {
                p.name: stage4.file_hash(p) for p in (s.SOURCE, *EXTRA.values(), *AUDITS.values())
            },
            "confirmation_status": "unlocked / no project readouts",
        },
    )
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT)
    out = parser.parse_args().out
    if (
        (out / "stage3").exists()
        or (out / "stage4").exists()
        or (out / "ligand_stage34.duckdb").exists()
    ):
        parser.error("Use a fresh output directory")
    print(build(out))
