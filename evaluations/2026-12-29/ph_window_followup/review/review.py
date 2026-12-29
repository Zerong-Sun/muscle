"""Recheck published observations. No sequence or figure payloads are exported."""

import argparse
import csv
import hashlib
import json
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import duckdb

HERE = Path(__file__).resolve().parent
OLD = HERE.parent.parent / "ph_window_runs"
BASE = HERE.parents[3]
DB = BASE / "outputs/properties/v10/local/properties.duckdb"


def read(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(path, data):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, list(data[0].keys()), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(cache, out):
    out.mkdir(exist_ok=True, parents=True)
    refs = {r["pmcid"]: r for r in read(HERE / "sources.csv")}
    assert {s["pmcid"] for s in read(OLD / "routed_leads.csv") if s["target"] == "D"} == {
        p for p, r in refs.items() if r["task"] == "D"
    }
    checked = read(HERE / "checked_sources.csv")
    assert len(checked) == len(refs) == 8
    for x in checked:
        if x["local_sha256"]:
            path = cache / ("jci.pdf" if x["pmcid"] == "PMC322738" else x["pmcid"] + ".xml")
            assert sha(path) == x["local_sha256"]
            if path.suffix == ".xml":
                assert x["doi"].lower() == refs[x["pmcid"]]["study"]
                assert x["retracted"] == "False"
    manual = read(HERE / "notes_local.csv")
    with (HERE.parent / "exchange.csv").open() as f:
        header = next(csv.reader(f))
    rows = []

    def add(p, **fields):
        assert set(fields) <= set(header)
        row = dict.fromkeys(header, "")
        row.update(
            record_id=f"D2-{len(rows) + 1:03}",
            study=refs[p]["study"],
            pmcid=p,
            identity="entity",
            parent_group="antibody_Fc",
            quality="exact",
            rights="unknown",
        )
        row.update(fields)
        rows.append(row)

    # Source time origin is dilution, not neutralization.
    xml = ET.parse(cache / "PMC3399096.xml")
    tab = xml.find(".//table-wrap[@id='Tab1']")
    raw = []
    for i, tr in enumerate(tab.findall(".//tr")[1:], 1):
        cells = [" ".join("".join(c.itertext()).split()) for c in tr]
        medium, clock, _ = cells[-3].split()
        values = cells[-2].split(" ± ")
        method, endpoint, unit, denom = [
            ("fSPT", "mean_size", "nm", "detected particles"),
            ("CLSM", "particles_over_5um", "1000/mL", "sample volume"),
            ("FCM", "event_count", "1000 events", "acquisition"),
        ][(i - 1) // 4]
        raw.append(
            dict(
                row=i,
                medium=medium,
                post_dilution_hours=clock,
                method=method,
                temperature_after_dilution_c=37,
                reported=cells[-2],
                unit=unit,
            )
        )
        if cells[-2] == "N/A":
            continue
        assert len(values) == 2
        add(
            "PMC3399096",
            locator=f"Table I r{i + 1} pH-shift",
            material="A488-IgG1",
            arm=medium + "_" + clock + "h_after_dilution",
            stage="returned",
            ph=1,
            return_ph=6,
            method=method,
            endpoint=endpoint,
            unit=unit,
            denominator=denom,
            value=values[0],
            context_id="dilution_" + medium + "_" + method,
            rights="open",
            reason="5 cycles; post-dilution clock only; storage gap unknown",
        )
    assert len(raw) == 12 and len(rows) == 11
    write(out / "post_dilution.csv", raw)
    # Separate the control composition, the recovery reference and secondary summaries.
    for n in manual[:2]:
        for i, (val, (ep, method, unit, denom)) in enumerate(
            zip(
                n["values"].split("|"),
                [
                    ("fragments", "SEC-UV", "%", "SEC peak area"),
                    ("monomer", "SEC-UV", "%", "SEC peak area"),
                    ("oligomers", "SEC-UV", "%", "SEC peak area"),
                    ("recovery", "SEC-UV", "%", "unstressed total UV area"),
                    ("total_aggregation", "SEC-UV", "%", "authors' summary"),
                    ("submicron", "NTA", "particles/mL", "volume"),
                    ("micron", "LO", "particles/mL", "volume"),
                ],
                strict=True,
            )
        ):
            baseline = n["role"] == "baseline"
            add(
                n["source"],
                locator=n["locator"] + " c" + str(i + 2),
                material="unlabelled_IgG1",
                arm="unstressed" if baseline else "three_cycles",
                stage=n["role"],
                ph=6 if baseline else 1,
                return_ph="" if baseline else 6,
                method=method,
                endpoint=ep,
                unit=unit,
                value=val,
                denominator=denom,
                reference_id="D2-" + str(12 + i).zfill(3),
                context_id="unlabelled_" + ep,
                reason="3 cycles; approximate time; no in-stress value",
            )
    for r in read(OLD / "D/extension.csv"):
        p = r["study"]
        if p not in refs:
            continue
        if p == "PMC6816434":
            stage = {"reference": "baseline", "VIA": "during", "VIN": "returned"}[r["stage"]]
            add(
                p,
                locator=r["locator"] + " " + r["arm"] + " " + r["stage"],
                material="IgG4-N1",
                arm=r["arm"],
                stage=stage,
                ph=4.6 if stage == "baseline" else 3.6,
                return_ph=5.5 if stage == "returned" else "",
                hours=1 if r["arm"] == "scale" else "",
                method="SEC",
                endpoint="HMW",
                unit="%",
                value=r["value"],
                denominator=r["denominator"],
                reference_id="D2-026",
                context_id=r["arm"],
                reason="shared PAE; post-clock not resolved",
                old_id="D/extension.csv:" + str(len(rows) - 25 + 32),
            )
        else:
            add(
                p,
                locator=r["locator"] + " " + r["arm"] + " h" + r["hours"] + " " + r["endpoint"],
                material=r["arm"],
                arm=r["arm"],
                stage="other",
                ph=3.5,
                hours=r["hours"],
                method="SEC" if r["endpoint"] == "HMW" else "A280",
                endpoint=r["endpoint"],
                denominator=r["denominator"],
                unit=r["unit"],
                value=r["value"],
                quality="conflict",
                reason="text versus table and construct numbering",
                context_id=r["arm"],
                old_id="D/extension.csv:" + str(len(rows) - 25 + 32),
            )
    assert len(rows) == 52
    for row in rows[25:]:
        src = read(OLD / "D/extension.csv")[int(row["old_id"].split(":")[1]) - 1]
        assert (src["study"], src["arm"], src["value"]) == (row["pmcid"], row["arm"], row["value"])
    assert rows[25]["stage"] == "baseline"
    links = []
    for arm in ("scale", "bench", "bench_alt"):
        a, b = [r for r in rows if r["arm"] == arm]
        assert a["stage"] == "during" and b["stage"] == "returned"
        links.append(
            dict(
                arm=arm,
                baseline=rows[25]["record_id"],
                during=a["record_id"],
                returned=b["record_id"],
                stage_delta_pp=round(float(b["value"]) - float(a["value"]), 2),
                permitted="process comparison only",
                recovery_fraction="",
            )
        )
    write(out / "stages.csv", links)
    conflicts = []
    for i, v in enumerate(manual[2]["values"].split("|"), 1):
        r = next(
            r
            for r in rows
            if r["arm"] == f"pair{i}"
            and r["endpoint"] == "precipitation_loss"
            and r["hours"] == "24"
        )
        conflicts.append(
            dict(
                id=r["record_id"],
                table_pct=r["value"],
                results_pct=v,
                table_minus_text_pp=round(float(r["value"]) - float(v), 1),
                decision="isolate",
            )
        )
    assert all(float(v["table_minus_text_pp"]) != 0 for v in conflicts)
    write(out / "conflicts.csv", conflicts)
    marks = manual[3]["values"].split("|")
    old = [
        r for r in read(OLD / "C/alkaline_readouts.csv") if r["match_status"] == "figure_estimate"
    ]
    qc = []
    for r, m in zip(old, marks, strict=True):
        point = round(10 ** ((693 - float(m)) / 292.5), 1)
        assert float(r["lower_plot"]) <= point <= float(r["upper_plot"])
        qc.append(
            dict(
                old_id=r["readout_id"],
                old_pct=r["value"],
                reread_pct=point,
                y_px=m,
                abs_pp=round(abs(float(r["value"]) - point), 1),
                in_previous_interval=1,
                increment=0,
            )
        )
    assert len(qc) == 7
    write(out / "graph_qc.csv", qc)
    write(out / "observations.csv", rows)
    with duckdb.connect(str(DB), read_only=True) as db:
        groups = db.execute("""
        WITH g AS (SELECT pmid,doi,endpoint,parent_hash,child_hash,method_norm,measure_norm,
        buffer_norm,buffer_conc_raw,ion_raw,ion_conc_raw,exp_temperature,
        count(*) n,count(distinct ph) k,min(ph) low_ph,max(ph) high_ph
        FROM stability WHERE ph>=8 and pmid in ('14635128','7981212')
        GROUP BY ALL HAVING k>=2)
        SELECT pmid,doi,endpoint,count(*) groups_n,sum(n) n,min(low_ph),max(high_ph),
        count(distinct parent_hash),max(k) FROM g GROUP BY ALL ORDER BY 1""").fetchall()
    assert len(groups) == 2 and sum(x[4] for x in groups) == 30
    write(
        out / "thermal.csv",
        [
            dict(
                pmid=m,
                doi=doi,
                endpoint=e,
                groups=g,
                rows=n,
                minimum=lo,
                maximum=hi,
                parents=k,
                max_ph_count=mx,
                use="existing DSC index, no timed hold",
            )
            for m, doi, e, g, n, lo, hi, k, mx in groups
        ],
    )
    audit = dict(
        papers=len(refs),
        counts=Counter(r["pmcid"] for r in rows),
        existing=27,
        new_positions=25,
        process_only=3,
        shared_baseline=1,
        disputed_cells=2,
        isolated=20,
        matched_graph_marks=7,
        strict_three_stage=0,
    )
    (out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--cache", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    a = cli.parse_args()
    run(a.cache, a.out)
