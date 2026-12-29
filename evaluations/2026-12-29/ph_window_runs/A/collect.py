"""Read the 29 Dec 2026 panel selection without writing to a snapshot or source database."""

import csv
import hashlib
import json
import math
import re
import sqlite3
from contextlib import closing
from pathlib import Path

import duckdb

ROOT = Path("evaluations/2026-12-29")
SNAP = ROOT / "ph_window"
OUT = ROOT / "ph_window_runs/A"
STORE = Path("outputs/alkali-mac-training")
SQLITE = STORE / "ephod-training/data/training.sqlite"
V10 = Path("outputs/properties/v10/local/properties.duckdb")
SUP = STORE / "optimization-v2/source-review"
YAN = SUP / "yan-igg1-ph85-sites/alkaline_deamidation_time_series.tsv"
OKUDA = SUP / "okuda-fcgriia-p12/soluble_protein.tsv"
BB = SUP / "bbody-paired-panel"
CELIK = SUP / "soliris-eculizumab-celik-2025/matched_readouts.tsv"
KRON = SUP / "kronsbein-trastuzumab"
DOST = SUP / "dostarlimab-batch1"
KY = "10.1080/19420862.2018.1478646"
KK = "10.1016/j.ijbiomac.2026.152614"
KO = "10.1093/jb/mvag023"
KD = "WO2021126657A1"
SP = {"insulin", "serum_albumin", "ovalbumin", "therapeutic_IgG", "monellin", "GFP", "yeast_ZEO1"}
CORE = (
    "record_id study material parent_id arm ph temperature_c hours stage post_delay_h "
    "reference_id endpoint method denominator value unit source_locator eligibility"
).split()


def txt(x):
    return "" if x is None else str(x)


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (ValueError, TypeError):
        return None


def js(x):
    return json.dumps(x, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def ident(prefix, *fields):
    key = js([txt(s) for s in fields])
    return prefix + "-" + hashlib.sha256(key.encode()).hexdigest()[:24]


def read(path, encoding="utf-8-sig"):
    with path.open(encoding=encoding, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t" if path.suffix == ".tsv" else ","))


def sql(db, statement):
    cur = db.execute(statement)
    columns = [c[0] for c in cur.description]
    assert len(columns) == len(set(columns))
    for row in cur.fetchall():
        yield dict(zip(columns, row, strict=True))


def base(
    src,
    key,
    study,
    material,
    arm,
    ph,
    t,
    h,
    domain,
    endpoint,
    method,
    value,
    unit,
    denominator,
    locator,
    **extras,
):
    r = dict(
        source_table=src,
        source_row_key=js(key),
        study=study,
        material=txt(material),
        arm=txt(arm),
        ph=num(ph),
        temperature_c=num(t),
        hours=num(h),
        ph_raw=ph,
        temperature_raw=t,
        hours_raw=h,
        domain=domain,
        endpoint=endpoint,
        method=method,
        value=num(value),
        raw_value=txt(value),
        unit=unit,
        denominator=denominator,
        source_locator=locator,
        source_path=str(V10),
        material_label=txt(material),
        family="therapeutic_IgG",
        matrix="antibody_panel",
        role="treated",
        linkage="unresolved",
        stage="post_exposure_unspecified",
        identity="study_label",
        stage_source="source_panel_only",
        quality="reported",
        relation="=",
        rights="review_pending",
        parent_id="",
        batch="",
        reference_id="",
        parent_status="unverified",
        site="",
        context_json="{}",
        return_ph="",
        post_delay_h="",
        uncertainty="",
        uncertainty_type="",
        source_url="https://doi.org/" + study if study.startswith("10.") else "",
    )
    r.update(extras)
    if r["parent_id"] and r["parent_status"] == "unverified":
        r["parent_status"] = "source_parent"
    r["record_id"] = ident("rec", r["source_path"], src, r["source_row_key"])
    r["group_id"] = ident(
        "grp", *(r[k] for k in ("study", "material", "arm", "ph", "temperature_c", "hours"))
    )
    if r["role"] == "reference":
        r["stage"] = "reference"
    return r


def frozen():
    with closing(sqlite3.connect(SQLITE.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        rows = sql(
            db,
            """select f.*,a.component,a.subendpoint,a.measurement_state,
            a.recovery_protocol_json,c.construct_name from frozen_observations f
            join evidence_views a using(observation_id)
            join frozen_constructs c on f.construct_id=c.construct_id""",
        )
        for x in rows:
            study = x["study_id"]
            key = x["observation_id"]
            fam = x["family_id"]
            pc = x["component"] in ("P", "C")
            if fam not in SP or not (pc or x["component"] == "F"):
                yield dict(
                    study=study,
                    source_table="frozen_observations",
                    source_row_key=js(key),
                    source_locator=x["source_locator"],
                    source_path=str(SQLITE),
                    exclude="out_of_scope_family" if pc else "outside_PC",
                )
                continue
            label = x["construct_name"]
            sites = json.loads(x["site_measurements_json"] or "[]")
            site = " | ".join(
                txt(s.get("reported_site") or s.get("reported_position")) for s in sites
            )
            protocol = json.loads(x["readout_protocol_json"] or "{}")
            rec = json.loads(x["exposure_metadata_json"] or "{}")
            measurement = json.loads(x["measurement_json"] or "{}")
            parent = x["parent_id"] or ""
            group = x["construct_id"]
            ref = ""
            stage = x["measurement_state"]
            role = "reference" if rec.get("control") else "treated"
            stage_source = "evidence_views.measurement_state"
            if study == KY:
                ref = ident("ref", study, group, "untreated")
                stage, stage_source = "post_dialysis", "readout_protocol_json.assay"
            elif study == "FDA-BLA-761072":
                ref = ident("ref", study, x["batch_id"], "T0")
            elif (
                x["pre"] is not None or x["denominator"] == "stressed_minus_unstressed_modification"
            ):
                ref = ident("ref", study, group, "source_paired")
            r = base(
                "frozen_observations",
                key,
                study,
                group,
                x["exposure_id"],
                x["exposure_ph"],
                x["exposure_temperature_c"],
                x["exposure_duration_h"],
                {"P": "physical", "C": "chemical"}.get(x["component"], "functional"),
                x["task_id"],
                protocol.get("assay") or protocol.get("method", ""),
                x["value"],
                x["unit"],
                x["denominator"],
                x["source_locator"],
                source_path=str(SQLITE),
                material_label=label,
                family=fam,
                matrix="lysate" if fam == "yeast_ZEO1" else "protein_panel",
                site=site,
                subendpoint=x["subendpoint"],
                source_domain=x["domain"],
                identity=x["sequence_status"],
                parent_id=parent,
                batch=x["batch_id"],
                stage=stage,
                reference_id=ref,
                role=role,
                stage_source=stage_source,
                linkage="study_arm",
                pre=x["pre"],
                post=x["post"],
                return_ph=protocol.get("retest_ph", ""),
                quality=x["label_kind"],
                source_url=x["source_url"],
                relation={"point": "=", "interval": "interval", "left_censored": "<"}.get(
                    x["label_kind"], x["label_kind"]
                ),
                lower=x["lower"],
                upper=x["upper"],
                source_local_id=x["local_id"],
                source_input=x["input_path"],
                rights=x["redistribution"],
                rights_note=x["rights_basis"],
                context_json=js(rec),
                measurement_json=js(measurement),
                readout_protocol=js({k: v for k, v in protocol.items() if k != "reported_peptide"}),
                recovery_metadata=x["protocol_steps_json"],
                site_metadata=js(
                    [
                        {
                            k: v
                            for k, v in z.items()
                            if k
                            in (
                                "region",
                                "chain_role",
                                "position_numbering",
                                "scope",
                                "assignment_ambiguous",
                            )
                        }
                        for z in sites
                    ]
                ),
                post_delay_h=protocol.get("storage_after_neutralization_h", ""),
                uncertainty=measurement.get("post_sd", ""),
                uncertainty_type="post_sd" if "post_sd" in measurement else "",
            )
            if x["task_id"].startswith("igg_ice_"):
                r["exclude"] = "charge_proxy"
            yield r


def analytical(db):
    for x in sql(
        db, """select * from analytical where material in ('trastuzumab','dostarlimab')"""
    ):
        study = x["study_id"]
        arm = x["group_key"]
        context = json.loads(x["context_json"])
        parent = x["material"]
        role = "reference" if x["duration_h"] == 0 else "treated"
        ref = ""
        extras = {}
        if study == KK:
            extras = dict(
                stage="post_buffer_exchange",
                return_ph=5.5,
                stage_source="kronsbein-trastuzumab/README.md",
                source_input=str(KRON / "source_supplement5.csv"),
            )
        elif study == KD:
            if context["branch"] in ("base", "acid"):
                ref = ident("ref", study, context["batch"], context["branch"] + "_t0")
            extras = dict(
                source_input=str(
                    DOST
                    / ("peptide_ptms.tsv" if x["domain"] == "chemical" else "matched_readouts.tsv")
                )
            )
        yield base(
            "analytical",
            x["observation_id"],
            study,
            parent,
            arm,
            x["ph"],
            x["temperature_c"],
            x["duration_h"],
            x["domain"],
            x["endpoint"],
            x["method"],
            x["magnitude"],
            x["unit"],
            x["denominator"],
            x["source_locator"],
            site=x["site"],
            role=role,
            batch=context.get("batch", ""),
            identity="named_product",
            parent_id=parent,
            parent_status="product_name_only",
            reference_id=ref,
            raw_value=x["raw_value"],
            relation=x["relation"],
            quality=x["quality"],
            rights=x["rights_basis"],
            source_url=x["source_url"],
            context_json=x["context_json"],
            linkage=x["linkage"],
            measurement_json=x["details_json"],
            **extras,
        )


def literature(db):
    for x in sql(
        db, """select * from literature_readouts where doi='10.1007/s11095-025-03825-3'"""
    ):
        chem = x["domain"] == "chemical"
        name = x["material"]
        key = [x[k] for k in ["doi", "material", "arm", "domain", "method", "endpoint", "locator"]]
        yield base(
            "literature_readouts",
            key,
            x["doi"],
            name,
            x["arm"],
            x["ph"],
            x["temperature_c"],
            x["duration_h"],
            x["domain"],
            x["endpoint"],
            x["method"],
            x["magnitude"],
            x["unit"],
            "reported Asn deamidation at peptide site" if chem else "",
            x["locator"],
            site=x["endpoint"] if chem else "",
            raw_value=x["raw_value"],
            uncertainty=x["spread"],
            uncertainty_type="reported_spread" if x["spread"] is not None else "",
            rights="CC BY-NC-ND",
            identity="named_product",
            parent_id=name.lower(),
            parent_status="product_name_only",
            context_json=js({"matrix": x["context"]}),
            reference_id=ident("ref", x["doi"], name, x["ph"], "day0"),
            role="reference" if x["duration_h"] == 0 else "treated",
            source_input="outputs/properties/v4/11880144.xml",
            pmcid="PMC11880144",
        )
    for x in sql(db, "select * from variant_confirmation"):
        for site in ("n28", "n30"):
            col = site + "_increase_raw"
            key = [x["study_id"], x["variant_no"], x["ph"], col]
            yield base(
                "variant_confirmation",
                key,
                x["study_id"],
                x["variant_no"],
                x["variant_no"],
                x["ph"],
                x["temperature_c"],
                x["duration_h"],
                "chemical",
                "deamidation_increase",
                "LC-MS",
                x[col],
                "percentage_points",
                "modified / (modified + native) peptide area, stress minus control",
                f"Table 4, variant #{x['variant_no']}, pH {x['ph']}, {site.upper()}",
                site=site.upper(),
                linkage=x["linkage"],
                rights="CC BY-NC-ND",
                source_input="outputs/properties/v3/dicara.xml",
                pmcid="PMC6204805",
                reference_id=ident(
                    "ref", x["study_id"], x["variant_no"], x["ph"], "source_control"
                ),
            )


def public_tables(db):
    cat = {r["pmcid"]: r for r in sql(db, "select pmcid,doi,license_code,url from v10_catalog")}
    for source, query in [
        (
            "v6_chem_readouts",
            """select r.*,a.study_id,a.ph,a.temperature_c,a.duration_h,a.linkage,
          a.quality,a.role,a.match_note from v6_chem_readouts r join v6_chemistry a
          using(pmcid,material,arm) where pmcid='PMC3260267'""",
        ),
        ("v6_three_readouts", "select * from v6_three_readouts where pmcid='PMC3260267'"),
        (
            "v7_chem_readouts",
            """select r.*,a.doi,a.material,a.arm,a.ph,a.temperature_c,a.duration_h,
             a.quality,a.linkage,a.role,a.condition from v7_chem_readouts r join v7_chem_arms a
             using(pmcid,arm_id) where pmcid='PMC11225922'""",
        ),
        ("v7_form_readouts", "select * from v7_form_readouts where pmcid='PMC8811765'"),
        ("v8_form_monomer", "select * from v8_form_monomer where pmcid='PMC11343937'"),
    ]:
        for x in sql(db, query):
            pmc = x["pmcid"]
            paper = cat[pmc]
            study = paper["doi"]
            material = x["material"]
            arm = x["arm"]
            h = x.get("hour", x.get("duration_h"))
            t = x.get("temperature_c_or_RT", x.get("temperature_c"))
            role = x.get(
                "role", "reference" if arm == "negative control" or num(h) == 0 else "treated"
            )
            domain = x.get("domain", x.get("channel", "physical"))
            method = x.get("method", "SEC")
            endpoint = x.get("endpoint", "monomer")
            site = x.get("site", "")
            denominator = x.get("denominator", "SEC monomer percentage")
            value = x.get("magnitude", x.get("value", x.get("sec_monomer_pct")))
            raw = x.get("raw_value", x.get("sec_monomer_raw_pct", value))
            loc = x.get("locator", x.get("sec_locator"))
            ctx = {}
            if pmc == "PMC3260267":
                ctx["formulation_note"] = x["match_note"]
                ref = ident("ref", study, material, "RM/80°C")
            elif pmc == "PMC11225922":
                ctx["condition"] = x["condition"]
                ref = ident("ref", study, material, x["ph"], "Initial")
            elif pmc == "PMC8811765":
                ctx["treatment"] = arm
                ref = ident("ref", study, material, "negative control")
                if domain == "chemical":
                    # Endpoint codes already contain the residue annotation as published.
                    site = endpoint
            else:
                ctx = {k: x[k] for k in ("buffer", "added_salt", "protein_mg_ml")}
                ref = ident("ref", study, material, arm, "t0")
                method = "SEC-MALS (UV A280)"
                denominator = "relative SEC peak area (A280)"
            key = [
                pmc,
                material,
                arm,
                h,
                domain,
                method,
                endpoint,
                site,
                x.get("position_in_arm"),
                loc,
            ]
            err = re.search(r"±\s*([0-9.]+)", txt(raw))
            yield base(
                source,
                key,
                study,
                material,
                arm,
                x["ph"],
                t,
                h,
                domain,
                endpoint,
                method,
                value,
                x.get("unit", "%"),
                denominator,
                loc,
                site=site,
                role=role,
                uncertainty=err[1] if err else "",
                uncertainty_type="reported_plus_minus" if err else "",
                reference_id=ref,
                raw_value=raw,
                quality=x["quality"],
                relation=x.get("relation", x.get("sec_relation", "=")),
                linkage=x.get("linkage", "study_arm"),
                rights=paper["license_code"],
                context_json=js(ctx),
                source_url=paper["url"],
                pmcid=pmc,
            )


def local_tables():
    for i, x in enumerate(read(OKUDA), 2):
        raw_h = x["exposure_duration_min"]
        h = num(raw_h) / 60
        yield base(
            "soluble_protein",
            i,
            KO,
            x["construct"],
            "soluble",
            x["exposure_ph"],
            x["exposure_temperature_c"],
            h,
            "physical",
            "soluble_protein_concentration",
            "UV A280 (NanoDrop One)",
            x["measured_soluble_mg_ml"],
            "mg/mL",
            "mL of filtrate",
            x["source_locator"],
            family="Fc_gamma_RIIIa",
            matrix="soluble_fraction",
            reference_id=ident("ref", KO, x["construct"], x["exposure_ph"], "t0"),
            role="reference" if not h else "treated",
            stage="post_filtration",
            stage_source="PMC13112020 soluble protein measurement; Supplementary Table 3",
            uncertainty=x["reported_plus_minus"],
            uncertainty_type="reported_plus_minus",
            hours_raw=raw_h + " min",
            source_path=str(OKUDA),
            linkage="study_arm",
            context_json=js({"starting_target_mg_ml": x["starting_target_mg_ml"]}),
            identity="named_construct",
            parent_id="Fc_gamma_RIIIa_PT",
            parent_status="study_parent_only",
            pmcid="PMC13112020",
        )
    for a in read(BB / "sample_arms.tsv"):
        arm = a["sample_id"]
        study = a["study_doi"]
        for i, x in enumerate(read(BB / "assay_readouts.tsv"), 2):
            domain = x["axis"].split("_")[0] if x["axis"] != "molecular_charge" else "charge"
            err = x.get(arm + "_reported_plus_minus", "")
            yield base(
                "bbody",
                [i, arm],
                study,
                "B-Body",
                arm,
                a["nominal_exposure_ph"],
                a["exposure_temperature_c"],
                a["exposure_duration_h"],
                domain,
                x["endpoint_id"],
                x["assay"],
                x[arm],
                x["reported_unit"],
                x["comparator_or_denominator"],
                x["source_locator"],
                source_path=str(BB / "assay_readouts.tsv"),
                source_input=str(BB / "sample_arms.tsv"),
                reference_id=ident("ref", study, "FD-1"),
                raw_value=x[arm],
                site=x["site_as_reported"],
                role="reference" if a["role"] == "unstressed_control" else "treated",
                stage="post_buffer_exchange",
                stage_source="sample_arms.tsv",
                return_ph=a["post_exposure_exchange_ph"],
                uncertainty=err,
                uncertainty_type="reported_plus_minus" if err else "",
                linkage="study_arm",
                context_json=js(
                    {
                        "buffer_before_mix": a["stress_buffer_as_prepared"],
                        "ph_basis": "nominal",
                        "exchange_buffer": a["post_exposure_exchange_buffer"],
                        "exposure_label": a["exposure_label"],
                    }
                ),
            )


def rejection(r):
    reasons = []
    if r.get("exclude"):
        reasons.append(r["exclude"])
    if r["domain"] not in ("chemical", "physical"):
        reasons.append("functional_or_proxy")
    if r["quality"] not in ("reported", "point"):
        reasons.append(r["quality"])
    if r["relation"] != "=":
        reasons.append("not_equal")
    if r["role"] == "reference":
        reasons.append("reference")
    for k in ("ph", "temperature_c", "hours", "value"):
        if r[k] is None:
            reasons.append("missing_numeric_" + k)
    if r["hours"] is not None and r["hours"] <= 0:
        reasons.append("nonpositive_time")
    return reasons


def collect():
    yield from frozen()
    with closing(duckdb.connect(str(V10), read_only=True)) as db:
        yield from analytical(db)
        yield from literature(db)
        yield from public_tables(db)
    yield from local_tables()
