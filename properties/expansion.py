"""Additional analytical observations. No implicit promotion to the enzyme benchmark."""

import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).with_name("sources")
CC = "https://creativecommons.org/licenses/by/4.0/"
K = "10.1016/j.ijbiomac.2026.152614"
B = "10.3390/pharmaceutics13081263"
N = "10.3390/antib13030074"
M = "10.2142/biophysics.5.1"
D = "WO2021126657A1"
X = "10.1016/j.jpba.2007.11.050"
H = "10.1007/s11095-009-9878-2"
META = {
    K: ("Kronsbein et al.", "trastuzumab", "documented_split", CC),
    B: ("Benet et al.", "exenatide", "condition", CC),
    N: ("Niu et al.", "NISTmAb", "condition", CC),
    M: ("Maeno et al.", "hen lysozyme", "condition", "Table 1 numeric facts only"),
    D: ("Tesaro", "dostarlimab", "batch", "local_only"),
    X: ("Xiao and Bondarenko", "IgG2", "condition", "local_only"),
    H: ("Hawe et al.", "oxytocin", "condition", "local_only"),
}


def numeric(v):
    if v is None or v == "":
        return None
    n = float(v)
    if not math.isfinite(n):
        raise ValueError("Invalid numeric value")
    return n


def load(db, local=None):
    checks = json.loads((ROOT / "checksums.json").read_text())
    files = {}
    rows = []

    def read(path):
        files[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        if path.parent == ROOT and files[path.name] != checks[path.name]:
            raise ValueError("Analytical input checksum mismatch")
        with path.open(encoding="utf-8", newline="") as f:
            return list(csv.DictReader(f, delimiter="," if path.suffix == ".csv" else "\t"))

    def add(
        study,
        group,
        env,
        axis,
        method,
        endpoint,
        raw,
        denom,
        locator,
        unit="percent",
        site=None,
        flag="reported",
        detail=None,
    ):
        if raw is None or raw == "":
            return
        author, material, scope, rights = META[study]
        url = (
            "https://patents.google.com/patent/WO2021126657A1/en"
            if study == D
            else "https://doi.org/" + study
        )
        ph, temp, hours, context = env
        key = [study, str(group), axis, method, endpoint, site]
        oid = hashlib.sha256(json.dumps(key).encode()).hexdigest()
        raw = str(raw)
        relation = "ND" if raw == "ND" else "<" if raw.startswith("<") else "="
        value = None if relation == "ND" else numeric(raw.removeprefix("<").removesuffix("%"))
        rows.append(
            (
                oid,
                study,
                url,
                author,
                rights,
                material,
                str(group),
                scope,
                numeric(ph),
                numeric(temp),
                numeric(hours),
                json.dumps(context, sort_keys=True),
                axis,
                method,
                endpoint,
                site,
                raw,
                relation,
                value,
                unit,
                denom,
                locator,
                flag,
                json.dumps(detail or {}, sort_keys=True),
            )
        )

    for r in read(ROOT / "kronsbein.csv"):
        run, ph, t, ox, glucose, lux, *labels = r.values()
        env = (
            ph,
            t,
            336,
            dict(
                design="moderate" if int(run) <= 32 else "harsh",
                tbhp_pct=numeric(ox),
                glucose_m=numeric(glucose),
                lux=numeric(lux),
            ),
        )
        for field in list(r)[6:]:
            name = field.removesuffix(" [%]")
            if name == "SPR_HER2":
                args = ("functional", "SPR", name, None, "independent unstressed standard")
            elif name in ("LMW", "HMW"):
                args = ("physical", "HP-SEC", name, None, "SEC peak area")
            else:
                chain, region, mod, site = name.split("_")
                args = ("chemical", "LC-MS/MS", mod, f"{chain}:{region}:{site}", "reported PTM %")
            axis, method, endpoint, site, denom = args
            add(
                K,
                run,
                env,
                axis,
                method,
                endpoint,
                r[field],
                denom,
                f"mmc5.csv run {run}, {field}",
                site=site,
            )
    for r in read(ROOT / "benet.tsv"):
        h = 24 * int(r["days_after_t0"])
        env = (r["pH"], r["stress_temp_c"], h, dict(buffer=r["buffer"]))
        add(
            B,
            f"{env[0]}-{h}",
            env,
            "chemical" if r["assay"].startswith("RP") else "physical",
            r["assay"],
            r["endpoint"],
            r["mean"],
            r["denominator_or_signal"],
            r["source_location"],
            unit=r["unit"],
            detail=dict(sem=numeric(r["sem"]), n=int(r["n"])),
        )
    for r in read(ROOT / "niu.tsv"):
        env = (
            r["exposure_ph"],
            r["exposure_temperature_c"],
            r["duration_h"],
            dict(buffer=r["exposure_buffer"]),
        )
        add(
            N,
            r["weeks"],
            env,
            "chemical",
            "peptide map",
            "deamidation",
            r["figure_read_percent"],
            "reported site %",
            "Figure 6 experimental bars",
            site=r["chain"] + ":" + r["site"],
            flag="digitized",
            detail=dict(
                lower=numeric(r["figure_read_lower_percent"]),
                upper=numeric(r["figure_read_upper_percent"]),
            ),
        )
    for r in read(ROOT / "maeno.csv"):
        pm = numeric(r["pm_mpa"])
        estimate = -1000 * numeric(r["delta_g_kj_mol"]) / numeric(r["delta_v"])
        add(
            M,
            r["temperature_c"],
            (2, r["temperature_c"], None, dict(buffer="50 mM maleate")),
            "physical",
            "Trp fluorescence",
            "unfolding_midpoint_pressure",
            pm,
            "transition midpoint",
            "Table 1",
            unit="MPa",
            flag="check_table" if abs(pm - estimate) > 5 else "fitted",
            detail=r,
        )
    if local:
        for r in read(local / "hawe-oxytocin/parent_peak_kinetics.tsv"):
            env = (r["ph"], r["temperature_c"], None, dict(phosphate_mm=50, mg_ml=0.1))
            add(
                H,
                f"{env[0]}-{env[1]}",
                env,
                "chemical",
                "RP-HPLC",
                "parent_peak_kobs",
                r["native_peak_kobs_per_day"],
                "initial parent peak",
                "Table I",
                unit="1/day",
                flag="fitted",
                detail=r,
            )
        for r in read(local / "xiao-bondarenko-dd-acidic/acidic_conditions.tsv"):
            env = (
                r["storage_pH"],
                r["storage_temperature_c"],
                None,
                dict(duration=r["storage_duration_as_reported"]),
            )
            for field, loc in [
                ("estimated_clipped_antibodies_percent", "clip_quantitation_source"),
                ("isoH11_percent", "isoH11_source"),
            ]:
                add(
                    X,
                    r["record_id"],
                    env,
                    "chemical",
                    "peptide/fragment analysis",
                    field,
                    r[field],
                    "author estimate",
                    r[loc],
                    flag="estimated",
                )
        path = local / "dostarlimab-batch1"
        exposures = {}
        for r in read(path / "matched_readouts.tsv"):
            group = r["sample_id"]
            env = (
                r["exposure_pH"],
                r["exposure_C"],
                r["duration_h"],
                dict(batch=1, branch=r["branch"]),
            )
            exposures[group] = env
            for field in list(r)[6:-1]:
                method = field.split("_")[0]
                axis = {"sec": "physical", "cief": "charge"}.get(method, "functional")
                add(
                    D,
                    group,
                    env,
                    axis,
                    method,
                    field,
                    r[field],
                    field,
                    "Tables " + r["source_tables"],
                    unit="M" if field.endswith("_M") else "percent",
                )
        for r in read(path / "peptide_ptms.tsv"):
            for group in ("unstressed", "base_t0", "base_7d"):
                add(
                    D,
                    group,
                    exposures[group],
                    "chemical",
                    "peptide map",
                    r["modification"],
                    r[group + "_pct"],
                    "reported PTM %",
                    r["source"],
                    site=r["chain"] + ":" + r["reported_site"],
                    detail={"resolution": r["site_resolution"]},
                )

    db.execute("create table analytical_version as select '0.2.0' as data_version")
    db.execute("""CREATE TABLE analytical(
        observation_id VARCHAR PRIMARY KEY, study_id VARCHAR, source_url VARCHAR,
        attribution VARCHAR,
        rights_basis VARCHAR,material VARCHAR, group_key VARCHAR, linkage VARCHAR, ph DOUBLE,
        temperature_c DOUBLE, duration_h DOUBLE, context_json VARCHAR, domain VARCHAR,
        method VARCHAR, endpoint VARCHAR, site VARCHAR, raw_value VARCHAR, relation VARCHAR,
        magnitude DOUBLE, unit VARCHAR, denominator VARCHAR, source_locator VARCHAR,
        quality VARCHAR, details_json VARCHAR)""")
    # Bulk insert without exporting intermediate local data.
    import pyarrow as pa

    names = [x[0] for x in db.execute("select * from analytical limit 0").description]
    db.register("incoming", pa.table(dict(zip(names, zip(*rows, strict=True), strict=True))))
    db.execute("insert into analytical select * from incoming")
    db.unregister("incoming")
    if db.execute("""SELECT count(*) FROM evidence e JOIN analytical a
                 ON e.source_id=a.study_id OR e.study_id=a.study_id OR
                    contains(lower(e.source_url),lower(a.study_id))""").fetchone()[0]:
        raise ValueError("Overlapping legacy study, review before importing")
    db.execute("create table analytical_inputs(filename varchar primary key, sha256 varchar)")
    db.executemany("insert into analytical_inputs values (?,?)", list(files.items()))
    db.execute("""create view analytical_groups as
        select study_id, material, group_key, linkage, ph,temperature_c,duration_h,context_json,
        count(*) as readouts, count(*) filter(domain='chemical') chemical_n,
        count(*) filter(domain='physical') physical_n,
        count(*) filter(domain='functional') functional_n
        from analytical group by all""")
    db.execute("""create view linked_runs as
        select group_key,ph,temperature_c,duration_h,context_json,
        max(magnitude) filter(endpoint='SPR_HER2') spr_pct,
        max(magnitude) filter(endpoint='HMW') hmw_pct,
        max(magnitude) filter(endpoint='LMW') lmw_pct,
        max(magnitude) filter(site='LC:CDR1:N030' and endpoint='Dea1') lc_n30_pct
        from analytical where linkage='documented_split' group by all""")
    if (
        db.execute("""select count(*) from linked_runs where spr_pct is not null and
        hmw_pct is not null and lmw_pct is not null and lc_n30_pct is not null""").fetchone()[0]
        != 64
    ):
        raise ValueError("Incomplete joint panel")
