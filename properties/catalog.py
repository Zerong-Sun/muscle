"""Import literature measurements into a separate evidence layer."""

import json
import re
from pathlib import Path

from .database import digest
from .panels import table

SOURCES = json.loads(Path(__file__).with_name("sources").joinpath("v4.json").read_text())
PAPERS = {
    "12472202": "10.3390/ph18091267",
    "11880144": "10.1007/s11095-025-03825-3",
    "9519010": "10.1080/19420862.2022.2122957",
    "6748611": "10.1080/19420862.2019.1618675",
}


def stability(db, root):
    for endpoint in ("tm", "dg", "ddg"):
        paths = [str(root / name) for name in SOURCES if f"mutation_{endpoint}/" in name]
        db.execute(
            f"""create or replace temp table incoming_stability as
            select '{endpoint}' endpoint, sha256(sequence) parent_hash,
            sha256(sequence[:position-1]||mut_residue||sequence[position+1:]) child_hash,
            cluster_id, split, pmid, doi, source_dataset, ph, exp_temperature,
            {endpoint} as reported_value, buffer_norm, buffer_conc_raw, ion_raw,ion_conc_raw,
            method_norm,measure_norm,state,position,wt_residue,mut_residue,
            sequence[position]=wt_residue as matches_reference,
            file_row_number as source_row
            from read_parquet(?,file_row_number=true)
            where source_dataset in ('ProTherm','COZYME')""",
            [paths],
        )
        db.execute(
            """insert into catalog_counts
            select ?,source_dataset,count(*),count(ph),count(exp_temperature),count(sequence)
            from read_parquet(?) group by source_dataset""",
            [endpoint, paths],
        )
        if endpoint == "tm":
            db.execute("create table stability_raw as from incoming_stability")
        else:
            db.execute("insert into stability_raw from incoming_stability")
    db.execute("""create temp view combined_keys as
        select parent_hash,child_hash,pmid,lower(doi) doi,split from stability_raw
        union all select parent_hash,child_hash,pmid,lower(doi),split from thermal""")
    db.execute("""create temp table cross_split as
        select id from (select split,unnest([parent_hash,child_hash,pmid,doi]) id
            from combined_keys) where id is not null group by id having count(distinct split)>1""")
    db.execute("""create table stability as
        select *,case
        when parent_hash is null or not coalesce(matches_reference,false) then 'identity'
        when ph is null or (endpoint!='tm' and exp_temperature is null) then 'conditions'
        when pmid is null and doi is null then 'provenance'
        when parent_hash in (from cross_split) or child_hash in (from cross_split)
          or pmid in (from cross_split) or lower(doi) in (from cross_split) then 'split_conflict'
        else 'context_complete' end as review_status
        from stability_raw""")
    db.execute("drop table stability_raw")
    db.execute("""create view multi_ph as select endpoint,parent_hash,child_hash,pmid,
        method_norm,measure_norm,buffer_norm,exp_temperature,
        count(distinct ph) ph_count,min(ph) ph_min,max(ph) ph_max
        from stability where review_status='context_complete' and pmid is not null
          and method_norm is not null and measure_norm is not null and buffer_norm is not null
        group by all having count(distinct ph)>1""")
    db.execute("""create view catalog_summary as select endpoint,review_status,
        count(*) n,count(distinct parent_hash) parents,count(distinct child_hash) variants,
        count(distinct pmid) publications from stability group by all""")


def panels(db, root, private):
    rows = []

    def add(
        paper,
        material,
        arm,
        ph,
        temp,
        hours,
        domain,
        method,
        endpoint,
        raw,
        unit,
        locator,
        context="",
    ):
        value = str(raw).replace("\xa0", " ").strip()
        if value in ("", "-"):
            return
        fields = value.replace("%", "").split("±")
        mean = None if value == "NB" else float(fields[0])
        spread = float(fields[1]) if len(fields) == 2 else None
        rows.append(
            (
                PAPERS[paper],
                material,
                arm,
                ph,
                temp,
                hours,
                domain,
                method,
                endpoint,
                value,
                mean,
                spread,
                unit,
                locator,
                context,
            )
        )

    # The same controls appear under both stress temperatures. Count them once.
    p = "12472202"
    controls = {}
    for idx in range(1, 5):
        temp = 37 if idx < 3 else 50
        method = "nrCE-SDS" if idx % 2 else "rCE-SDS"
        names = ("LMW", "intact") if idx % 2 else ("impurity", "L+H")
        for row in table(root / f"{p}.xml", idx)[1:]:
            if len(row) == 4:
                material = row[0]
            time = row[-3]
            day = 0 if time == "Control" else int(time.split()[1])
            for name, raw in zip(names, row[-2:], strict=True):
                if not day:
                    key = (material, method, name)
                    if idx >= 3:
                        if controls[key] != raw:
                            raise ValueError("Non-identical control")
                        continue
                    controls[key] = raw
                add(
                    p,
                    material,
                    f"{temp}C-{day}d" if day else "control",
                    None,
                    temp if day else None,
                    day * 24,
                    "physical",
                    method,
                    name,
                    raw,
                    "area_pct",
                    f"Table {idx + 1}",
                    "SD; n=3",
                )
    if private:
        p = "11880144"
        for row in table(root / f"{p}.xml", 0)[3:]:
            if len(row) == 9:
                material = row[0]
            site = row[-8].split("(")[0].strip()
            for ph, days, values, extra in [
                (7.4, [0, 14, 28], row[-7:-4], row[-4]),
                (6.0, [0, 21], row[-3:-1], row[-1]),
            ]:
                points = list(zip(days, values, strict=True))
                points.extend((int(day), v) for v, day in re.findall(r"(\d+)\s*\((\d+) d\)", extra))
                for day, value in points:
                    add(
                        p,
                        material,
                        f"{ph}-{day}",
                        ph,
                        40,
                        24 * day,
                        "chemical",
                        "peptide_mapping",
                        site,
                        value,
                        "deamidation_pct",
                        "Table I",
                        "PBS" if ph == 7.4 else "formulation",
                    )
        for row in table(root / f"{p}.xml", 1)[2:]:
            material = row[0] or material
            for method, kd in [("Biacore", row[2]), ("MSD", row[4])]:
                add(
                    p,
                    material,
                    "7.4-" + row[1],
                    7.4,
                    40,
                    24 * int(row[1]),
                    "functional",
                    method,
                    "KD",
                    kd,
                    "nM",
                    "Table II",
                    "PBS",
                )
        p = "6748611"
        for row in table(root / f"{p}.xml", 1)[2:]:
            add(
                p,
                "BsAb",
                row[0],
                None,
                None,
                None,
                "chemical",
                "peptide_mapping",
                "final_product_Met254",
                row[5],
                "oxidation_pct",
                "Table 2",
            )
            for name, value in zip(("FcRn", "FcRI", "FcRIIa", "FcRIIIa"), row[6:], strict=True):
                add(
                    p,
                    "BsAb",
                    row[0],
                    None,
                    None,
                    None,
                    "functional",
                    "binding",
                    name,
                    value,
                    "pct_of_BsAb1",
                    "Table 2",
                )
        p = "9519010"
        # Only match treatment arms with unambiguous time and reagent agreement.
        for r in table(root / f"{p}.xml", 0)[2:]:
            if r[0] != "trastuzumab":
                continue
            arm = (
                "baseline"
                if r[2] == "T0"
                else ("Cu" if "Cu" in r[1] else "Fe" if "0.05" in r[1] else "Fe_other")
                + r[2].split()[0]
            )
            h = 0 if arm == "baseline" else float(r[2].split()[0])
            for name, raw in zip(("Met255", "Met431", "HMW", "LMW"), r[3:7], strict=True):
                chem = name.startswith("Met")
                add(
                    p,
                    "Trastuzumab",
                    arm,
                    None,
                    37 if h else None,
                    h,
                    "chemical" if chem else "physical",
                    "peptide_mapping" if chem else "SEC",
                    name,
                    raw,
                    "oxidation_pct" if chem else "area_pct",
                    "Table 1",
                    r[1],
                )
        for r in table(root / f"{p}.xml", 1)[2:]:
            if "control" in r[0]:
                h, arm = 0, "baseline"
            else:
                time = re.search(r"([\d.]+)\s*hr", r[0])[1]
                h, arm = float(time), ("Cu" if "Cu" in r[0] else "Fe") + time
            for name, index, unit in [("FcRn", 3, "uM"), ("FcRIIIa", 6, "uM"), ("HER2", 9, "pM")]:
                add(
                    p,
                    "Trastuzumab",
                    arm,
                    None,
                    37 if h else None,
                    h,
                    "functional",
                    "SPR",
                    name + "_KD",
                    r[index],
                    unit,
                    "Table 2",
                    r[0],
                )
    db.execute("""create table literature_readouts(
        doi varchar, material varchar, arm varchar, ph double,
        temperature_c double,duration_h double,
        domain varchar, method varchar, endpoint varchar, raw_value varchar, magnitude double,
        spread double, unit varchar, locator varchar, context varchar,
        primary key(doi,material,arm,method,endpoint))""")
    db.executemany("insert into literature_readouts values (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", rows)
    db.execute("""create view literature_panels as select doi,material,arm,ph,temperature_c,
        duration_h,count(magnitude) filter(domain='chemical') chemical_n,
        count(magnitude) filter(domain='functional') functional_n,
        count(magnitude) filter(domain='physical') physical_n
        from literature_readouts group by all""")
    db.execute("""create view paired_conditions as from literature_panels
        where chemical_n>0 and functional_n>0""")


def extend(db, root, private=False):
    paths = {
        k: v for k, v in SOURCES.items() if private or k.endswith(".parquet") or k == "12472202.xml"
    }
    for name, expected in paths.items():
        if digest(root / name) != expected:
            raise ValueError(f"Source changed: {name}")
    db.execute("create table catalog_inputs(path varchar primary key,sha256 varchar)")
    db.executemany("insert into catalog_inputs values (?,?)", list(paths.items()))
    db.execute("""create table catalog_counts(endpoint varchar,source_dataset varchar,
               n bigint,ph_n bigint,temperature_n bigint,sequence_n bigint)""")
    stability(db, root)
    panels(db, root, private)
    db.execute("""create view combined_stability_keys as
        select endpoint,parent_hash,child_hash,ph,pmid,split from stability
        where review_status='context_complete'
        union all
        select 'dtm',parent_hash,child_hash,ph,pmid,split from thermal where status='eligible'""")
    db.execute("""create view parent_inventory as select parent_hash,
        count(distinct child_hash) variants,count(distinct endpoint) endpoints,
        count(distinct pmid) publications,count(distinct ph) ph_levels,
        count(distinct split) split_count from combined_stability_keys group by 1""")
    db.execute("""create view endpoint_overlap as
        select parent_hash,child_hash,ph,pmid,count(distinct endpoint) endpoints
        from combined_stability_keys where pmid is not null
        group by all having count(distinct endpoint)>1""")
    db.execute("create table catalog_version as select '0.4.0' as version")
    checks = [
        ("stability", 18538),
        ("multi_ph", 522),
        ("parent_inventory", 352),
        ("literature_readouts", 232 if private else 84),
        ("paired_conditions", 25 if private else 0),
    ]
    for name, n in checks:
        if db.execute(f"select count(*) from {name}").fetchone()[0] != n:
            raise ValueError(f"Unexpected {name} count")
    if db.execute("""select count(*) from literature_readouts a join evidence b
                   on contains(lower(b.source_url),lower(a.doi))""").fetchone()[0]:
        raise ValueError("Literature overlaps legacy evidence")


def local_copy(source, root, output):
    import shutil
    from tempfile import TemporaryDirectory

    import duckdb

    if output.exists():
        raise FileExistsError(output)
    with TemporaryDirectory(dir=output.parent) as tmp:
        path = Path(tmp) / "catalog.duckdb"
        shutil.copyfile(source, path)
        with duckdb.connect(str(path)) as db:
            extend(db, root, private=True)
        path.replace(output)


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser()
    cli.add_argument("source", type=Path)
    cli.add_argument("root", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    local_copy(args.source, args.root, args.output)
