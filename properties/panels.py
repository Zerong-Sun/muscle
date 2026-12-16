"""Local analytical/functional evidence. Keep original assay scales separate."""

import argparse
import csv
import json
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

import duckdb

from .database import digest

D = "10.1080/19420862.2018.1504726"
E = "10.1080/19420862.2024.2341641"


def read_tsv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def table(path, idx):
    doc = ET.parse(path)
    return [
        ["".join(cell.itertext()).strip() for cell in tr]
        for tr in doc.findall(".//table-wrap")[idx].findall(".//tr")
    ]


def load(db, folder, review):
    files = {
        "dicara.xlsx": "a3dea69e18fbb5fcab3debaaba1f20407c4111b62726133633b1b3b581cec5d3",
        "dicara.xml": "3541b4bef164405420cd914285c994e6ef6f78e094254a44f526aad5164e5a0d",
        "evans.xml": "8cab70e20549b5553d3f016cc8cccc2cc95b5c1116490d45b099682a2f6cf6f2",
    }
    for f, expected in files.items():
        if digest(folder / f) != expected:
            raise ValueError(f"Source version changed: {f}")
    db.execute("""create table paired_evidence(study_id varchar, panel varchar,
        linkage varchar,ph double,temperature_c double,duration_h double,
        chemistry_json varchar, function_json varchar,source_locator varchar,
        primary key(study_id,panel))""")

    def add(doi, panel, scope, ph, temp, hours, chem, func, source):
        db.execute(
            "insert into paired_evidence values (?,?,?,?,?,?,?,?,?)",
            [doi, panel, scope, ph, temp, hours, json.dumps(chem), json.dumps(func), source],
        )

    b = review / "bbody-paired-panel"
    arms = read_tsv(b / "sample_arms.tsv")
    readings = read_tsv(b / "assay_readouts.tsv")
    for r in arms:
        sid = r["sample_id"]

        def extract(axis, sid=sid):
            return [
                dict(
                    endpoint=v["endpoint_id"],
                    site=v["site_as_reported"],
                    method=v["assay"],
                    unit=v["reported_unit"],
                    raw=v[sid],
                    denominator=v["comparator_or_denominator"],
                    plus_minus=v.get(sid + "_reported_plus_minus"),
                )
                for v in readings
                if v["axis"] == axis
            ]

        add(
            r["study_doi"],
            sid,
            "sample_arm",
            r["nominal_exposure_ph"] or None,
            r["exposure_temperature_c"] or None,
            r["exposure_duration_h"] or None,
            extract("chemical_integrity"),
            extract("functional_binding"),
            "Tables 1-5; nominal buffer pH before mixing, aliquots unverified",
        )
    caputo = review / "caputo-glucagon/native_conditions.tsv"
    for r in read_tsv(caputo):
        add(
            r["study_doi"],
            r["study_group"],
            "condition_only",
            r["exposure_ph"],
            r["exposure_temperature_c"],
            r["exposure_duration_h"],
            dict(qualitative=r["chemistry_lcms_observation"]),
            dict(
                ec50_fold_rise=[r["bioassay_ec50_fold_rise_min"], r["bioassay_ec50_fold_rise_max"]],
                comparator=r["bioassay_comparator"],
            ),
            r["source_locators"],
        )
    ev = table(folder / "evans.xml", 1)
    # The high-pH column is already present in the legacy evidence table.
    for j, label, ph, temp, hours in [(-3, "heat", None, 40, 4032), (-1, "acid", 4, 30, 12)]:
        add(
            E,
            label,
            "condition_only",
            ph,
            temp,
            hours,
            dict(cdr_pct=ev[2][j], fc1_pct=ev[3][j], fc2_pct=ev[4][j]),
            dict(potency_pct=ev[1][j]),
            "Table 2; last sampling point, duration upper bound",
        )
    first = table(folder / "dicara.xml", 0)
    for r in first:
        if r[0] in ("Control", "Stressed"):
            stress = r[0] == "Stressed"
            add(
                D,
                r[0],
                "sample_arm",
                7.4 if stress else None,
                37 if stress else None,
                336 if stress else None,
                dict(nominal_N28=r[1]),
                dict(spr_nRmax=r[-1 - int(not stress)]),
                "Table 1; nominal deamidation and normalized SPR",
            )
    # Screen and MS confirmation used separately expressed material.
    with ZipFile(folder / "dicara.xlsx") as z:
        strings = ["".join(i.itertext()) for i in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        screen = {}
        for row in sheet.findall(".//{*}row")[4:]:
            cells = [
                strings[int(c.findtext("{*}v"))] if c.get("t") == "s" else c.findtext("{*}v")
                for c in row
            ]
            if cells[3] == "Yes":
                screen[int(cells[0].split("_")[1])] = float(cells[2])
    db.execute("""create table variant_confirmation(study_id varchar,variant_no integer,
        ph double,temperature_c double,duration_h double,
        n28_increase_raw varchar,n30_increase_raw varchar,screen_activity_ratio double,
        linkage varchar, primary key(study_id,variant_no,ph))""")
    for r in table(folder / "dicara.xml", 3)[3:8]:
        key = int(r[0].split("#")[1].split()[0])
        for j, ph, temp in [(3, 5.5, 40), (5, 7.4, 37)]:
            db.execute(
                "insert into variant_confirmation values (?,?,?,?,?,?,?,?,?)",
                [D, key, ph, temp, 336, r[j], r[j + 1], screen[key], "reexpressed_variant_only"],
            )
    for path in [caputo, b / "sample_arms.tsv", b / "assay_readouts.tsv"]:
        files[str(path.relative_to(review))] = digest(path)
    db.execute("create table paired_inputs(filename varchar primary key,sha256 varchar)")
    db.executemany("insert into paired_inputs values (?,?)", list(files.items()))


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("folder", type=Path)
    cli.add_argument("review", type=Path)
    args = cli.parse_args()
    with duckdb.connect(str(args.folder / "muscle.duckdb")) as db:
        db.execute("begin")
        load(db, args.folder, args.review)
        db.execute("commit")
