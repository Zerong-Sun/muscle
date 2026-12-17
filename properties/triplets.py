"""Build study-local measurements and explicit within-material contrasts from v0.4."""

import argparse
import csv
import json
import shutil
import xml.etree.ElementTree as ET
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import duckdb

from .database import digest
from .expansion import ROOT, D, K
from .panels import table

N = "10.3389/fmolb.2022.789973"
W = "10.3390/antib14020031"
G = "10.1080/19420862.2022.2122957"
FILES = {
    "DataSheet1.docx": "c502af4962fb6813affe0bc1bbf6b57b2d9ef575ae0609d3c45d78173a144117",
    "fig4.jpg": "9be48bf032af7b7ce4a3f219e3480415c2eee50d2974d6409c9c2512f73867b9",
    "fig6.jpg": "dab5b8f044549e9622bbc888835888da3ff537b0f0226c7895bc34c689f16427",
    "9035890.xml": "ebac07b4fe0551e16eaa05eda4495c9d90a86c3e975b97cc7c2adc51a4bbc541",
    "12015860.xml": "440fe742a9f7ee8c5fe3ebbc7fd7f10c91e3c5c6c31e057265ca54a53f72d612",
}
# Each measurement column has one named endpoint per study.
META = {
    K: (
        "trastuzumab",
        "documented_split",
        "LC N30 Dea1 %",
        "SEC HMW %",
        "SPR HER2 % standard",
        "mmc5.csv run",
    ),
    N: (
        "NISTmAb RM 8671",
        "sample_label",
        "M101 oxidation %",
        "SEC monomer %",
        "SPR F peptide % Bex",
        "Fig 4A/B, Table S7, Fig 6B and Results",
    ),
    W: (
        "mAb1",
        "sample_label",
        "M252 oxidation %",
        "SEC monomer %",
        "SPR FcγRIIa ratio to Ref",
        "Tables 5, 3, 4",
    ),
    G: (
        "trastuzumab",
        "condition",
        "Met255 oxidation %",
        "SEC HMW %",
        "SPR HER2 KD pM",
        "Tables 1, 2",
    ),
    D: (
        "dostarlimab batch 1",
        "batch",
        "HC N311 deamidation %",
        "SEC monomer %",
        "cell bioassay relative %",
        "Tables 13–16",
    ),
}


def nist(root):
    with ZipFile(root / "DataSheet1.docx") as z:
        doc = ET.fromstring(z.read("word/document.xml"))
    rows = doc.findall(".//{*}tbl")[7].findall("{*}tr")
    data = [
        ["".join(a.text or "" for a in c.findall(".//{*}t")) for c in r.findall("{*}tc")]
        for r in rows
    ]
    assert data[0][1:] == ["HMW", "Monomer", "LMW"]
    sec = {r[0]: float(r[2]) for r in data[1:]}
    with (ROOT / "giddens.csv").open() as f:
        for r in csv.DictReader(f):
            env = r["environment"]
            zero = 211 if env == "CPA" else 217
            chem = round(100 * (zero - int(r["met101_y"])) / (zero - 8))
            binding = 100 * (205 - int(r["f_peptide_y"])) / 187
            if r["text_pct"] and abs(float(r["text_pct"]) - binding) > 2:
                raise ValueError("Figure inconsistent with text")
            yield (
                N,
                r["sample"],
                None,
                r["temp_c"] or None,
                r["hours"] or None,
                json.dumps(dict(mode=env, h2o2_pct=float(r["h2o2_pct"]))),
                chem,
                sec.pop(r["sample"]),
                float(r["text_pct"] or round(binding)),
                2,
                0 if r["text_pct"] else 2,
            )
    if sec:
        raise ValueError("Unmatched S7 rows")


def walton(root):
    path = root / "12015860.xml"
    # Never treat fractionated peaks as additional exposures.
    for label in ("Ref", "110% ICH"):
        values = []
        for idx, skip in [(4, 1), (2, 2), (3, 2)]:
            (value,) = [float(r[1]) for r in table(path, idx)[skip:] if r[0] == label]
            values.append(value)
        yield W, label, None, None, None, json.dumps(dict(light=label)), *values, 0, 0


def local(db):
    for arm, ph, temp, h, chem, phys, func in db.execute(
        """
        select arm,ph,temperature_c,duration_h,
        max(magnitude) filter(endpoint='Met255'),max(magnitude) filter(endpoint='HMW'),
        max(magnitude) filter(endpoint='HER2_KD')
        from literature_readouts where doi=? and material='Trastuzumab'
        group by all having count(distinct endpoint)
        filter(endpoint in ('Met255','HMW','HER2_KD') and magnitude is not null)=3""",
        [G],
    ).fetchall():
        yield G, arm, ph, temp, h, json.dumps(dict(arm=arm)), chem, phys, func, 0, 0
    for row in db.execute(
        """
        select group_key,ph,temperature_c,duration_h,context_json,
        max(magnitude) filter(site='HC:N311' and endpoint='deamidation'),
        max(magnitude) filter(endpoint='sec_monomer_area_pct'),
        max(magnitude) filter(endpoint='cell_bioassay_relative_pct')
        from analytical where study_id=? and relation='=' group by all
        having count(*) filter((site='HC:N311' and endpoint='deamidation') or
          endpoint in ('sec_monomer_area_pct','cell_bioassay_relative_pct'))=3""",
        [D],
    ).fetchall():
        yield D, *row, 0, 0


def contrasts(runs):
    for a, b in combinations(runs, 2):

        def inputs(row):
            ctx = json.loads(row[4])
            return [row[1], row[2], ctx["tbhp_pct"], ctx["glucose_m"], ctx["lux"]]

        x, y = inputs(a), inputs(b)
        diffs = [i for i in range(5) if x[i] != y[i]]
        if len(diffs) == 1 and a[3] == b[3]:
            i = diffs[0]
            lo, hi = (a, b) if x[i] < y[i] else (b, a)
            axis = ["ph", "temperature_c", "tbhp_pct", "glucose_m", "lux"][i]
            yield K, lo[0], hi[0], axis, json.loads(a[4])["design"] != json.loads(b[4])["design"]


def extend(db, root, private):
    for name, sha in FILES.items():
        if digest(root / name) != sha:
            raise ValueError(name)
    db.execute("create table triplet_inputs(path varchar,sha256 varchar)")
    db.executemany("insert into triplet_inputs values (?,?)", list(FILES.items()))
    runs = db.execute("""select group_key,ph,temperature_c,duration_h,context_json,
                    lc_n30_pct,hmw_pct,spr_pct from linked_runs
                    order by group_key::int""").fetchall()
    rows = [(K, *r, 0, 0) for r in runs] + list(nist(root)) + list(walton(root))
    pairs = list(contrasts(runs))
    for study, ref, kind in [(N, "NISTmAb Bex", "Bex_reference"), (W, "Ref", "light_reference")]:
        pairs.extend((study, ref, r[1], kind, None) for r in rows if r[0] == study and r[1] != ref)
    pairs.append((N, "NISTmAb Ctrl", "0.3 %Nox32hr", "time_matched", None))
    if private:
        rows.extend(local(db))
        pairs.extend((G, "baseline", a, "baseline", None) for a in ["Cu6", "Cu24", "Fe3"])
        pairs.extend(
            [
                (D, "unstressed", "base_t0", "baseline", None),
                (D, "unstressed", "base_7d", "baseline", None),
                (D, "base_t0", "base_7d", "branch_start", None),
            ]
        )
    db.execute("""create table triplets(
        study_id varchar,sample varchar,ph double,temperature_c double,duration_h double,
        context_json varchar,chemical double not null,physical double not null,
        functional double not null,chemical_read_margin double,functional_read_margin double,
        material varchar,linkage varchar,chemical_endpoint varchar,physical_endpoint varchar,
        functional_endpoint varchar,source_locator varchar,primary key(study_id,sample))""")
    db.executemany(
        "insert into triplets values (" + ",".join(["?"] * 17) + ")",
        [(*r, *META[r[0]]) for r in rows],
    )
    db.execute("""create table triplet_links(study_id varchar, reference_id varchar,
        target_id varchar,comparison varchar,cross_design boolean,
        primary key(study_id,reference_id,target_id),
        foreign key(study_id,reference_id) references triplets(study_id,sample),
        foreign key(study_id,target_id) references triplets(study_id,sample))""")
    db.executemany("insert into triplet_links values (?,?,?,?,?)", pairs)
    db.execute("""create view triplet_changes as select l.*,b.material,b.linkage,
        b.chemical_endpoint,b.physical_endpoint,b.functional_endpoint,
        round(b.chemical-a.chemical,6) chemical_delta,
        round(b.physical-a.physical,6) physical_delta,
        round(b.functional-a.functional,6) functional_delta,
        a.chemical_read_margin+b.chemical_read_margin chemical_read_margin,
        a.functional_read_margin+b.functional_read_margin functional_read_margin
        from triplet_links l join triplets a on l.study_id=a.study_id and l.reference_id=a.sample
        join triplets b on l.study_id=b.study_id and l.target_id=b.sample""")
    if len(rows) != (88 if private else 81) or len(pairs) != (76 if private else 70):
        raise ValueError("Unexpected triplet inventory")


def audit(db, private):
    expected = {K: 64, N: 15, W: 2}
    if private:
        expected.update({D: 3, G: 4})
    counts = dict(db.execute("select study_id,count(*) from triplets group by 1").fetchall())
    if counts != expected:
        raise ValueError("Incorrect study coverage")
    observed = {
        r[0]: r[1:]
        for r in db.execute(
            """select sample,ph,temperature_c,context_json,chemical,physical,functional
        from triplets where study_id=?""",
            [K],
        ).fetchall()
    }
    with (ROOT / "kronsbein.csv").open() as f:
        for r in csv.DictReader(f):
            ph, temp, ctx, *values = observed.pop(r["run"])
            ctx = json.loads(ctx)
            actual = [ph, temp, ctx["tbhp_pct"], ctx["glucose_m"], ctx["lux"], *values]
            keys = [
                "pH",
                "Temperature [°C]",
                "Oxidation [% tBHP]",
                "Glycation [M Glucose]",
                "Light [lux]",
                "LC_CDR1_Dea1_N030 [%]",
                "HMW [%]",
                "SPR_HER2 [%]",
            ]
            if actual != [float(r[k].rstrip("%")) for k in keys]:
                raise ValueError("Run disagrees with mmc5")
    if observed:
        raise ValueError("Unmatched runs")
    if db.execute("""select count(*) from triplets where
      not isfinite(physical) or not isfinite(chemical) or not isfinite(functional)
      or chemical not between 0 and 100 or physical not between 0 and 100""").fetchone()[0]:
        raise ValueError("Invalid triplet values")
    if (
        db.execute("""select count(*) from triplet_changes where comparison='ph'
         and not cross_design""").fetchone()[0]
        != 32
    ):
        raise ValueError("Incorrect within-design pH coverage")
    if db.execute("""select count(*) from triplets t where not exists
        (select 1 from triplet_changes c where t.study_id=c.study_id
        and t.sample in (c.reference_id,c.target_id))""").fetchone()[0]:
        raise ValueError("Unpaired samples")


def build(source, root, out, private=False):
    if out.exists():
        raise FileExistsError(out)
    base = source if private else source / "properties.duckdb"
    if (
        not private
        and digest(base) != "8a94e98ebbb062f8d06aef71345366dfe247138e2b69ca405f61f2180f83e8b6"
    ):
        raise ValueError("Use the reviewed v0.4 Hub snapshot")
    with TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp) / "package"
        dest.mkdir()
        if not private:
            for entry in (source / "SHA256SUMS").read_text().splitlines():
                sha, name = entry.split("  ")
                if digest(source / name) != sha:
                    raise ValueError(name)
                (dest / name).parent.mkdir(exist_ok=True)
                shutil.copyfile(source / name, dest / name)
        else:
            shutil.copyfile(source, dest / "properties.duckdb")
        with duckdb.connect(str(dest / "properties.duckdb")) as db:
            extend(db, root, private)
            audit(db, private)
            for name in ("triplets", "triplet_changes"):
                data = db.table(name).order("1,2,3")
                if private:
                    data.write_csv(str(dest / f"{name}.csv"), header=True)
                else:
                    data.write_parquet(str(dest / "data" / f"{name}.parquet"))
        if not private:
            path = dest / "README.md"
            configs = "".join(
                f"- config_name: {n}\n  data_files:\n  - split: inventory\n"
                f"    path: data/{n}.parquet\n"
                for n in ("triplets", "triplet_changes")
            )
            path.write_text(
                path.read_text().replace(
                    "---\n\n# Muscle Properties · v0.4.0",
                    configs
                    + "---\n\n# Muscle Properties · v0.5.0\n\n"
                    + Path(__file__).with_name("triplet_card.md").read_text(),
                )
            )
        files = sorted(p for p in dest.rglob("*") if p.is_file())
        (dest / "SHA256SUMS").write_text(
            "".join(f"{digest(p)}  {p.relative_to(dest)}\n" for p in files)
        )
        dest.rename(out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("source", type=Path)
    cli.add_argument("root", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--private", action="store_true")
    args = cli.parse_args()
    build(args.source, args.root, args.out, args.private)
