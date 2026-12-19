"""Source-specific retrospective extraction. Preserve conditions, strata and censored values."""

import csv
import hashlib
import json
import re
from statistics import mean
from xml.etree import ElementTree as ET

import openpyxl
import pymupdf
from acquire import OUT, ROOT

RUN = "20261218"
OPEN = OUT / "documents" / RUN / "open"
HEWL = OUT / "special/hewl/1-s2.0-S0006349512002883-mmc1.pdf"
HEWL_HASH = "bb4afa4f0e1149c763253f3ad5e3b390d3585976d379bffaf2f1e9058207b8a4"
HEWL_URL = "https://ars.els-cdn.com/content/image/" + HEWL.name


def write(file, rows):
    rows = list(rows)
    with file.open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def hewl():
    if hashlib.sha256(HEWL.read_bytes()).hexdigest() != HEWL_HASH:
        raise ValueError("SI3 checksum")
    with pymupdf.open(HEWL) as doc:
        p = doc[12]
        text = p.get_text()
        assert "Table SI3" in text and "Kelvin" in text
        # Compare reading order and geometric layout, including WT column and pH.
        labels = re.findall(r"Tm\s+(WT|[A-Z]\d+[A-Z])", text)
        assert labels == ["WT", "D18A", "E35Q", "D48A", "D52A", "D52N", "D66A", "D101A", "D119A"]
        matrix = [[x for x in row if x] for row in p.find_tables().tables[0].extract()][1:]
        nums = re.findall(r"\b\d+\.\d+\b", text)
        assert len(nums) == 130 and matrix == [nums[i : i + 10] for i in range(0, 130, 10)]
        assert [float(r[0]) for r in matrix] == [1.5, 2, 3, 3.5, 4, 5, 6, 7, 8, 9, 10, 10.5, 11]
        for ph, *row in matrix:
            for label, raw in zip(labels, row, strict=True):
                yield dict(
                    pmcid="PMC3318136",
                    doi="10.1016/j.bpj.2012.02.048",
                    pmid="22500764",
                    accession="P00698",
                    material=label,
                    ph=ph,
                    tm_k=raw,
                    tm_c=round(float(raw) - 273.15, 2),
                    method="CD 222 nm",
                    scan_c_min=1,
                    buffer="Britton-Robinson 50 mM",
                    adjustment="KOH or HCl",
                    source_locator=f"SI3 p13 pH {ph} Tm {label}",
                    status="quarantine_legacy_validation_parent",
                )


def tables(pmc):
    doc = ET.parse(next((OPEN / pmc).glob("*.xml")))
    return [
        [[" ".join("".join(c.itertext()).split()) for c in tr] for tr in t.findall(".//tr")]
        for t in doc.findall(".//table-wrap")
    ]


def md():
    pmc = "PMC8691620"
    # Source summaries, not atomic trajectories. Exact treatment and time alignment.
    data = {}
    audit = []
    for num, first, stride, cols in [
        (2, 3, 6, ["total_nm2", "hydrophobic_nm2", "hydrophilic_nm2"]),
        (3, 4, 8, ["coil_n", "sheet_n", "bend_n", "turn_n", "helix_n"]),
    ]:
        f = OPEN / pmc / f"pone.0255866.s00{num}.xlsx"
        book = openpyxl.load_workbook(f, read_only=True, data_only=True)
        rows = list(book.active.values)
        book.close()
        assert len(rows) == first + 501
        paper = tables(pmc)[num - 2]
        for i, offset in enumerate(range(0, len(rows[0]), stride)):
            arm = rows[first - 1][offset]
            assert arm == paper[i + 1][0].removesuffix("a)")
            for j, row in enumerate(rows[first - 1 : first + 499]):
                ns = row[offset + 1]
                assert abs(ns - (100.1 + j * 0.1)) < 1e-6
                result = data.setdefault(
                    (arm, j),
                    dict(
                        pmcid=pmc,
                        arm=arm,
                        pressure_mpa=arm.split("-")[1][:-3] if "-" in arm else "",
                        time_ns=ns,
                        s2_row="",
                        s3_row="",
                        total_nm2="",
                        hydrophobic_nm2="",
                        hydrophilic_nm2="",
                        coil_n="",
                        sheet_n="",
                        bend_n="",
                        turn_n="",
                        helix_n="",
                    ),
                )
                result[f"s{num}_row"] = j + first
                for k, col in enumerate(cols):
                    result[col] = row[offset + 2 + k]
            for k, col in enumerate(cols):
                vals = [data[(arm, j)][col] for j in range(500)]
                valid = [v for v in vals if type(v) in (int, float)]
                avg = mean(valid)
                expected = rows[-2][offset + 2 + k]
                pub = float(paper[i + 1][k + 1].split("±")[0])
                assert abs(avg - expected) < 1e-6
                audit.append(
                    dict(
                        pmcid=pmc,
                        arm=arm,
                        metric=col,
                        n=len(valid),
                        missing=500 - len(valid),
                        calculated=round(avg, 8),
                        sheet_mean=round(expected, 8),
                        published=pub,
                        rounded_match=abs(avg - pub) <= (0.00501 if num == 2 else 0.05001),
                        locator=f"S{num} Sheet1 rows {first}-{first + 499} / Table {num - 1}",
                    )
                )
    assert len(data) == 2500 and len(audit) == 37
    return data.values(), audit


def sec():
    rows = list(csv.DictReader((ROOT.parent / "v6_chemistry/panels.tsv").open(), delimiter="\t"))
    for pmc in ["PMC3984323", "PMC3260267"]:
        tables_in_paper = tables(pmc)
        for row in rows:
            if row["pmcid"] != pmc:
                continue
            if pmc == "PMC3984323":
                code, arm = row["arm"].split(" ", 1)
                n = int(code[1:])
            else:
                n = int(row["source_locator"].split(",")[0].split()[-1])
                arm = row["arm"]
            t = tables_in_paper[n - 1]
            j = t[0].index(arm)
            assert t[0].count(arm) == 1
            raw = next(r[j] for r in t if r[0] == "% Monomer")
            binding = next(r[j] for r in t if r[0] == "% Target Binding")
            function = json.loads(row["function_json"])
            assert len(function) == 1 and binding == function[0]["raw_value"]
            status = (
                "review"
                if row["quality"] != "reported"
                else "treated"
                if row["role"] == "treated"
                else row["role"]
            )
            yield dict(
                pmcid=pmc,
                material=row["material"],
                arm=row["arm"],
                role=row["role"],
                quality=row["quality"],
                sec_monomer_raw_pct=raw,
                sec_relation=">" if ">" in raw else "=",
                sec_monomer_pct=float(raw.replace(">", "")),
                binding_raw_pct=binding,
                binding_pct=function[0]["magnitude"],
                locator=f"Table {n} col {j + 1}, % Monomer / % Target Binding",
                stratum=status,
            )


if __name__ == "__main__":
    (OUT / "cache" / RUN).mkdir(parents=True, exist_ok=True)
    write(ROOT / "hewl_quarantine.csv", hewl())
    write(ROOT / "sec.csv", sec())
    timeseries, checks = md()
    write(OUT / "cache" / RUN / "md.csv", timeseries)
    write(ROOT / "md_check.csv", checks)
