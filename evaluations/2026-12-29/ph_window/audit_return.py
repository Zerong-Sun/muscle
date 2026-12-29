"""Check two post-return tables. Run from repository root with an empty output directory."""

import csv
import hashlib
import io
import json
import sys
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

LOCAL = Path("outputs/properties/v6/documents/20261218/open/PMC12407640")
FIRST = LOCAL / "PMC12407640.1.xml"
HEADERS = LOCAL / "KMAB_A_2553622_SM1024.txt"
FORM = Path("properties/sources/v7_form/ph_sec.csv")
REMOTE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12736099.1/PMC12736099.1.xml"
MIRROR = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12736099/fullTextXML"


def table(xml, ident):
    t = ET.fromstring(xml).find(f".//table-wrap[@id='{ident}']")
    return [["".join(c.itertext()).strip() for c in r] for r in t.findall(".//tr")]


def value(token):
    pair = token.replace(")", "").split(" (")
    return pair[0], pair[1] if len(pair) == 2 else ""


def first():
    data = {r[0]: (i, r) for i, r in enumerate(table(FIRST.read_bytes(), "t0003")[2:], 3)}
    headers = defaultdict(list)
    with HEADERS.open(encoding="utf-8-sig") as f:
        for line in f:
            if line.startswith(">"):
                material, chain = line.strip()[1:].rsplit("_", 1)
                headers[material].append(chain)
    assert set(headers) == set(data) and len(headers) == 15
    assert Counter(tuple(sorted(v)) for v in headers.values()) == {("HC",): 3, ("HC", "LC"): 12}
    local = list(csv.DictReader(io.StringIO(FORM.read_text(encoding="utf-8-sig"))))
    assert len({(r["material"], r["ph"]) for r in local}) == len(local) == 30
    for row in local:
        name = row["material"]
        i, raw = data[name]
        ph = row["ph"]
        k = {"3.5": 2, "11.0": 5}[ph]
        assert row["pre_monomer_pct"] == raw[1]
        assert row["recovery_pct"] == raw[k]
        assert (row["post_monomer_pct"] or "n.a.") == raw[k + 1]
        yield dict(
            study="Siegmund_2025",
            pmcid="PMC12407640",
            table_no=3,
            tr=i,
            material=name,
            chain_headers="|".join(sorted(headers[name])),
            exposure_ph=ph,
            hours=0.5,
            exposure_temp="room_temperature",
            return_ph=5.5,
            post_delay_h="",
            fraction="filtrate",
            reference_id="S:" + name,
            reference_kind="pre_hold",
            recovery_method="A280_pre_post",
            recovery_pct=raw[k],
            recovery_sd="",
            composition="SEC_monomer_pct",
            reference_composition_pct=raw[1],
            post_composition_pct=row["post_monomer_pct"],
            composition_sd="",
            flag="above_100" if float(raw[k]) > 100 else row["quality"],
            licence="CC BY-NC 4.0",
            source="https://pmc.ncbi.nlm.nih.gov/articles/PMC12407640/#t0003",
        )


def second(xml):
    rows = table(xml, "pharmaceuticals-18-01846-t001")
    assert rows[0][1:] == ["PEM", "DENO"] and rows[3][0] == "T0"
    for k, name in [(1, "PEM"), (3, "DENO")]:
        for i, r in enumerate(rows[4:], 5):
            y, ys = value(r[k + 1])
            a, s = value(r[k])
            yield dict(
                study="Hong_2025",
                pmcid="PMC12736099",
                table_no=1,
                tr=i,
                material=name,
                chain_headers="",
                exposure_ph=r[0].split()[-1],
                hours=1,
                exposure_temp="unresolved",
                return_ph=5.5,
                post_delay_h="",
                fraction="supernatant",
                reference_id="H:" + name,
                reference_kind="T0_immediate_neutralization",
                recovery_method="SEC_total_area_corrected_vs_T0",
                recovery_pct=y,
                recovery_sd=ys,
                composition="SEC_aggregate_pct",
                reference_composition_pct=value(rows[3][k])[0],
                post_composition_pct=a,
                composition_sd=s,
                flag="reported",
                licence="CC BY 4.0",
                source="https://pmc.ncbi.nlm.nih.gov/articles/PMC12736099/"
                "#pharmaceuticals-18-01846-t001",
            )


def main(out, xml):
    records = [*first(), *second(xml)]
    pairs = [r for r in records if r["post_composition_pct"]]
    assert len(records) == 40 and len(pairs) == 38
    assert len(set((r["reference_id"], r["exposure_ph"]) for r in records)) == 40
    assert len(set(r["reference_id"] for r in records)) == 17
    out.mkdir(parents=True, exist_ok=True)
    with (out / "return.csv").open("x", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    counts = {}
    for sign in ["acid", "base"]:
        g = [r for r in records if ("acid" if float(r["exposure_ph"]) < 7 else "base") == sign]
        n = sum(bool(r["post_composition_pct"]) for r in g)
        counts[sign] = dict(arms=len(g), paired=n, values=len(g) + n)
    # Illustrative, source-specific decision rules. No interpolation or pooled thresholds.
    demo = {
        name: sorted(
            float(r["exposure_ph"])
            for r in pairs
            if r["material"] == name
            and float(r["recovery_pct"]) >= 90
            and float(r["post_composition_pct"]) <= 5
        )
        for name in ("PEM", "DENO")
    }
    hashes = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in (FIRST, HEADERS, FORM)}
    hashes["PMC12736099"] = hashlib.sha256(xml).hexdigest()
    print(
        json.dumps(
            dict(
                counts=counts,
                flags=Counter(r["flag"] for r in records),
                example_yield_ge90_aggregate_le5=demo,
                sha256=hashes,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    if len(sys.argv) > 2:
        xml = Path(sys.argv[2]).read_bytes()
    else:
        try:
            xml = urllib.request.urlopen(REMOTE, timeout=40).read()
        except OSError:
            xml = urllib.request.urlopen(MIRROR, timeout=40).read()
    main(Path(sys.argv[1]), xml)
