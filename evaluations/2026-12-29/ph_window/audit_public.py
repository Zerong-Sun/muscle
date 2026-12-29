"""Aggregate counts for published pH studies. Python 3.11+, curl. No extra packages.

Reads public tables in memory. Writes only the audit summary to standard output.
No individual sequence, accession list, or residue-level data are exported.
"""

import csv
import hashlib
import io
import json
import math
import re
import subprocess
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

UNI = "https://rest.uniprot.org/uniprotkb/stream?format=tsv&query=proteome%3AUP000000625+AND+reviewed%3Atrue"
KUNI = "https://rest.uniprot.org/uniprotkb/stream?format=tsv&query=accession%3AP24821+AND+reviewed%3Atrue"
GO = "+AND+%28go%3A0005198+OR+go%3A0005215+OR+go%3A0140110+OR+go%3A0098772%29&fields=accession"
CAT = "+AND+go%3A0003824&fields=accession"
FIELDS = "&fields=accession,ec,cc_catalytic_activity,go_f,keyword"
AWS = "https://pmc-oa-opendata.s3.amazonaws.com/"
URLS = {
    "supplement": AWS + "PMC13339084.1/kuag016_supplemental_files.zip",
    "uniprot": UNI + FIELDS,
    "catalytic": UNI + CAT,
    "support": UNI + GO,
    "k_uniprot": KUNI + FIELDS,
    "k_catalytic": KUNI + CAT,
    "k_support": KUNI + GO,
    "aggregates": "https://huggingface.co/datasets/cmartell/pH4_Aggregation/"
    "resolve/5ab3cb5dc7c1cfe4524f94351b64f7cb2fa5a2f8/dataset_pH4.csv",
    "kpro": "https://folding.biofold.org/k-pro/data/k-pro-db.tsv",
    "structural_domain": AWS + "PMC2291451.1/PMC2291451.1.xml",
}


def read(name):
    args = [
        "curl",
        "--fail",
        "--silent",
        "--show-error",
        "--location",
        "--retry",
        "2",
        "--max-time",
        "90",
    ]
    data = subprocess.check_output([*args, "--dump-header", "-", URLS[name]])
    while data.startswith(b"HTTP/"):
        headers, data = data.split(b"\r\n\r\n", 1)
    m = re.search(rb"(?im)^x-uniprot-release: ([^\r\n]+)", headers)
    info = {"source": URLS[name], "sha256": hashlib.sha256(data).hexdigest()}
    if m:
        info["release"] = m.group(1).decode()
    return name, data, info


def records(data, sep="\t"):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig")), delimiter=sep))


def table(z, name, sheet, key):
    """Read the second sheet of the two original, shared-string Excel files."""
    path = next(n for n in z.namelist() if name in n)
    book = zipfile.ZipFile(io.BytesIO(z.read(path)))
    sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
    assert sheets[1].get("name") == sheet
    strings = ["".join(e.itertext()) for e in ET.fromstring(book.read("xl/sharedStrings.xml"))]
    rows = ET.fromstring(book.read("xl/worksheets/sheet2.xml")).findall(".//{*}row")
    headers = {}
    result = {}
    for i, row in enumerate(rows):
        rec = {}
        for cell in row.findall("{*}c"):
            v = cell.findtext("{*}v")
            if v in (None, ""):
                continue
            value = strings[int(v)] if cell.get("t") == "s" else float(v)
            col = re.match("[A-Z]+", cell.get("r")).group()
            if i == 0:
                headers[col] = value
            else:
                rec[headers[col]] = value
        if i and rec:
            assert rec[key] not in result
            result[rec[key]] = rec
    return result


def finite(x):
    return isinstance(x, (float, int)) and math.isfinite(x)


def annotation_sets(data, prefix=""):
    uniprot = records(data[prefix + "uniprot"])
    known = {r["Entry"] for r in uniprot}
    catalytic = {r["Entry"] for r in uniprot if r["EC number"] or r["Catalytic activity"]}
    catalytic.update(r["Entry"] for r in records(data[prefix + "catalytic"]))
    support = {r["Entry"] for r in records(data[prefix + "support"])}
    return known, catalytic, support


def lysate(data):
    z = zipfile.ZipFile(io.BytesIO(data["supplement"]))
    raw = table(z, " S3 ", "Proteins", "Accession")
    ratio = table(z, " S4 ", "pH50 and confidence intervals", "Uniprot ID")
    assert set(ratio) <= set(raw)
    known, catalytic, support = annotation_sets(data)
    columns = ["pH " + h for h in ("2.5", "2.8", "3.5", "3.8", "4.3", "5.2", "5.4", "5.8", "6.0")]

    def count(ids, cols):
        n = Counter()
        models = Counter()
        condition = Counter()
        for accession in sorted(set(ratio) & ids):
            r = ratio[accession]
            n["ids"] += 1
            n["nonreference_values"] += sum(finite(r.get(col)) for col in cols)
            n["numeric_ph50"] += finite(r.get("pH50"))
            n["one_sided_ph50"] += r["model"].startswith("pH50 <")
            a = raw[accession]
            if (
                not finite(a.get("Abundances (Grouped): pH 6.8"))
                or a["Abundances (Grouped): pH 6.8"] <= 0
            ):
                continue
            use = [
                col
                for col in cols
                if finite(r.get(col))
                and finite(a.get("Abundances (Grouped): " + col))
                and a["Abundances (Grouped): " + col] > 0
            ]
            if not use:
                continue
            condition.update(use)
            n["same_reference_ids"] += 1
            n["same_reference_nonreference_values"] += len(use)
            n["same_reference_values_gt_one"] += sum(r[col] > 1 for col in use)
            n["same_reference_full_grid"] += len(use) == len(cols)
            n["same_reference_single_unique_peptide_ids"] += r["# unique peptides"] == 1
            n["same_reference_min_two_unique_peptides_ids"] += r["# unique peptides"] >= 2
            n["same_reference_min_two_unique_peptides_values"] += (
                len(use) if r["# unique peptides"] >= 2 else 0
            )
            models[r["model"]] += 1
            # Diagnostic only: threshold 0.50 in increasing pH order, skip missing values.
            flags = [r[col] >= 0.5 for col in use] + [r["pH 6.8"] >= 0.5]
            assert flags[-1]
            category = (
                "all_pass"
                if all(flags)
                else "single_crossing"
                if flags == sorted(flags)
                else "multiple_crossings"
            )
            n["same_reference_" + category] += 1
        return {**n, "same_reference_counts": condition, "same_reference_fits": models}

    no_cat = known - catalytic
    return {
        "s3": len(raw),
        "s4": len(ratio),
        "s4_unmatched": len(set(ratio) - known),
        "all": count(set(ratio), columns),
        "s4_catalytic_annotation": len(catalytic & set(ratio)),
        "no_catalytic_flags": count(no_cat, columns),
        "with_support": count(no_cat & support, columns),
        "with_support_without_disputed_5_8": count(
            no_cat & support, [c for c in columns if c != "pH 5.8"]
        ),
    }


def others(data):
    a = records(data["aggregates"], ",")
    assert all(math.isfinite(float(r["label"])) for r in a)
    k = records(data["kpro"])
    s = [r for r in k if "alkaline unfolding" in r["METHOD_KIN"].lower()]
    known, cat, pos = annotation_sets(data, "k_")
    assert {r["UniProt"] for r in s} == known
    ca = ET.fromstring(data["structural_domain"]).findall(".//table-wrap")[1]
    rows = ca.findall(".//tbody/tr")
    rates = ["".join(r[5].itertext()).strip() for r in rows]
    return {
        "aggregation": {
            "rows": len(a),
            "distinct_ids": len({r["ID"] for r in a}),
            "distinct_encodings": len({r["protein"] for r in a}),
            "split": Counter(r["stage"] for r in a),
        },
        "kpro": {
            "rows": len(k),
            "alkaline_method_rows": len(s),
            "pH_column": Counter(r["pH"] for r in s),
            "method": Counter(r["METHOD_KIN"] for r in s),
            "alkaline_numeric_kf": sum(math.isfinite(float(r["ln(kf)_H2O"])) for r in s),
            "alkaline_reversible": sum(r["REVERSIBILITY"].lower() == "yes" for r in s),
            "alkaline_pmid": Counter(r["PMID_KIN"] for r in s),
            "alkaline_parent_count": len(known),
            "alkaline_parents_with_support": len((known - cat) & pos),
            "distinct_construct_keys": len(
                {(r["UniProt"], r["MUTATION_UNIPROT"], r["BACKGROUND_MUT_UNIPROT"]) for r in s}
            ),
        },
        "CAfn2_Table2": {
            "rows": len(rows),
            "kf_values": sum(bool(re.match(r"\d", x)) for x in rates),
        },
    }


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=4) as pool:
        sources = list(pool.map(read, URLS))
    data = {k: b for k, b, _ in sources}
    meta = {k: s for k, _, s in sources}
    releases = {m["release"] for k, m in meta.items() if URLS[k].startswith("https://rest.uniprot")}
    if len(releases) != 1:
        raise ValueError("Different UniProt versions")
    report = {"inputs": meta, "acid_lysate": lysate(data), **others(data)}
    print(json.dumps(report, indent=2, ensure_ascii=False))
