"""Turn downloaded supplementary tables into site-level CSV files.

Sydow 2014 and NGOME 2015 are CC BY 4.0, so their extracted tables are written to
``data/`` beside this script. Delmar 2019 is CC BY-NC-ND 4.0 and anonymised; its Data S1
is written only under the git-ignored output directory and needs the ``xlrd`` package.
Run ``fetch_library.py`` first.
"""

import argparse
import csv
import io
import re
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from urllib.request import Request, urlopen

from fetch_library import DEFAULT_OUTPUT, USER_AGENT

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
WORD = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"

SITE_COLUMNS = (
    "source_paper",
    "record_id",
    "protein_id",
    "uniprot_accession",
    "region",
    "site_position",
    "variant",
    "uniprot_position",
    "residue",
    "motif",
    "pH",
    "temperature_C",
    "incubation_days",
    "modification",
    "modified_percent",
    "modified_percent_upper",
    "modified_percent_unstressed",
    "site_label",
    "label_type",
    "experimental_method",
    "excluded_from_published_model",
    "source_locator",
    "notes",
)

SYDOW_CONDITIONS = {
    "source_paper": "sydow2014",
    "pH": "6.0",
    "temperature_C": "40",
    "incubation_days": "14",
    "experimental_method": "tryptic peptide mapping LC-MS/MS",
}
# Footnote marks in Sydow Table 1.
SYDOW_FOOTNOTES = {
    "*": "only Asp detected as deamidation species",
    "‡": (
        "excluded from hotspot set: interacts with a CDR glycosylation site "
        "absent from homology models"
    ),
    "#": "modification site could not be proven; excluded from hotspot set",
}
SYDOW_SUPPLEMENTS = {
    "pone.0100736.s003.docx": ("weak_spot", "Table S1"),
    "pone.0100736.s004.docx": ("reactive_spot", "Table S2"),
}


def _text(element):
    return " ".join("".join(element.itertext()).split())


def docx_tables(data):
    """Return every table in a .docx as lists of cell strings."""
    document = ET.fromstring(zipfile.ZipFile(io.BytesIO(data)).read("word/document.xml"))
    tables = []
    for table in document.iter(WORD + "tbl"):
        rows = []
        for row in table.iter(WORD + "tr"):
            cells = []
            for cell in row.iter(WORD + "tc"):
                cells.append(" ".join("".join(t.text or "" for t in cell.iter(WORD + "t")).split()))
            rows.append(cells)
        tables.append(rows)
    return tables


def docx_paragraphs(data):
    document = ET.fromstring(zipfile.ZipFile(io.BytesIO(data)).read("word/document.xml"))
    body = document.find(WORD + "body")
    return [
        "".join(t.text or "" for t in paragraph.iter(WORD + "t"))
        for paragraph in body
        if paragraph.tag == WORD + "p"
    ]


def supplement_member(archive, name):
    with zipfile.ZipFile(archive) as bundle:
        return bundle.read(name)


def residue_from_motif(motif):
    first = motif.strip()[:1]
    return first if first in {"N", "D"} else ""


def sydow_name(raw):
    """Strip citation brackets and footnote marks from an antibody name."""
    name = re.sub(r"\[\d+\](,\s*)?", "", raw)
    marks = [mark for mark in SYDOW_FOOTNOTES if mark in raw]
    return name.replace("‡", "").strip(), marks


def sydow_table1(jats):
    root = ET.fromstring(jats)
    for wrap in root.iter("table-wrap"):
        label = wrap.find("label")
        if label is not None and _text(label) == "Table 1":
            return [[_text(cell) for cell in row] for row in wrap.iter("tr")]
    raise ValueError("Sydow Table 1 not found in JATS XML")


def sydow_rows(jats, supplement_zip):
    rows = []
    table = sydow_table1(jats)
    for index, cells in enumerate(table[1:], start=1):
        antibody, modification, stressed, unstressed, motif, region = cells
        name, marks = sydow_name(antibody)
        marks += [mark for mark in ("*", "#") if mark in modification]
        rows.append(
            {
                **SYDOW_CONDITIONS,
                "record_id": f"sydow2014:T1:{index}",
                "protein_id": name,
                "region": region,
                "residue": residue_from_motif(motif),
                "motif": motif,
                "modification": modification.replace("*", "").replace("#", "").replace(" ", ""),
                "modified_percent": stressed,
                "modified_percent_unstressed": "" if unstressed == "n.a." else unstressed,
                "site_label": "hotspot",
                "label_type": "direct_measurement",
                "excluded_from_published_model": "yes" if {"‡", "#"} & set(marks) else "no",
                "source_locator": f"Table 1 row {index}",
                "notes": "; ".join(SYDOW_FOOTNOTES[mark] for mark in dict.fromkeys(marks)),
            }
        )
    for member, (site_label, locator) in SYDOW_SUPPLEMENTS.items():
        (table,) = docx_tables(supplement_member(supplement_zip, member))
        for index, cells in enumerate(table[1:], start=1):
            antibody, modification, stressed, motif, region = cells
            censored = stressed.startswith("<")
            unresolved = "?" in motif
            rows.append(
                {
                    **SYDOW_CONDITIONS,
                    "record_id": f"sydow2014:{locator.split()[1]}:{index}",
                    "protein_id": antibody.strip(),
                    "region": region,
                    "residue": residue_from_motif(motif),
                    "motif": motif.replace("#", "").strip(),
                    "modification": modification.strip(),
                    "modified_percent": "" if censored else stressed,
                    "modified_percent_upper": stressed.lstrip("< ").strip() if censored else "",
                    "site_label": site_label,
                    "label_type": "direct_measurement",
                    "excluded_from_published_model": "yes",
                    "source_locator": f"{locator} row {index}",
                    "notes": "modification site could not be proven" if unresolved else "",
                }
            )
    return rows


MAX_OFFSET = 300
SUBSTITUTION = re.compile(r"\b([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY]+)\b")


def variant_substitutions(protein):
    """Substitutions written in an NGOME protein name, such as 'Hemoglobin subunit alpha D6N'."""
    return [(old, int(position), new) for old, position, new in SUBSTITUTION.findall(protein)]


def site_is_asn(sequence, substitutions, site, offset):
    """Apply named substitutions under one numbering offset and test the site for Asn."""
    chars = list(sequence)
    for old, position, new in sorted(substitutions, key=lambda item: -item[1]):
        index = position + offset - 1
        if not 0 <= index < len(chars) or chars[index] != old:
            return False
        chars[index : index + 1] = list(new)
    index = site + offset - 1
    return 0 <= index < len(chars) and chars[index] == "N"


def numbering_offset(sites, sequence):
    """Shift that puts most (substitutions, site) pairs of one accession on Asn.

    Returns None unless the best shift explains more than half of the sites; rows the
    shift does not explain are still rejected one by one.
    """
    best, hits = None, 0
    for offset in range(MAX_OFFSET + 1):
        count = sum(site_is_asn(sequence, subs, site, offset) for subs, site in sites)
        if count > hits:
            best, hits = offset, count
    return best if hits * 2 > len(sites) else None


def ngome_rows(supplement_zip, sequences=None):
    data = supplement_member(supplement_zip, "pone.0145186.s001.docx")
    references = {}
    for paragraph in docx_paragraphs(data):
        match = re.match(r"(\d+)\.\s+(.*)", paragraph)
        if match:
            references.setdefault(match.group(1), match.group(2).strip())
    table = docx_tables(data)[0]
    if table[0][:4] != ["Protein", "Sequence", "Asn position", "Positive/Negative"]:
        raise ValueError(f"Unexpected NGOME S1 header {table[0]}")
    entries = table[1:]
    offsets = {}
    if sequences is not None:
        sites = {}
        for protein, accession, position, _, _ in entries:
            sites.setdefault(accession, []).append((variant_substitutions(protein), int(position)))
        offsets = {
            accession: numbering_offset(pairs, sequences.get(accession, ""))
            for accession, pairs in sites.items()
        }
    rows = []
    for index, (protein, accession, position, label, reference) in enumerate(entries, start=1):
        if label not in {"P", "N"}:
            raise ValueError(f"NGOME S1 row {index}: label {label}")
        cited = re.findall(r"\d+", reference)
        notes = []
        offset = offsets.get(accession)
        if offset is not None and not site_is_asn(
            sequences.get(accession, ""), variant_substitutions(protein), int(position), offset
        ):
            offset = None
        if sequences is not None and offset is None:
            notes.append(f"site does not map to Asn in current UniProt {accession}")
        elif offset:
            notes.append(f"S1 numbering is UniProt minus {offset}")
        rows.append(
            {
                "source_paper": "lorenzo2015",
                "record_id": f"lorenzo2015:S1:{index}",
                "protein_id": protein,
                "uniprot_accession": accession,
                "site_position": position,
                "variant": " ".join(f"{o}{p}{n}" for o, p, n in variant_substitutions(protein)),
                "uniprot_position": "" if offset is None else str(int(position) + offset),
                "residue": "N",
                "pH": "neutral to slightly basic",
                "temperature_C": "<=40",
                "site_label": "positive" if label == "P" else "negative",
                "label_type": "binary_label",
                "experimental_method": "MS or Edman sequencing (literature compilation)",
                "excluded_from_published_model": "no",
                "source_locator": f"S1 Table row {index}",
                "notes": "; ".join(
                    notes + [f"ref {number}: {references.get(number, '')}" for number in cited]
                ),
            }
        )
    return rows


def uniprot_sequences(accessions, cache):
    """Fetch current UniProt sequences once and keep them as FASTA in the cache."""
    cache.mkdir(parents=True, exist_ok=True)
    sequences = {}
    for accession in sorted(accessions):
        path = cache / f"{accession}.fasta"
        if not path.is_file():
            url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
            with urlopen(Request(url, headers={"User-Agent": USER_AGENT}), timeout=60) as response:
                path.write_bytes(response.read())
        lines = path.read_text(encoding="utf-8").splitlines()
        sequences[accession] = "".join(line.strip() for line in lines if not line.startswith(">"))
    return sequences


def delmar_rows(supplement_zip):
    import xlrd

    sheet = xlrd.open_workbook(
        file_contents=supplement_member(supplement_zip, "mmc2.xls")
    ).sheet_by_index(0)
    header = sheet.row_values(0)
    expected = [
        "ID",
        "SASA",
        "PSA",
        "NumH_bonds",
        "phi",
        "psi",
        "chi1",
        "chi2",
        "C_NAttackDistance",
        "LOOP",
        "SHEET",
        "pphl",
        "t_half",
        "is_deam",
        "N+1",
        "TRAINING",
    ]
    if header != expected:
        raise ValueError(f"Unexpected Delmar Data S1 header {header}")
    renamed = {
        "pphl": "robinson_pentapeptide_half_life_days",
        "t_half": "half_life_weeks",
        "TRAINING": "published_split",
    }
    rows = []
    for index in range(1, sheet.nrows):
        values = dict(zip(header, sheet.row_values(index), strict=False))
        row = {renamed.get(key, key): value for key, value in values.items()}
        row["ID"] = int(values["ID"])
        row["published_split"] = "training" if values["TRAINING"] == 1 else "validation"
        row["label_type"] = "derived_half_life" if values["t_half"] != "" else "binary_label"
        row.update(
            pH="8.0", temperature_C="40", time_points_weeks="0;2;4", source_paper="delmar2019"
        )
        rows.append(row)
    return rows


def write_csv(path, rows, columns=None):
    columns = columns or list(rows[0])
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, lineterminator="\n", restval="")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{path}: {len(rows)} rows")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--downloads", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--uniprot",
        action="store_true",
        help="refresh the UniProt cache before checking NGOME numbering",
    )
    args = parser.parse_args()
    sydow = args.downloads / "sydow2014"
    write_csv(
        DATA / "sydow2014_sites.csv",
        sydow_rows((sydow / "jats.xml").read_bytes(), sydow / "supp.zip"),
        SITE_COLUMNS,
    )
    ngome_zip = args.downloads / "lorenzo2015" / "supp.zip"
    cache = args.downloads / "uniprot-cache"
    sequences = None
    if args.uniprot or any(cache.glob("*.fasta")):
        accessions = {row["uniprot_accession"] for row in ngome_rows(ngome_zip)}
        sequences = uniprot_sequences(accessions, cache)
    write_csv(DATA / "ngome2015_s1_sites.csv", ngome_rows(ngome_zip, sequences), SITE_COLUMNS)
    delmar_zip = args.downloads / "delmar2019" / "supp.zip"
    try:
        rows = delmar_rows(delmar_zip)
    except ModuleNotFoundError:
        print("xlrd is not installed; skipped Delmar Data S1")
    else:
        write_csv(args.downloads / "extracted" / "delmar2019_data_s1.csv", rows)


if __name__ == "__main__":
    main()
