"""Read-only primary-source checks. Raw chains and images never leave process memory."""

import csv
import hashlib
import io
import json
import re
import subprocess
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
RUN = HERE.parents[1] / "ph_window_runs"
ROOT = HERE.parents[3]
SOURCE = ROOT / "outputs/alkali-mac-training/optimization-v2/source-review"
PAPERS = ROOT / "outputs/properties/v6/documents/20261218/open"
MECH = ROOT / "outputs/alkaliprotein/mechanism-library"
DB = ROOT / "outputs/alkali-mac-training/ephod-training/data/training.sqlite"
LU = "10.1080/19420862.2018.1548233"
KRON = "10.1016/j.ijbiomac.2026.152614"
OKU = "10.1093/jb/mvag023"
HASHES = {}


def track(path):
    with path.open("rb") as f:
        HASHES[str(path.relative_to(ROOT))] = hashlib.file_digest(f, "sha256").hexdigest()
    return path


def read(path, delimiter=","):
    with track(path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def elemtext(t):
    return " ".join("".join(t.itertext()).split())


def docx(p):
    with zipfile.ZipFile(track(p)) as z:
        return ET.fromstring(z.read("word/document.xml"))


def plaintext(src):
    return " ".join(elemtext(t) for t in src.findall(".//body//p"))


def siegmund(panel):
    folder = PAPERS / "PMC12407640"
    paper = ET.parse(track(folder / "PMC12407640.1.xml"))
    attachments = {
        e.attrib["id"]: e.find("media").attrib["{http://www.w3.org/1999/xlink}href"]
        for e in paper.findall(".//supplementary-material")
    }
    si = docx(folder / attachments["SM1025"])
    sections = [elemtext(p) for p in si.findall(".//{*}body/{*}p")]
    assert "full amino acid sequences of all constructs" in sections[26] and "FASTA" in sections[26]
    assert "all constructs were normalized" in plaintext(paper)
    assert "across all constructs" in plaintext(paper)
    records = defaultdict(dict)
    for chunk in (
        track(folder / attachments["SM1024"]).read_text(encoding="utf-8-sig").split(">")[1:]
    ):
        header, *parts = chunk.strip().splitlines()
        name, kind = header.strip().rsplit("_", 1)
        seq = "".join("".join(parts).split())
        assert re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+", seq) and kind not in records[name]
        records[name][kind] = seq
    raw = paper.find(".//table-wrap[@id='t0003']")
    names = [elemtext(tr[0]) for tr in raw.findall(".//tr")[2:]]
    rows = [r for r in panel if r["pmcid"] == "PMC12407640"]
    assert len(names) == len(set(names)) == 15 and set(names) == set(records)
    assert Counter(r["material"] for r in rows) == Counter({n: 2 for n in names})
    assert Counter(tuple(sorted(v)) for v in records.values()) == {("HC",): 3, ("HC", "LC"): 12}
    assert len({v["HC"] for v in records.values()}) == 15
    assert len({v["LC"] for v in records.values() if "LC" in v}) == 3
    for r in rows:
        assert names[int(r["tr"]) - 3] == r["material"]
        assert sorted(records[r["material"]]) == r["chain_headers"].split("|")
    return {n: f"SM1025 p[27] + SM1024 + Table 3 tr {i}" for i, n in enumerate(names, 3)}


def kron():
    """Read existing Figure S19 and verify the printed main chains, not sample processing."""
    folder = SOURCE / "kronsbein-trastuzumab"
    fp = folder / "source_supplement1.docx"
    pars = docx(fp).findall(".//{*}body/{*}p")
    assert "trastuzumab (Herceptin" in elemtext(pars[101])
    assert "light chain" in elemtext(pars[101]) and "heavy chain" in elemtext(pars[101])
    rid = (
        pars[100]
        .find(".//{*}blip")
        .attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed"]
    )
    with zipfile.ZipFile(fp) as z:
        rel = ET.fromstring(z.read("word/_rels/document.xml.rels"))
        target = rel.find(f"*[@Id='{rid}']").attrib["Target"]
        img = z.read("word/" + target)
    x = np.array(Image.open(io.BytesIO(img)))[:, :, :3].astype(float)
    assert x.shape == (1225, 1379, 3)
    # Fixed grid from the figure's printed axes. Determine occupied cells without the reference.
    features = []
    pos = []
    for j in range(2):
        for i in range(450):
            row, col = divmod(i, 50)
            y = round(35 + 33 * j + 136.675 * row)
            a = round(256.6 + 22.09 * col)
            cell = x[y : y + 28, a + 1 : a + 21]
            bg = np.median(cell[[0, -1]], axis=(0, 1))
            diff = np.linalg.norm(cell - bg, axis=-1)
            if diff.max() > 50:
                features.append((diff / diff.max()).flatten())
                pos.append((j, i))
    assert pos == [(j, i) for j, n in enumerate([214, 449]) for i in range(n)]
    # All recognition labels come from optical character recognition, not the reference strings.
    boxes = subprocess.check_output(
        ["tesseract", "stdin", "stdout", "--psm", "6", "makebox"],
        input=img,
        stderr=subprocess.DEVNULL,
    ).decode()
    recognized = {}
    for ln in boxes.splitlines():
        if len(ln.split()) != 6:
            continue
        ch, x1, y1, x2, y2, _ = ln.split()
        X = (int(x1) + int(x2)) / 2
        Y = len(x) - (int(y1) + int(y2)) / 2
        k = round((X - 267) / 22.09)
        r = round((Y - 50) / 136.675)
        j = round((Y - 50 - r * 136.675) / 33)
        if 0 <= k < 50 and 0 <= r < 9 and (j, 50 * r + k) in pos and ch.isalpha():
            recognized[(j, 50 * r + k)] = ch.upper()
    idx = [pos.index(k) for k in recognized]
    chars = np.array(list(recognized.values()))
    matrix = cdist(features, features)
    np.fill_diagonal(matrix, np.inf)
    order = np.argsort(matrix[:, idx], axis=1)
    pred = {
        k: [Counter(chars[line[:k]]).most_common(1)[0][0] for line in order] for k in (1, 3, 5, 7)
    }
    cases = json.loads(track(folder / "risk_inputs.json").read_text())
    ref = [r["sequence"] for r in cases[0]["chains"]]
    assert all([r["sequence"] for r in a["chains"]] == ref for a in cases)
    assert [len(seq) for seq in ref] == [214, 449]
    matches = {
        str(k): sum(a == b for a, b in zip(letters, "".join(ref), strict=True))
        for k, letters in pred.items()
    }
    assert set(matches.values()) == {663}, "OCR changed: recheck S19 before release"
    return dict(
        cells=len(pos),
        unoccupied=900 - len(pos),
        direct_boxes=len(idx),
        raw_agreement=sum(ref[j][i] == v for (j, i), v in recognized.items()),
        leave_cell_out_matches=matches,
        ocr=subprocess.check_output(["tesseract", "--version"]).decode().splitlines()[0],
    )


def xlsx_sheet(z, n):
    ss = [
        "".join(e.itertext())
        for e in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("{*}si")
    ]
    x = ET.fromstring(z.read(f"xl/worksheets/sheet{n}.xml"))
    out = {}
    for r in x.findall(".//{*}row")[1:]:
        values = {}
        for cell in r.findall("{*}c"):
            val = cell.findtext("{*}v")
            if val:
                values[cell.get("r").rstrip("0123456789")] = (
                    ss[int(val)] if cell.get("t") == "s" else val
                )
        key = values["A"].lower().strip()
        assert key not in out
        out[key] = (r.get("r"), "".join(values[col] for col in "CDEFGHI"))
    return out


def lu(reg, db):
    folder = MECH / "lu2019"
    body = plaintext(ET.parse(track(folder / "jats.xml")))
    assert "all antibodies used in this study were formatted and expressed as igg1" in body.lower()
    assert "variable region sequence information for the 131 samples" in body
    with zipfile.ZipFile(track(folder / "supp.zip")) as parent:
        inner = parent.read(next(k for k in parent.namelist() if k.endswith(".zip")))
    with zipfile.ZipFile(io.BytesIO(inner)) as archive:
        book = archive.read(next(k for k in archive.namelist() if k.endswith(".xlsx")))
        word = archive.read(next(k for k in archive.namelist() if k.endswith(".docx")))
    with zipfile.ZipFile(io.BytesIO(book)) as z:
        vh, vl = xlsx_sheet(z, 2), xlsx_sheet(z, 3)
        assert len(vh) == len(vl) == 131 and set(vh) == set(vl)
    with zipfile.ZipFile(io.BytesIO(word)) as z:
        tabs = ET.fromstring(z.read("word/document.xml")).findall(".//{*}tbl")
    pool = defaultdict(list)
    for tag, num, offset in [("S1", 0, 0), ("S2", 1, 0), ("S5A", 4, 1), ("S5B", 5, 1)]:
        for i, r in enumerate(tabs[num].findall("{*}tr"), 1):
            if i <= 1 + offset:
                continue
            cells = [elemtext(c) for c in r.findall("{*}tc")][offset:]
            pool[(tag, cells[0].lower(), float(cells[1]))].append(i)
    out = defaultdict(list)
    matched = set()
    for rec in reg:
        if rec["study"] != LU:
            continue
        label = rec["material_label"]
        name = label.removeprefix("Lu2019_IgG1_").lower()
        tag = rec["source_locator"].split(",")[0].split()[-1]
        loc = pool[tag, name, float(rec["value"])]
        assert len(loc) == 1 and (tag, loc[0]) not in matched
        matched.add((tag, loc[0]))
        x = db.execute(
            "select chains_json from frozen_constructs where construct_id=? and construct_name=?",
            (rec["material"], label),
        ).fetchone()
        assert Counter(v["sequence"] for v in json.loads(x[0])) == Counter(
            [vh[name][1], vl[name][1]]
        )
        out[rec["material"]].append(f"{tag} tr {loc[0]} + VHs/VLs rows {vh[name][0]}/{vl[name][0]}")
    assert len(matched) == 57 and len(out) == 48
    return {m: " | ".join(sorted(v)) for m, v in out.items()}


def okuda(reg):
    folder = SOURCE / "okuda-fcgriia-p12"
    tab = docx(folder / "source_supplement.docx").findall(".//{*}tbl")[2]
    rows = [[elemtext(c) for c in r.findall("{*}tc")] for r in tab.findall("{*}tr")]
    assert len(rows) == 5
    assert {r[0].split(",")[0] for r in rows[1:]} == {
        r["material"] for r in reg if r["study"] == OKU
    }
    return rows


def verify_arms(a):
    with track(SOURCE / "kronsbein-trastuzumab/source_supplement5.csv").open(
        encoding="cp1252", newline=""
    ) as f:
        table = list(csv.DictReader(f))
    runs = {m["run"]: m for m in table}
    assert len(table) == len(runs) == 64
    seen = set()
    groups = set()
    for r in a:
        if r["study"] != KRON:
            continue
        m = runs[r["arm"]]
        label, k = r["source_locator"].split(", ", 1)
        assert label == "mmc5.csv run " + r["arm"]
        assert float(m[k].strip("%")) == float(r["value"])
        assert float(m["pH"]) == float(r["ph"])
        assert float(m["Temperature [°C]"]) == float(r["temperature_c"])
        groups.add(r["arm"])
        seen.add((label, k))
    assert len(groups) == 48 and len(seen) == 3552
    ot = okuda(a)
    bykey = {}
    for row in ot[1:]:
        name, ph = row[0].split(", pH ")
        for j in range(1, 5):
            mins = float(ot[0][j].split()[0])
            bykey[name, float(ph), mins / 60] = float(row[j].split()[0])
    rows = [r for r in a if r["study"] == OKU]
    assert len(rows) == len(set((r["material"], r["ph"], r["hours"]) for r in rows)) == 12
    assert all(
        bykey[r["material"], float(r["ph"]), float(r["hours"])] == float(r["value"]) for r in rows
    )
    return {
        "Kronsbein_mmc5_runs": len(groups),
        "Kronsbein_mmc5_cells": len(seen),
        "Okuda_S3_cells": len(rows),
    }
