"""Reproduce the 2026-12-18 source audit. No validation or test labels are queried."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET

import duckdb
import numpy as np

HERE = Path(__file__).resolve().parent
STORE = HERE.parents[2] / "outputs/properties"
CACHE = STORE / "v6/special/audit"
SKIP = {"10636860", "25416551"}
LOCKS = {
    "multienvironment/heldout.json": (
        "95e21513e559b1a531d0f28ad611a8762f0f9ad97bff522ec0eed51e900ca2b5"
    ),
    "v5/local/properties.duckdb": (
        "66e25f53502b709188e3f1c5a08f2c6020d25cdd20a147ef31b570271ead3a6c"
    ),
    "v4/raw/data/subsets/mutation_tm/train.parquet": (
        "f214bcbd54feabcf4c710099f642a860212927dae345281a38663a6cea7ff2dc"
    ),
    "v6/special/audit/41598_2019_39429_MOESM1_ESM.pdf": (
        "9db9ee14815143903a2d1ee8afe12e88db4e783be202f5e4b8d324b76436af16"
    ),
}


def load_inputs():
    for name, pin in LOCKS.items():
        if sha256((STORE / name).read_bytes()).hexdigest() != pin:
            raise ValueError(f"Unexpected input {name}")
    old = json.loads((STORE / "multienvironment/heldout.json").read_text())
    sources = defaultdict(list)
    for r in old:
        if r["split"] != "train" or r["status"] != "development":
            raise ValueError("Training development comparison required")
        sources[r["pmid"]].append(r)
    keep = [r for r in old if r["pmid"] not in SKIP]
    usage = Counter(i for r in keep for (i,) in r["rows"])
    with duckdb.connect(str(STORE / "v5/local/properties.duckdb"), read_only=True) as db:
        q = db.execute(
            """
            WITH source AS (SELECT * FROM read_parquet(?,file_row_number=true)
                     WHERE split='train' AND file_row_number IN (SELECT unnest(?)))
            SELECT b.source_row,b.pmid,b.doi,a.uniprotkb,a.pdb_id,b.cluster_id,b.parent_hash,
                b.child_hash,a.mutation,b.ph,a.tm,a.dtm,a.buffer_raw,a.buffer_conc_raw,a.ion_raw,
                a.ion_conc_raw,b.exp_temperature,b.method_norm,b.measure_norm,b.state
            FROM source a JOIN stability b ON b.source_row=a.file_row_number
                AND b.pmid=a.pmid AND b.doi=a.doi AND b.ph=a.ph AND b.reported_value=a.tm
                AND b.parent_hash=sha256(a.sequence) AND b.matches_reference
                AND b.measure_norm=a.measure_norm AND b.method_norm=a.method_norm
                AND b.buffer_conc_raw=a.buffer_conc_raw AND b.position=a.position
                AND b.wt_residue=a.wt_residue AND b.mut_residue=a.mut_residue
                AND b.ion_raw IS NOT DISTINCT FROM a.ion_raw
                AND b.ion_conc_raw IS NOT DISTINCT FROM a.ion_conc_raw
            WHERE b.endpoint='tm' AND b.split='train' ORDER BY b.source_row
        """,
            [str(STORE / "v4/raw/data/subsets/mutation_tm/train.parquet"), sorted(usage)],
        )
        data = [dict(zip([col[0] for col in q.description], v, strict=True)) for v in q.fetchall()]
    if [r["source_row"] for r in data] != sorted(usage):
        raise ValueError("Development observation missing or duplicated")
    return sources, usage, data


def readcsv(name):
    with (HERE / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def verify_s2(s2):
    """Optional transcription check against page 17, requiring pypdf."""
    import re

    from pypdf import PdfReader

    page = PdfReader(CACHE / "41598_2019_39429_MOESM1_ESM.pdf").pages[16].extract_text()
    for m in sorted({v["mutation"] for v in s2.values()}):
        r = sorted([v for v in s2.values() if v["mutation"] == m], key=lambda v: v["ph"])
        line = next(x for x in page.splitlines() if x.strip().startswith("FXN " + m))
        if re.findall(r"(\d+\.\d+)\s*±\s*(\d+\.\d+)", line) != [
            (v["s2_tm_c"], v["s2_plusminus_c"]) for v in r
        ]:
            raise ValueError(f"S2 transcription error for {m}")


def report(out, check_pdf):
    sources, uses, data = load_inputs()
    s2 = {int(v["source_row"]): v for v in readcsv("frataxin.csv")}
    if check_pdf:
        verify_s2(s2)
    evidence = {v["pmid"]: v for v in readcsv("evidence.csv")}
    articles = {
        a.findtext("MedlineCitation/PMID"): a
        for a in ET.parse(CACHE / "pubmed.xml").findall("PubmedArticle")
    }
    assert set(articles) == set(sources) - SKIP == set(evidence)
    assert {r["source_row"] for r in data if r["pmid"] == "31932621"} == set(s2)
    reference = defaultdict(set)
    by_id = {}
    cell = Counter()
    for r in data:
        p, i = r["pmid"], r["source_row"]
        assert (
            r["doi"].lower()
            == articles[p].findtext(".//ArticleIdList/ArticleId[@IdType='doi']").lower()
        )
        key = tuple(
            r[k]
            for k in (
                "child_hash",
                "ph",
                "buffer_raw",
                "buffer_conc_raw",
                "ion_raw",
                "ion_conc_raw",
                "exp_temperature",
                "method_norm",
                "measure_norm",
                "state",
            )
        )
        cell[key] += 1
        r["decision"] = evidence[p]["decision"]
        r["reuse_count"] = uses[i]
        r["tm_minus_dtm_c"] = round(r["tm"] - r["dtm"], 4) if r["dtm"] is not None else None
        r["primary_pmid"] = p
        r["development_tm_c"] = None if r["decision"].startswith("hold_") else r["tm"]
        if i in s2:
            v = s2[i]
            assert (p, r["mutation"], r["ph"], r["tm"]) == (
                v["legacy_pmid"],
                v["mutation"],
                float(v["ph"]),
                float(v["legacy_tm_c"]),
            )
            r["development_tm_c"] = float(v["s2_tm_c"])
            r["primary_pmid"] = v["primary_pmid"]
        if p == "1420185":
            reference[r["ph"]].add(r["tm_minus_dtm_c"])
        by_id[i] = r
    assert reference == {2: {38.75}, 2.5: {46.16}, 3: {53.56}}
    for r in data:
        if r["decision"] == "hold_reference":
            assert r["dtm"] is None and abs(r["tm"] - next(iter(reference[r["ph"]]))) <= 0.050001
    papers = []
    usable = []
    changes = []
    for p, block in sorted(sources.items()):
        ids = sorted({i for b in block for (i,) in b["rows"]})
        if p in SKIP:
            papers.append(
                dict(pmid=p, source_rows=len(ids), comparisons=len(block), decision="out_of_scope")
            )
            continue
        group = [by_id[i] for i in ids]
        assert all(o["pmid"] == p for o in group)
        r = group[0]
        assert (
            len({x["parent_hash"] for x in group})
            == len({x["cluster_id"] for x in group})
            == len({x["pdb_id"] for x in group})
            == 1
        )
        mat = np.zeros((len(block), len(group)))
        for j, b in enumerate(block):
            indexes = [i for (i,) in b["rows"]]
            for i, h, ph in zip(
                indexes, [b["a"], b["b"]] * 2, [b["low"]] * 2 + [b["high"]] * 2, strict=True
            ):
                assert (by_id[i]["child_hash"], by_id[i]["ph"]) == (h, ph)
            mat[j, [ids.index(i) for i in indexes]] = [-1, 1, 1, -1]
        prev = mat @ [o["tm"] for o in group]
        np.testing.assert_allclose(prev, [b["D"] for b in block], atol=1e-8, rtol=0)
        if p == "31932621":
            delta = mat @ [o["development_tm_c"] for o in group] - prev
            changes.extend([round(float(x), 3) for x in delta if abs(x) > 1e-8])
        rank = int(np.linalg.matrix_rank(mat))
        item = dict(
            pmid=p,
            source_rows=len(ids),
            comparisons=len(block),
            decision=r["decision"],
            primary_pmid=r["primary_pmid"],
            doi=r["doi"],
            url=f"https://pubmed.ncbi.nlm.nih.gov/{p}/",
            uniprotkb=r["uniprotkb"],
            pdb_id=r["pdb_id"],
            cluster_id=r["cluster_id"],
            variant_count=len({o["child_hash"] for o in group}),
            ph_count=len({o["ph"] for o in group}),
            dtm_present=sum(o["dtm"] is not None for o in group),
            contrast_rank=rank,
            locator=evidence[p]["locator"],
            review=evidence[p]["evidence_zh"],
        )
        papers.append(item)
        if not r["decision"].startswith("hold_"):
            usable.append(item)
    clean = [o for o in data if o["development_tm_c"] is not None]
    stats = dict(
        legacy_comparisons=sum(len(x) for x in sources.values()),
        legacy_rows=sum(p["source_rows"] for p in papers),
        scope_rows=len(data),
        scope_context_duplicates=sum(n - 1 for n in cell.values()),
        eligible_sources=len(usable),
        eligible_rows=len(clean),
        eligible_comparisons=sum(p["comparisons"] for p in usable),
        contrast_rank=sum(p["contrast_rank"] for p in usable),
        n_parent=len({o["parent_hash"] for o in clean}),
        n_variant=len({o["child_hash"] for o in clean}),
        n_cluster=len({o["cluster_id"] for o in clean}),
        n_pdb=len({o["pdb_id"] for o in clean}),
        n_missing_ion=sum(o["ion_raw"] is None for o in clean),
        n_missing_dtm=sum(o["dtm"] is None for o in clean),
        s2_changed_contrasts=changes,
    )
    assert stats["legacy_rows"] == 300 and stats["eligible_comparisons"] == 857
    out.mkdir(exist_ok=True, parents=True)
    for name, rows in [("papers.csv", papers), ("records.csv", data)]:
        with (out / name).open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(
                f, fieldnames=list(dict.fromkeys(k for o in rows for k in o)), lineterminator="\n"
            )
            w.writeheader()
            w.writerows(rows)
    print(json.dumps(stats, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument("--check-pdf", action="store_true")
    args = parser.parse_args()
    report(args.out, args.check_pdf)
