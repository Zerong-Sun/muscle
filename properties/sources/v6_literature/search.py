"""Targeted, cached PubMed discovery and PMC metadata. Run from the project root."""

import concurrent.futures as cf
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

OUT = Path("outputs/properties/v6")
SKILLS = Path(os.environ["NCBI_SKILLS"]) if "NCBI_SKILLS" in os.environ else None
QUERIES = {
    "chem": (
        "(antibody[ti] OR antibodies[ti] OR monoclonal[ti]) AND (deamidation[ti] "
        'OR oxidation[ti] OR isomerization[ti] OR "forced degradation"[tiab])'
    ),
    "function": (
        "(antibody[ti] OR antibodies[ti]) AND (degradation[ti] OR glycation[ti] "
        "OR charge[ti] OR aggregation[ti]) AND (binding[tiab] OR potency[tiab] "
        "OR activity[tiab])"
    ),
    "formulation": (
        "(antibody[ti] OR antibodies[ti]) AND (stability[ti] OR formulation[ti]) "
        "AND (pH[tiab] OR thermal[tiab])"
    ),
    "xylanase": (
        '(xylanase[ti] OR xylanases[ti]) AND (thermostability[tiab] OR "thermal '
        'stability"[tiab] OR "pH stability"[tiab])'
    ),
    "lipase": (
        '(lipase[ti] OR lipases[ti]) AND (thermostability[ti] OR "thermal '
        'stability"[ti] OR "pH stability"[ti] OR "alkaline lipase"[ti])'
    ),
    "amylase": (
        "(amylase[ti] OR glucoamylase[ti] OR cellulase[ti] OR endoglucanase[ti]) "
        'AND (thermostability[tiab] OR "thermal stability"[tiab] OR "pH '
        'stability"[tiab])'
    ),
    "pressure": (
        '("pressure-induced"[ti] OR "hydrostatic pressure"[ti] OR "high '
        'pressure"[ti]) AND (unfolding[ti] OR denaturation[ti] OR "whey '
        'protein"[ti] OR "beta-lactoglobulin"[ti])'
    ),
    "ph_tm": (
        '(lysozyme[ti] OR ribonuclease[ti] OR "beta-lactoglobulin"[ti] OR "serum '
        'albumin"[ti]) AND ("thermal stability"[tiab] OR "melting '
        'temperature"[tiab] OR unfolding[tiab]) AND pH[tiab]'
    ),
    "md": (
        '("molecular dynamics"[tiab]) AND (thermostability[tiab] OR "thermal '
        'stability"[tiab]) AND (xylanase[ti] OR lipase[ti] OR amylase[ti] OR '
        "cellulase[ti] OR laccase[ti] OR lactase[ti] OR glucosidase[ti])"
    ),
    "reserve": (
        "(galactosidase[ti] OR lactase[ti]) AND (thermostability[tiab] OR "
        '"thermal stability"[tiab] OR "pH stability"[tiab] OR "residual '
        'activity"[tiab])'
    ),
}
FILTER = (
    " AND free full text[sb] NOT (review[pt] OR retracted publication[pt] OR "
    "editorial[pt] OR published erratum[pt] OR comment[pt] OR preprint[pt])"
)
EXCLUDE = (
    "vir(us|al)|vaccine|toxin|venom|infect|pathogen|anthra|HIV|prion|SARS|"
    "covid|Serratia|aeruginosa|pest(is|icide)|influenza|antibiotic|"
    "bacteriophage|staphylococc|tubercul|Salmonella|Listeria|Botulin|dengue|"
    "cholera|plasmodium|insecticid|resistan(ce|t) gene|therapeutic target|"
    "bacterial growth|hemolys|allergen|amyloid|toxic|vibrio|carcinoma|drug "
    "delivery|amyotrophic|Alzheimer|immunization|epitope|review|correction|"
    "erratum|response to|comment on|patient|antimicrobial|cancer|clinical "
    "trial"
)


def call(which, payload):
    assert SKILLS, "Point NCBI_SKILLS to the life-sciences-literature skills directory"
    for i in range(3):
        proc = subprocess.run(
            [sys.executable, SKILLS / f"ncbi-{which}-skill/scripts/ncbi_{which}.py"],
            input=json.dumps(payload),
            text=True,
            capture_output=True,
        )
        d = json.loads(proc.stdout)
        if d.get("ok"):
            return d
        time.sleep(2**i)
    raise ValueError(d.get("error"))


def entrez(endpoint, **kwargs):
    time.sleep(0.38)
    return call(
        "entrez",
        dict(
            endpoint=endpoint,
            params=dict(db="pubmed", retmode="json", **kwargs),
            max_items=150,
            max_depth=7,
        ),
    )


def search(folder):
    folder.mkdir(exist_ok=True, parents=True)
    pending = {}
    for name, q in QUERIES.items():
        f = folder / (name + ".json")
        if f.exists():
            batch = json.loads(f.read_text())
            assert batch["query"] == q + FILTER
        else:
            d = entrez("esearch", term=q + FILTER, retmax=100, sort="relevance")
            batch = {
                "query": q + FILTER,
                "hits": d["records"],
                "checked_sources": d.get("checked_sources", []),
            }
            f.write_text(json.dumps(batch, indent=2))
        print(name, len(batch["hits"]), flush=True)
        for u in batch["hits"]:
            pending.setdefault(u, []).append(name)
    data = {}
    for i in range(0, len(pending), 45):
        ids = list(pending)[i : i + 45]
        f = folder / f"page{i}.json"
        if not f.exists():
            d = entrez("esummary", id=",".join(ids))
            items = d["summary"]["result"]
            assert set(items["uids"]) == set(ids)
            page = []
            for u in ids:
                r = items[u]
                links = {a["idtype"]: a["value"] for a in r.get("articleids", [])}
                page.append(
                    dict(
                        pmid=u,
                        pmcid=links.get("pmc", ""),
                        doi=links.get("doi", "").lower(),
                        title=r["title"],
                        journal=r["source"],
                        date=r["pubdate"],
                        study_type=r.get("pubtype", []),
                        topics=pending[u],
                    )
                )
            f.write_text(
                json.dumps(
                    dict(ids=ids, page=page, checked_sources=d.get("checked_sources", [])), indent=2
                )
            )
        batch = json.loads(f.read_text())
        assert batch["ids"] == ids
        for r in batch["page"]:
            data[r["pmid"]] = r
        print(i, len(data), flush=True)
    (folder / "hits.json").write_text(json.dumps(data, indent=2))
    return data


def pmc(folder, rows):
    folder.mkdir(exist_ok=True, parents=True)

    def single(p):
        f = folder / f"{p}.json"
        if f.exists():
            return
        try:
            d = call("pmc", {"params": {"id": p}, "max_items": 500})
            f.write_text(json.dumps(d, indent=2))
        except Exception as e:
            print(p, e, flush=True)

    with cf.ThreadPoolExecutor(8) as pool:
        list(pool.map(single, sorted(set(rows))))


if __name__ == "__main__":
    folder = OUT / "cache" / sys.argv[1]
    candidates = search(folder)
    rows = [
        r["pmcid"]
        for r in candidates.values()
        if r["pmcid"] and r["doi"] and not re.search(EXCLUDE, r["title"], re.I)
    ]
    print("PMC candidates", len(rows), flush=True)
    if folder.name == "20261218":
        rows += ["PMC3984323", "PMC11906491", "PMC13509498"]
    pmc(folder / "metadata", rows)
    missing = [p for p in rows if not (folder / "metadata" / (p + ".json")).is_file()]
    if missing:
        raise SystemExit(f"Retry this snapshot. Missing {len(missing)} metadata files.")
