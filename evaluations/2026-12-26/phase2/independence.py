"""Check source identities only. Only report identifiers, overlap counts and source hashes."""

import csv
import hashlib
import json
import re
import unicodedata
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

D = Path(__file__).resolve().parent
ROOT = D.parents[2]
OLD = D.parent / "phase1"
LOCAL = ROOT / "outputs/alkali-mac-training"
ARCH = ROOT / "outputs/properties"


def read(file):
    with file.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def norm(s):
    return re.sub("[^a-z]", "", unicodedata.normalize("NFKD", s).lower())


def txt(node):
    return " ".join("".join(node.itertext()).split()) if node is not None else ""


def authors(meta):
    for person in meta.findall('.//contrib[@contrib-type="author"]'):
        name = [norm(txt(person.find("name/" + key))) for key in ["surname", "given-names"]]
        if all(name):
            yield (
                tuple(sorted(name)),
                {
                    txt(a).split("/")[-1]
                    for a in person.findall("contrib-id")
                    if re.search(r"\d{4}-\d{4}-", txt(a))
                },
            )


def fetch(url):
    with urllib.request.urlopen(url, timeout=30) as r:
        return r.read()


def metadata(pmc, group):
    raw = fetch(f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}.1/{pmc}.1.xml")
    article = ET.fromstring(raw)
    front = article.find("./front/article-meta")
    data = dict(authors(front))
    ids = set().union(*data.values())
    methods = " ".join(
        txt(p)
        for sec in article.findall("./body/sec")
        if "methods" in txt(sec.find("title")).lower()
        for p in sec.findall("sec/p")
    )
    source = next(a for a in read(OLD / "holdout/register.csv") if a["group"] == group)
    if not any(txt(a) == source["doi"] for a in front.findall("article-id")):
        raise ValueError("Unmatched DOI")
    if group == "B04":
        identity_para = article.find('./body/sec/sec[@id="sec3dot1-foods-13-03584"]/p[2]')
        if "AMY26592, AMY26593.1, and XP_051177894 corresponded to LpGSTU25" not in txt(
            identity_para
        ):
            raise ValueError("Unmatched parent")
    elif "subtilis 163" not in methods:
        raise ValueError("Unmatched strain")
    refs = [
        r.get("id")
        for r in article.findall("./back/ref-list/ref")
        if "10.1128/aem.71.6.3285-3293.2005" in txt(r).lower()
    ]
    return (
        data,
        ids,
        dict(
            pmcid=pmc,
            doi=source["doi"],
            xml_sha256=hashlib.sha256(raw).hexdigest(),
            authors_checked=len(data),
            orcid_count=len(ids),
            glcdh_citations=refs,
        ),
    )


def check():
    ids = {}
    result = {}
    people = {}
    for code, pmc in [("B04", "PMC11593036"), ("B05", "PMC9681798")]:
        people[code], ids[code], result[code] = metadata(pmc, code)
    if set(people["B04"]) & set(people["B05"]):
        raise ValueError("Shared authors")
    files = {}
    for filename in sorted(ARCH.glob("v*/**/PMC*.xml")):
        key = re.match(r"PMC[0-9]+", filename.name)
        if key:
            files[key[0]] = filename
    skipped = []
    matches = {code: [] for code in result}
    for pmc, f in files.items():
        try:
            front = ET.parse(f).find("./front/article-meta")
        except ET.ParseError:
            front = None
        if front is None:
            skipped.append(pmc)
            continue
        group = dict(authors(front))
        for code in people:
            for name, orcids in group.items():
                if name in people[code] or ids[code] & orcids:
                    matches[code].append([pmc, " ".join(name), bool(ids[code] & orcids)])
    aux = read(LOCAL / "ephod/auxiliary-data/phopt.csv")
    obs = read(LOCAL / "views/observations.csv")
    reference = read(ROOT / "datasets/alkaliprotein/mechanism_library/data/ngome2015_s1_sites.csv")
    for code, ec in [("B04", "2.5.1.18"), ("B05", "1.1.1.47")]:
        r = result[code]
        r["local_name_or_id_matches"] = sorted(matches[code])
        r["ec"] = ec
        r["aux_by_split"] = dict(
            Counter(a["fit_split"] for a in aux if ec in a["ec_number"].split(";"))
        )
    result["B04"]["local_same_species_ec"] = sorted(
        a["ec_number"] for a in aux if a["organism"] == "Lolium perenne"
    )
    result["B04"]["P19157_sites"] = sum(a["uniprot_accession"] == "P19157" for a in reference)
    result["B05"]["local_SDR_rows"] = sum(a["family_id"] == "SDR" for a in obs)
    result["B05"]["IWG3_rows"] = sum(a["parent_id"] == "glcdh_iwg3_p40288" for a in obs)
    result["B05"]["aux_same_species_and_ec"] = [
        a["accession"]
        for a in aux
        if a["organism"] == "Bacillus subtilis" and a["ec_number"] == "1.1.1.47"
    ]
    for query, accession in [("xref:embl-AMY26592", "A0A165FYR3"), ("accession:P40288", "P40288")]:
        qs = urllib.parse.urlencode(
            dict(
                query=query,
                fields="accession,id,organism_name,ec,protein_families",
                format="tsv",
                size=4,
            )
        )
        records = list(
            csv.DictReader(
                fetch("https://rest.uniprot.org/uniprotkb/search?" + qs).decode().splitlines(),
                delimiter="\t",
            )
        )
        result[accession] = next(x for x in records if x["Entry"] == accession)
        result[accession]["local_aux_matches"] = sum(a["accession"] == accession for a in aux)
    focus = [
        a
        for a in obs
        if a["domain"] == "enzyme"
        and a["unit"] == "percent"
        and a["denominator"] == "same_construct_untreated"
    ]
    keys = Counter(
        tuple(a[k] for k in ("study_id", "construct_id", "exposure_id", "readout_id"))
        for a in focus
    )
    result["history"] = dict(
        xml_ids=len(files),
        skipped=sorted(skipped),
        studies=len({a["study_id"] for a in obs}),
        n_observations=len(obs),
        same_denominator=len(focus),
        repeated_keys=sum(n > 1 for n in keys.values()),
    )
    return result


if __name__ == "__main__":
    got = json.dumps(check(), indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    if (D / "identity.json").exists() and got != (D / "identity.json").read_text():
        raise SystemExit("Metadata changed. Review in a new version.")
    print(got, end="")
