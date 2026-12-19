"""Check publication and author-string overlaps; never inspect reserved texts."""

import re
from pathlib import Path
from xml.etree import ElementTree as ET

from validate import PARAM, read, save


def names(path):
    def part(n, key):
        return re.sub(r"\W", "", n.findtext(key, "").casefold())

    return {
        (part(n, "surname"), part(n, "given-names"))
        for n in ET.parse(path).findall("./front/article-meta/contrib-group/contrib/name")
        if part(n, "surname") and part(n, "given-names")
    }


def audit():
    legacy = read("v6_literature/papers.csv")
    new = read("v8_external/papers.csv")
    reserved = {r["pmcid"] for r in legacy if r["partition"] == "reserved"}
    old = set(PARAM["training_papers"])
    paths = {
        r["pmcid"]: Path(r["local_file"])
        for r in [*read("v6_literature/documents.csv"), *read("v8_external/documents.csv")]
        if r["kind"] == "article" and r["pmcid"] not in reserved
    }
    articles = {
        r["pmcid"] for r in read("v8_external/review.csv") if r["decision"] != "external_other"
    }
    assert not (articles & old or (articles | old) & reserved)
    for f in ("doi", "pmid", "pmcid", "title"):
        values = [re.sub(r"\W", "", r[f].casefold()) for r in legacy + new]
        assert len(set(values)) == len(values)
    authors = {pm: names(paths[pm]) for pm in articles | old}
    result = []
    for pm in sorted(articles):
        for relation, group in [("training", old), ("external", articles - {pm})]:
            related = sorted(q for q in group if authors[pm] & authors[q])
            result.append(
                dict(
                    pmcid=pm,
                    comparison=relation,
                    n_names=len(authors[pm]),
                    exact_names_shared=len(authors[pm] & set.union(*(authors[q] for q in group))),
                    related_papers="|".join(related),
                )
            )
    return result


if __name__ == "__main__":
    save("overlap.csv", audit())
