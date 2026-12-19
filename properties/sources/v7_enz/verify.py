"""Run from project root. Only the first intake's 53 open enzyme rows are eligible."""

from collections import Counter

from extract import HOME, PAPERS, read, save, thermal, xml
from function import activity, kinetics, singles


def verify():
    review = read(HOME / "review.csv")
    assert len(review) == len(PAPERS) == 53
    assert set(PAPERS) == {r["pmcid"] for r in review}
    assert all(all(r.values()) for r in review)
    assert Counter(r["decision"] for r in review) == dict(
        extracted=19, candidate=28, context=3, excluded=3
    )
    ids = set()
    for item in review:
        if item["decision"] == "excluded":
            continue
        pm = item["pmcid"]
        doc = xml(pm)
        assert (
            doc.findtext('./front/article-meta/article-id[@pub-id-type="doi"]').lower()
            == PAPERS[pm]["doi"]
        )
    tables = {
        "thermal": thermal(),
        "thermal_text": singles(),
        "activity": activity(),
        "kinetics": kinetics(),
    }
    for name, rows in tables.items():
        assert not ids.intersection(r["pmcid"] for r in rows)
        ids.update(r["pmcid"] for r in rows)
        save(HOME / (name + ".csv"), rows, False)
    assert ids == {r["pmcid"] for r in review if r["decision"] == "extracted"}
    assert Counter(r["status"] for r in tables["kinetics"]) == dict(
        reported=17, not_assayed=6, below_assay=1
    )
    assert len(tables["activity"]) == 133
    assert len(tables["thermal_text"]) == 8
    t = tables["thermal"]
    assert all(r["half_life_min"] == "" for r in t if r["status"] == "unmeasured")
    assert all(r["half_life_min"] == 7200 for r in t if r["status"] == "bound")
    assert sum(r["half_life_min"] == 0.5 for r in t) == 1
    assert any(r["half_life_min"] == 43200 for r in t)
    assert len({(r["pmcid"], r["material"]) for r in t if r["status"] == "paired"}) >= 20
    print("review", Counter(r["decision"] for r in review))


if __name__ == "__main__":
    verify()
