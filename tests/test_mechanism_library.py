"""Catalog invariants and the committed site tables of the mechanism library."""

import csv
from collections import Counter
from importlib import import_module
from pathlib import Path

import pytest

LIBRARY = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein/mechanism_library"
MODULES = {"M1", "M2", "M3", "M4", "X"}
CONTENT_BASIS = {"fulltext", "abstract", "secondary_citation", "title_only"}
LABEL_TYPES = {
    "direct_measurement",
    "derived_half_life",
    "binary_label",
    "interpolated_peptide",
    "model_prediction",
    "none",
}


@pytest.fixture
def library(monkeypatch):
    monkeypatch.syspath_prepend(str(LIBRARY))
    return import_module("fetch_library"), import_module("extract_site_tables")


def catalog_rows():
    with (LIBRARY / "catalog.csv").open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def test_catalog_ids_are_unique_and_every_row_names_a_known_module():
    rows = catalog_rows()
    assert len(rows) == 45
    assert len({row["paper_id"] for row in rows}) == 45
    for row in rows:
        assert set(row["modules"].split(";")) <= MODULES
        assert row["content_basis"] in CONTENT_BASIS
        assert set(row["label_type"].split(";")) <= LABEL_TYPES
        assert row["doi"].startswith("10.") or row["pmid"], row["paper_id"]


def test_content_basis_counts_match_the_readme():
    counts = Counter(row["content_basis"] for row in catalog_rows())
    assert counts == {"fulltext": 7, "abstract": 27, "secondary_citation": 2, "title_only": 9}


def test_only_open_papers_list_downloadable_artifacts(library):
    fetch_library, _ = library
    for row in catalog_rows():
        pairs = fetch_library.artifacts(row)
        if row["access"] == "subscription":
            assert pairs == []
        if row["license"].startswith("CC BY-NC-ND") and "supp" in row["fetch"]:
            assert row["paper_id"] in {"delmar2019", "lu2019", "yan2018", "sankar2018"}


def test_html_bot_check_pages_are_rejected(library):
    fetch_library, _ = library
    assert not fetch_library.looks_valid("html", b"<html><title>Checking your browser</title>")
    assert fetch_library.looks_valid("html", b'<html><meta name="citation_title" content="x">')
    assert fetch_library.looks_valid(
        "jats", b'<?xml version="1.0"?><article><body></body></article>'
    )
    assert not fetch_library.looks_valid("pdf", b"<html>not a pdf")


def test_numbering_offset_uses_the_shift_that_explains_most_sites(library):
    _, extract = library
    sequence = "XXXXXXNNN"
    assert extract.numbering_offset([([], 1), ([], 2), ([], 3)], sequence) == 6
    substituted = "A" + "M" * 9
    assert extract.site_is_asn(substituted, [("A", 1, "N")], 1, 0)
    assert not extract.site_is_asn(substituted, [("Q", 1, "N")], 1, 0)


def test_committed_site_tables_keep_the_published_counts():
    sydow = list(csv.DictReader((LIBRARY / "data/sydow2014_sites.csv").open(encoding="utf-8")))
    ngome = list(csv.DictReader((LIBRARY / "data/ngome2015_s1_sites.csv").open(encoding="utf-8")))
    assert Counter(row["site_label"] for row in sydow) == {
        "hotspot": 21,
        "weak_spot": 14,
        "reactive_spot": 24,
    }
    assert Counter(row["site_label"] for row in ngome) == {"positive": 67, "negative": 214}
    assert sum(row["uniprot_position"] != "" for row in ngome) == 272
    assert {row["pH"] for row in sydow} == {"6.0"}
