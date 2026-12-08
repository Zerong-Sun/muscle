"""Bind the reviewed author-design chains to the matching Pro-PRIME workbook rows."""

from hashlib import sha256
import json
from pathlib import Path
import re

from build_enzymes import _chain
from verify_dataset import require


PROPRIME_ARCHIVE = Path("outputs/alkali-db-v0.1/curated/elife_102788_hgh_vhh.json")
ARCHIVE_HASH = "0121685f67f245bb388e1a83b75ff8bff4dcd1651dbd3817f01405e377c8da16"
WT_HASH = "1e633b5904b69be6fe3cd46e9ec8fd23bb800c23278d3eb9d9e940fd5652be98"
AUTHOR_REFERENCE = (
    "https://github.com/ai4protein/Pro-Prime/blob/2dc03dafefd2b58e38bad76deac4d38033357514/example_data/expr/vhh.fasta"
)
WORKBOOKS = {
    "elife-102788-fig1-data1-v1.xlsx": "4170c431f1fd922fa4b96b6a5e3f300a87a5444395723083969ffde545a304d5",
    "elife-102788-fig4-data1-v1.xlsx": "bf33fa5b9f17c506fd91951a142fab2247635441aa6d816670540b2bd2973c90",
}


def reviewed_rows(root):
    archive = (root / PROPRIME_ARCHIVE).read_bytes()
    require(sha256(archive).hexdigest() == ARCHIVE_HASH, "Pro-PRIME sequence archive differs from the reviewed source")
    rows = json.loads(archive)["records"]
    parents = {row["sequence"] for row in rows if row["construct_id"].casefold() == "wt"}
    require(len(parents) == 1, "Pro-PRIME archive contains more than one WT reference")
    parent = parents.pop()
    require(len(parent) == 142 and sha256(parent.encode("ascii")).hexdigest() == WT_HASH,
            "Pro-PRIME WT does not match the pinned author reference")
    by_locator = {}
    for row in rows:
        changes = set(re.findall(r"[A-Z][1-9]\d*[A-Z]", row["construct_id"]))
        sequence = row["sequence"]
        actual = {
            f"{before}{index}{after}"
            for index, (before, after) in enumerate(zip(parent, sequence, strict=True), 1) if before != after
        }
        key = row["endpoint"], row["locator"]
        require(key not in by_locator and actual == changes, f"{row['locator']}: ambiguous Pro-PRIME reference row")
        by_locator[key] = row
    return by_locator


def attach_proprime_references(root, rows):
    references = reviewed_rows(root)
    for row in rows:
        if row["source_id"] != "10.7554/eLife.102788":
            yield row
            continue
        reference = references.pop((row["task_id"], row["source_locator"]), None)
        require(reference is not None and row["sequence_status"] == "unknown",
                f"{row['local_id']}: unreviewed Pro-PRIME workbook-to-construct match")
        workbook = next(name for name in WORKBOOKS if name in row["source_locator"])
        yield {
            **row,
            "sequence_status": "reference_only",
            "chains": [_chain(
                reference["sequence"], "published_design_reference", copy_number=None,
                sequence_locator=AUTHOR_REFERENCE,
                sequence_provenance=f"Author WT plus the Figure 1 or Figure 4 workbook label. {reference['sequence_locator']}",
                reference_parent_sha256=WT_HASH,
                workbook_sha256=WORKBOOKS[workbook],
            )],
            "construct_metadata": {
                **row["construct_metadata"],
                "sequence_scope": "workbook_matched_author_design_reference",
                "assayed_terminal_evidence": "The author reference and expression Methods disagree on His-tag location.",
            },
        }
    require(not references, "Some reviewed Pro-PRIME workbook rows were absent from this snapshot")
