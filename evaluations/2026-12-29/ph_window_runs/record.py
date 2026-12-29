"""Verify the four central workstreams and record a hash-bound handoff."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

BASE = Path(__file__).resolve().parent
CHECKS = {
    "D": [
        "40 reviewed, 38 paired, 37 after recovery QC",
        "7 flags located; 14 papers and 2 panels",
        "58 extension cells outside the primary set; 34 and 3 known duplicate links",
    ],
    "E": [
        "All 10 public input digests matched; DOCX CRC and 51 coordinates matched",
        "5 separately scoped datasets; 175 candidates and 1198 ratios; overlap checked",
    ],
    "G": [
        "15/15 case verdicts; 35 unit checks",
        "55/55 consistent after D review",
        "6 internal pH holdouts x 2 methods, 8 time-forward tests",
    ],
    "H": [
        "15 constructs / 27 headers / 17 references",
        "Leak injection and transitive-link tests",
        "All diagnostic predictions recalculated; no eligible independent transfer fold",
    ],
}
LIMITS = {
    "D": [
        "Composition alone cannot imply recovery. Four D01 public sections only.",
        "One source has contradictory mass loss; quarantine all 20 entries.",
    ],
    "E": ["No auxiliary data admitted as primary. Unknown homology and usage rights isolated."],
    "G": ["No threshold for Siegmund table. Conditional interpolation cannot establish transfer."],
    "H": [
        "No deployment risk bound. No independent identity-confirmed comparison of feature sets."
    ],
}
PRIVATE = {
    "D": [
        "return_review.csv",
        "discrepancies.csv",
        "extension.csv",
        "panel_links.csv",
        "transcription.csv",
    ],
    "E": ["camsol_local.csv"],
    "G": ["observed_windows.csv", "case_results.csv", "time_forward.csv"],
    "H": ["split_manifest.csv"],
}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(name):
    with (BASE / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def verify():
    data = read("D/return_review.csv")
    assert len(data) == 40 and sum(bool(r["post_composition_pct"]) for r in data) == 38
    assert sum(int(r["composition_usable"]) * int(r["recovery_usable"]) for r in data) == 37
    assert len(read("D/discrepancies.csv")) == 7 and len(read("D/extension.csv")) == 58
    assert len(read("D/source_review.csv")) == 16 and len(read("D/panel_links.csv")) == 42
    assert len(read("E/auxiliary_tasks.csv")) == 5 and len(read("E/camsol_local.csv")) == 51
    assert sha(BASE / "E/verified_public.json") == sha(BASE.parent / "ph_window/audit_public.json")
    assert Counter(r["status"] for r in read("G/case_results.csv")) == {
        "pass": 4,
        "fail": 8,
        "unknown": 3,
    }
    assert all(r["matched"] == "1" for r in read("G/case_results.csv"))
    replay = read("G/review_replay.csv")
    assert len(replay) == 55 and all(r["changed"] == "0" for r in replay)
    assert len(read("G/predictions.csv")) == 12 and len(read("G/time_forward.csv")) == 8
    assert len(read("H/identity.csv")) == 102
    assert len(read("H/split_manifest.csv")) == 8030
    for path, checksum in json.loads((BASE / "H/checks.json").read_text())["input_hashes"].items():
        assert sha(BASE / path) == checksum
    for task in CHECKS:
        folder = BASE / task
        files = {
            p.name: sha(p)
            for p in sorted(folder.iterdir())
            if p.is_file()
            and p.suffix in (".csv", ".json", ".py", ".md")
            and p.name != "handoff.json"
        }
        payload = dict(
            task=task,
            status="ready",
            as_of="2026-12-29",
            files=list(files),
            checks=CHECKS[task],
            open_items=LIMITS[task],
            local_only=PRIVATE[task],
            sha256=files,
        )
        (folder / "handoff.new").write_text(
            json.dumps(payload, ensure_ascii=False, indent=2) + "\n"
        )
        (folder / "handoff.new").replace(folder / "handoff.json")


if __name__ == "__main__":
    verify()
