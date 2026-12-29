"""Checks that can run in a standalone checkout without licensed data."""

import importlib.util
import json
import shutil
import sqlite3
import sys
from contextlib import closing
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import database as db
from ledger import CARDS, HERE, TASKS, digest, rows


def test_public_roundtrip():
    db.run(db.SHARED, False, verify=True)


def test_public_rebuild(tmp_path):
    fresh = db.run(tmp_path, False)
    saved = json.loads((db.SHARED / "verification.json").read_text())
    a = fresh["databases"]["ph_window.sqlite"]
    b = saved["databases"]["ph_window.sqlite"]
    for key in ("rows_including_audits", "checks", "tables"):
        assert a[key] == b[key]


def test_reject_corruption(tmp_path):
    p = tmp_path / "copy.sqlite"
    shutil.copyfile(db.SHARED / "ph_window.sqlite", p)
    with closing(sqlite3.connect(p)) as con:
        con.execute("UPDATE task_results SET status='incorrect' WHERE task='A'")
        con.commit()
    with pytest.raises(ValueError, match="data task_results"):
        db.validate(p, False)


def test_manifest_and_cards():
    for k in TASKS:
        checklist = [
            line
            for line in (CARDS / f"{k}.md").read_text().splitlines()
            if line.startswith("- [ ] ")
        ]
        evidence = [r for r in rows(HERE / "acceptance.csv") if r["task"] == k]
        h = json.loads((HERE / k / "handoff.json").read_text())
        assert len(evidence) == len(checklist) > 0
        for i, e in enumerate(evidence, 1):
            assert e["criterion"] == f"{k}{i:02}"
            assert set(e["evidence"].split("|")) <= set(h["files"])
        assert h["status"] == "ready"


def test_panel_snapshot():
    hashes = json.loads((HERE / "A/audit.json").read_text())["input_sha256"]
    for p, sha in hashes.items():
        if "/ph_window/" in p:
            assert digest(db.ROOT / p) == sha


def test_overlap():
    sources = {r["study_key"]: r["scopes"] for r in rows(HERE / "source_reconciliation.csv")}
    assert sources["10.3390/ph18121846"] == "B|D原表"
    assert sources["10.1016/j.jpba.2026.117716"] == "A|C|D扩展"
    assert len([r for r in rows(HERE / "routed_leads.csv") if r["target"] == "D"]) == 5


def test_checked_source_not_replaced(tmp_path):
    spec = importlib.util.spec_from_file_location("window_checks", HERE / "G/window.py")
    w = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(w)
    panel = w.read(w.PANEL)
    p = next(r for r in panel if r["material"] == "DENO" and r["exposure_ph"] == "3.4")
    p["recovery_pct"] = "97.01"
    copy = tmp_path / "custom.csv"
    w.write(copy, panel)
    w.batch(copy, tmp_path)
    tests = [r for r in rows(tmp_path / "predictions.csv") if r["test_id"] == "H:DENO@3.4"]
    assert len(tests) == 2 and all(r["recovery_true"] == "97.01" for r in tests)
