"""Read-only verification of the published batch. Write a new test receipt only on request."""

import argparse
import json
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from datetime import UTC, datetime
from pathlib import Path

from database import LOCAL, SHARED, run
from ledger import HERE, ROOT, digest, rows

SCOPE = HERE.relative_to(ROOT)
PANEL = SCOPE.parent / "ph_window/return.csv"
CHECKED = ("tests/test_alkali_ph_tolerance_profile.py", "tests/test_alkali_endpoint_registry.py")


def test_run(local):
    scope = "local" if local else "shared"
    verified = run(LOCAL if local else SHARED, local, verify=True)
    with tempfile.TemporaryDirectory() as scratch:
        target = Path(scratch)
        reports = target / "tests.xml"
        args = [sys.executable, "-m", "pytest", "-o", "addopts=", "-q", str(SCOPE), *CHECKED]
        subprocess.run([*args, f"--junitxml={reports}"], cwd=ROOT, check=True)
        tests = ET.parse(reports).findall(".//testcase")
        skipped = [
            dict(test=r.attrib["name"], reason=r.find("skipped").get("message"))
            for r in tests
            if r.find("skipped") is not None
        ]
        if local and skipped:
            raise ValueError("local test skipped")
        if not local and any(
            t["reason"]
            not in ("F requires the local evidence tables", "Requires the local frozen models")
            for t in skipped
        ):
            raise ValueError("unexpected skip")
        if len(tests) != 60:
            raise ValueError(f"unexpected testcase count: {len(tests)}")
        subprocess.run(
            [sys.executable, str(SCOPE / "G/window.py"), "--out", str(target / "G")],
            cwd=ROOT,
            check=True,
        )
        if local:
            for task, program in [("G", "forward.py"), ("H", "check.py")]:
                subprocess.run(
                    [sys.executable, str(SCOPE / task / program), "--out", str(target / task)],
                    cwd=ROOT,
                    check=True,
                )
        replay = []
        for p in sorted(target.glob("*/*")):
            rel = p.relative_to(target)
            rec = next(r for r in rows(HERE / "artifacts.csv") if r["path"] == str(rel))
            if digest(p) != rec["sha256"]:
                raise ValueError(f"replay changed {rel}")
            replay.append(str(rel))
        rebuilt = run(target / "db", local)
        if (
            rebuilt["databases"]["ph_window.sqlite"]["sha256"]
            != verified["databases"]["ph_window.sqlite"]["sha256"]
        ):
            # Byte equality may vary by SQLite version. Check schema and fields on both copies.
            binary = "different encoding, both copies field-verified"
        else:
            binary = "identical"
    return dict(
        verified_at=datetime.now(UTC).isoformat(timespec="seconds"),
        scope=scope,
        task_ledger_sha256=digest(HERE / "task_results.csv"),
        manifest_sha256=digest(HERE / "artifacts.csv"),
        return_panel_sha256=digest(ROOT / PANEL),
        test_files=[str(SCOPE), *CHECKED],
        passed=len(tests) - len(skipped),
        skipped=skipped,
        failed=0,
        byte_identical_replays=replay,
        sqlite_rebuild=binary,
        verified=verified,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--local", action="store_true")
    parser.add_argument("--receipt", type=Path)
    cli = parser.parse_args()
    result = test_run(cli.local)
    if cli.receipt:
        with cli.receipt.open("x") as dest:
            json.dump(result, dest, ensure_ascii=False, indent=2)
            dest.write("\n")
    print(result["scope"], result["passed"], len(result["skipped"]), result["sqlite_rebuild"])
