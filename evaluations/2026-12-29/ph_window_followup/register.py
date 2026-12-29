"""Lock the inclusion list before building either query database."""

import json
from pathlib import Path

from linkage import HERE, KEYS, read, save, sha, verify

LOCAL = {"results/" + name + ".csv" for name in ("evidence", "membership", "group_checks")}
ROOT_FILES = """protocol.md exchange.csv tasks.csv checks.csv linkage.py merge.py isolation.py
register.py database_followup.py test_followup.py""".split()
RESULTS = """artificial_checks.csv counts.csv dedup_sources.csv independence.csv integration.json
admission.csv reclassified.csv routed.csv f_triage.csv""".split()


def inventory():
    private = set(LOCAL)
    files = set(ROOT_FILES) | private | {"results/" + f for f in RESULTS}
    for name in KEYS:
        path = name + "/handoff.json"
        h = json.loads((HERE / path).read_text())
        verify(h["task"] == name and h["status"] == "ready", path)
        verify(set(h["local_only"]) < set(h["files"]) == set(h["sha256"]), path)
        files.add(path)
        for f in h["files"]:
            verify(Path(f).name == f, "relative handoff name")
            sub = name + "/" + f
            files.add(sub)
            if f in h["local_only"]:
                private.add(sub)
    return {s: "local" if s in private else "shared" for s in sorted(files)}


def manifest(full):
    mapping = inventory()
    rows = read(HERE / "manifest.csv")
    verify(list(mapping.items()) == [(r["path"], r["scope"]) for r in rows], "manifest contents")
    for r in rows:
        if r["scope"] == "shared" or full:
            verify(sha(HERE / r["path"]) == r["sha256"], "checksum: " + r["path"])
        if "/" in r["path"]:
            part, f = r["path"].split("/")
            if part in KEYS and f != "handoff.json":
                handoff = json.loads((HERE / part / "handoff.json").read_text())
                verify(handoff["sha256"][f] == r["sha256"], "handoff: " + r["path"])
    return rows


def table_name(rel):
    p = Path(rel)
    if rel == "exchange.csv" or p.suffix != ".csv":
        return ""
    return "p2_" + ("" if p.parent.name in ("results", "") else p.parent.name + "_") + p.stem


def write():
    records = []
    ignored = []
    for path, scope in inventory().items():
        table = table_name(path)
        size = len(read(HERE / path)) if table else ""
        if scope == "local":
            ignored.append("/" + path)
        records.append(
            dict(path=path, scope=scope, sha256=sha(HERE / path), table_name=table, rows=size)
        )
    for r in read(HERE / "checks.csv"):
        verify(
            r["source"] in inventory() or r["source"] == "archive/verification.json", r["source"]
        )
    save(HERE / "manifest.csv", records)
    (HERE / ".gitignore").write_text("\n".join(ignored + ["__pycache__/", "*.pyc", ""]))
    manifest(True)


if __name__ == "__main__":
    write()
