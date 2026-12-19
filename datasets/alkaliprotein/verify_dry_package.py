"""Verify an unpacked dry study, including all CSV<->DuckDB fields. No network use."""

import csv
import json
import math
import sqlite3
import sys
from contextlib import closing
from hashlib import sha256
from html.parser import HTMLParser
from pathlib import Path


def check(passed, message):
    if not passed:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = set()
        self.hrefs = []

    def handle_starttag(self, tag, attrs):
        m = dict(attrs)
        if "id" in m:
            check(m["id"] not in self.ids, "duplicate id")
            self.ids.add(m["id"])
        if "href" in m:
            self.hrefs.append(m["href"])
        check("src" not in m or m["src"].startswith("data:"), "external resource")


def verify(folder):
    manifest = folder / "SHA256SUMS"
    members = {}
    for line in manifest.read_text().splitlines():
        code, name = line.split("  ", 1)
        fn = folder / name
        check(fn.resolve().is_relative_to(folder.resolve()) and not fn.is_symlink(), name)
        check(name not in members and digest(fn) == code, name)
        members[name] = code
    lp = json.loads((folder / "limits_check.json").read_text())
    check(lp["verifier_sha256"] == members["code/verify_dry_limits.py"], "LP code")
    check(lp["reference_sha256"] == members["limits.json"], "LP input")
    check(len(lp["checks"]) == 12 and lp["max_abs_diff_pp"] < 1e-10, "LP comparison")
    for name in ("report.html", "budget.html"):
        parser = Links()
        parser.feed((folder / name).read_text())
        for url in parser.hrefs:
            if url.startswith("#"):
                check(url[1:] in parser.ids, url)
            else:
                check(url.startswith("https://pmc.ncbi.nlm.nih.gov/") or url in members, url)
    info = json.loads((folder / "verification.json").read_text())
    for name, h in info["artifacts"].items():
        check(members.get(name) == h, name)
    check(
        members["protocol.md"] == next(v for k, v in info["inputs"].items() if k.endswith(".md")),
        "plan",
    )
    for name, h in info["analysis_code"].items():
        check(members.get("code/" + name) == h, name)
    with closing(
        sqlite3.connect((folder / "evidence.sqlite").resolve().as_uri() + "?mode=ro", uri=True)
    ) as db:
        check(db.execute("pragma integrity_check").fetchone() == ("ok",), "index")
        count = db.execute("select count(*),count(distinct record_key) from evidence").fetchone()
        check(count == (info["index_memberships"], info["unique_record_keys"]), "index count")
        check(
            {k: json.loads(v) for k, v in db.execute("select * from summary")}
            == json.loads((folder / "evidence_registry.json").read_text()),
            "summary",
        )
    tables = {}
    for name, n in info["tables"].items():
        with (folder / (name + ".csv")).open() as fp:
            rows = list(csv.DictReader(fp))
            check(n == len(rows), name)
            tables[name] = rows
    for r in tables["benchmark"]:
        check(bool(r["estimate"]) != bool(r["unavailable_reason"]), "null semantics")
        check(
            not r["estimate"] or (int(r["n"]) > 0 and math.isfinite(float(r["estimate"]))), "metric"
        )
    check(
        {int(d) for row in tables["stages"] for d in row["directions"].split(",")}
        == set(range(1, 11)),
        "directions",
    )
    check(len(tables["stages"]) == 8, "stages")
    print(f"OK    {len(members)} SHA-256 hashes, HTML, SQLite and CSV tables")
    try:
        import duckdb
    except ImportError:
        print("SKIP  Install DuckDB to verify the results database")
        return
    with duckdb.connect(str(folder / "benchmark.duckdb"), read_only=True) as db:
        for name, rows in tables.items():
            check(
                name
                in {"benchmark", "budget", "stages", "nuisance", "multiplicity", "sensitivity"},
                name,
            )
            cur = db.execute(f"select * from {name} order by rowid")
            columns = [col[0] for col in cur.description]
            check(columns == list(rows[0]), "schema")
            for row, values in zip(rows, cur.fetchall(), strict=True):
                for key, value in zip(columns, values, strict=True):
                    s = row[key]
                    if isinstance(value, float):
                        check(math.isclose(float(s), value, abs_tol=1e-12, rel_tol=0), key)
                    else:
                        check(s == ("" if value is None else str(value)), key)
        reports = db.execute("select * from reports").fetchall()
        check(len(reports) == len(info["artifacts"]), "section count")
        for k, v in reports:
            check(
                k + ".json" in info["artifacts"]
                and json.loads(v) == json.loads((folder / (k + ".json")).read_text()),
                k,
            )
        print(
            f"OK    DuckDB, {len(reports)} JSON sections and "
            f"{sum(len(r) for r in tables.values())} table rows"
        )


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent)
