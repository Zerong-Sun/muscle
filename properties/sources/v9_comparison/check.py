"""Read archival measurements and supplied scores; release only grouped correlations."""

import csv
import hashlib
import io
import math
import re
import statistics
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
if (ROOT / "outputs/properties/v9/work/selection/xlrd").is_dir():
    sys.path.append(str(ROOT / "outputs/properties/v9/work/selection"))
import xlrd  # noqa: E402

PM = "PMC7114132"
MANIFEST = HERE.parent / "v9_external/documents.csv"


def sources():
    with MANIFEST.open() as f:
        entries = [r for r in csv.DictReader(f) if r["pmcid"] == PM]
    out = {}
    for r in entries:
        path = ROOT / r["local_file"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != r["sha256"]:
            raise ValueError("Source hash mismatch")
        if path.name.endswith("002.zip"):
            out[2] = path
        if path.name.endswith("004.zip"):
            out[4] = path
    assert set(out) == {2, 4}
    return out


def rows(archive, key):
    text = archive.read(key).decode("utf-8-sig")
    return list(csv.DictReader(io.StringIO(text)))


def collect(pairs):
    scores = {}
    for key, v in pairs:
        if str(v).strip().lower() == "n/a":
            continue
        value = float(v)
        assert math.isfinite(value)
        if key in scores and scores[key] != value:
            raise ValueError("Ambiguous score")
        scores[key] = value
    return scores


def rank(values):
    # Midranks handle ties in T50 and in rounded external scores.
    return [sum(t < x for t in values) + (1 + values.count(x)) / 2 for x in values]


def evaluate():
    archives = sources()
    with zipfile.ZipFile(archives[2]) as z:
        final = rows(z, "SI2/data_finalized.csv")
        raw = rows(z, "SI2/raw_data/tm_t50.csv")
        earlier = rows(z, "SI2/raw_data/tm_t50.csv.original")
    assert len(raw) == len({r["Protein"] for r in raw}) == 59
    assert len(final) == len({r["protein"] for r in final}) == 52
    ids = {r["protein"] for r in final} - {"WT"}
    assert ids.issubset({r["Protein"] for r in raw}) and len(ids) == 51
    assert len({re.fullmatch("[A-Z]([0-9]+)[A-Z]", k)[1] for k in ids}) == 31
    aligned = {(r["csv"], r["wells"]): r for r in earlier}
    assert len(aligned) == len(earlier)
    for r in raw:
        if r["Protein"] not in ids:
            continue
        prev = aligned[(r["csv"], r["wells"])]
        assert r["t50"] == prev["t50"] and r["tm"] == prev["tm"]
        assert int(r["Protein"][1:-1]) - int(prev["Protein"][1:-1]) == 3
    tm = collect((r["protein"], r["mean Tm"]) for r in final)
    dtm = collect((r["protein"], r["mean dTm"]) for r in final)
    ddg = collect((r["protein"], r["mean ddG"]) for r in final)
    raw_tm = collect((r["Protein"], r["tm"]) for r in raw)
    t50 = collect((r["Protein"], r["t50"]) for r in raw)
    assert all(abs((tm[k] - tm["WT"]) - dtm[k]) < 1e-6 for k in ids)
    with zipfile.ZipFile(archives[4]) as z:
        ros = rows(z, "SI4/RosettaddG/51muts_ddg.csv")
        full = rows(z, "SI4/RosettaddG/finalRosetta_ddg_scores.csv")
        fold = rows(z, "SI4/FoldX/FoldxPSSM_mutantslist.csv")
        book = xlrd.open_workbook(file_contents=z.read("SI4/7stability_predictors.xls"))
    assert len(ros) == 51 and ids == {r["label"] for r in ros}
    assert len(full) == len(fold) == 129
    ros_values = collect((r["description"], r["total"]) for r in full)
    for r in ros:
        k = r["label"]
        assert float(r["total"]) == ros_values[k]
        assert abs(float(r["dtm ( C )"]) - dtm[k]) < 0.00051
    scores = {
        "Rosetta total": ros_values,
        "FoldX total energy": collect((r["Pdb"], r["total energy"]) for r in fold),
    }
    assert len(book.sheets()) == 7
    for sheet in book.sheets():
        pairs = [tuple(sheet.row_values(i)[:2]) for i in range(1, sheet.nrows)]
        assert len(pairs) == 129
        assert len(set(k for k, _ in pairs)) == (128 if sheet.name == "SDM ddg" else 129)
        scores[sheet.name] = collect(pairs)
    common = ids.intersection(*(set(d) for d in scores.values()))
    assert len(common) == 50
    report = []

    def add(source, name, target, measure, base, scope="measurement"):
        keys = sorted(base & set(source) & set(measure))
        x = [source[i] for i in keys]
        y = [measure[i] for i in keys]
        report.append(
            dict(
                pmcid=PM,
                scope=scope,
                source=name,
                endpoint=target,
                n=len(keys),
                pearson=round(statistics.correlation(x, y), 8),
                spearman=round(statistics.correlation(rank(x), rank(y)), 8),
            )
        )

    add(tm, "final_Tm", "raw_T50", t50, ids)
    add(raw_tm, "raw_tm", "raw_T50", t50, ids)
    add(dtm, "final_dTm", "final_ddG", ddg, ids)
    add(tm, "final_Tm", "raw_tm", raw_tm, ids)
    for scope, subset in [("available", ids), ("common", common)]:
        for label, v in scores.items():
            assert len(set(v) & ids) == (50 if label.startswith("Automute") else 51)
            for target, measure in [("final_dTm", dtm), ("raw_T50", t50), ("final_ddG", ddg)]:
                add(v, label, target, measure, subset, scope)
    delta = [abs(tm[i] - 273.15 - raw_tm[i]) for i in ids]
    print("median and max difference, degrees C", statistics.median(delta), max(delta))
    print("final reference Tm, degrees C", tm["WT"] - 273.15)
    print("measurement correlations", [(r["pearson"], r["spearman"]) for r in report[:4]])
    return report


if __name__ == "__main__":
    data = evaluate()
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(data[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
    target = HERE / "metrics.csv"
    if not target.exists():
        target.write_text(buf.getvalue(), encoding="utf-8")
    if target.read_bytes() != buf.getvalue().encode():
        raise ValueError("Changed metrics")
    print("Verified", len(data), "rows.")
