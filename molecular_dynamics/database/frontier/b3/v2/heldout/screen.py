"""Recreate the single-entry eligibility screen from legacy PDB downloads."""

import csv
import hashlib
import io
import itertools
import sys
import tarfile
from pathlib import Path

import numpy as np
from judge import squared_errors
from prepare import source_file

HERE = Path(__file__).resolve().parent


def traces(lines):
    model = 1
    records = {}
    for line in lines:
        if line.startswith("MODEL "):
            model = int(line[6:])
        if model > 2:
            break
        if line.startswith("ATOM  ") and line[12:16] == " CA " and line[16] in " A":
            key = (model, line[21])
            idx, xyz = records.setdefault(key, ([], []))
            idx.append((int(line[22:26]), line[26], line[17:20]))
            xyz.append([float(line[i : i + 8]) / 10.0 for i in (30, 38, 46)])
    return {k: (idx, np.array(xyz)) for k, (idx, xyz) in records.items() if len(idx) >= 25}


def compare(x, y):
    idx, a = x
    ids, b = y
    if idx != ids:
        return "mapping", None
    if any(i[1] != " " for i in idx) or np.any(np.diff([i[0] for i in idx]) != 1):
        return "gap", None
    spacing = np.concatenate([np.linalg.norm(np.diff(z, axis=0), axis=1) for z in (a, b)])
    if spacing.min() < 0.28 or spacing.max() > 0.40:
        return "spacing", None
    d = np.sqrt(squared_errors(a[None], b)[0])
    rmsd = np.sqrt((d**2).mean())
    moving = int((d >= 0.15).sum())
    if 0.09 <= rmsd <= 0.30 and moving >= 4:
        status = "positive"
    elif rmsd <= 0.03 and d.max() < 0.10:
        status = "control"
    else:
        status = "outside"
    return status, (rmsd, d.max(), moving)


REASONS = {
    "single": "合格长度的链或模型不足两条",
    "mapping": "残基编号或序列不匹配，或长度差超过 8 位",
    "gap": "存在编号跳跃、插码或重复，当前读取规则不接受",
    "spacing": "相邻 Cα 间距超出 0.28–0.40 nm",
    "outside": "不符合构象题或近同态对照的几何范围",
}

SPECIAL = {
    "1LBI": "与首轮部分题目同属 SCOPe 的 L-阿拉伯糖结合蛋白样家族",
    "1LBG": "与首轮部分题目同属 SCOPe 的 L-阿拉伯糖结合蛋白样家族",
    "1TLF": "与首轮部分题目同属 SCOPe 的 L-阿拉伯糖结合蛋白样家族",
    "1G7A": "孤立胰岛素 B 链会丢失与 A 链间的共价连接",
    "1G7B": "孤立胰岛素 B 链会丢失与 A 链间的共价连接",
    "1ZNJ": "孤立胰岛素 B 链会丢失与 A 链间的共价连接",
    "1G7D": "偏移至少 0.15 nm 的位置全在末尾十位，按链端反例排除",
    "4W6Z": "同蛋白保留 5ENV，该条目的不同链有不同的辅酶记录",
    "1A3N": "同蛋白保留 2HHB，后者所用两链均完整",
    "1X1X": "未选作对照，优先保留同源装配体或同种亚基的对照",
    "1GRL": "链长超过 500，已有较短近同态对照",
    "1OEL": "链长超过 500，已有较短近同态对照",
}


def pair_rows(pdb, raw, selected):
    records = traces(raw.decode("ascii").splitlines())
    for p, q in itertools.combinations(records, 2):
        if p[0] != q[0] and p[1] != q[1]:
            continue
        if len(records[p][0]) > len(records[q][0]):
            p, q = q, p
        a = f"{p[1]}{p[0]}"
        b = f"{q[1]}{q[0]}"
        x = records[p]
        ids, y = records[q]
        # The shorter observed chain must fit in a continuous span of the longer one.
        extra = len(ids) - len(x[0])
        if extra <= 8 and x[0][0] in ids:
            start = ids.index(x[0][0])
            ids = ids[start : start + len(x[0])]
            y = y[start : start + len(x[0])]
        status, values = compare(x, (ids, y))
        case = selected.get((pdb, a, b), "")
        if case:
            assert status == case["expected"]
            np.testing.assert_array_equal(x[1], np.load(HERE / "public" / (case["case"] + ".npy")))
            np.testing.assert_array_equal(y, np.load(HERE / "sealed" / (case["case"] + ".npy")))
            why = "入选 " + case["case"]
        elif status in REASONS:
            why = REASONS[status]
        elif pdb in SPECIAL:
            why = SPECIAL[pdb]
        elif any(key[0] == pdb for key in selected):
            why = "同条目只取一对，避免重复计数"
        else:
            why = "待核实"
        measurements = [f"{values[0]:.6f}", f"{values[1]:.6f}", values[2]] if values else [""] * 3
        yield [pdb, a, b, len(x[0]), extra, status, *measurements, why]


def run(source=None, all_entries=False, compact=False):
    fragments = {}
    if compact:
        with tarfile.open(HERE / "sealed/screen.tar.gz", "r:gz") as archive:
            for key in archive:
                fragments[key.name] = archive.extractfile(key).read()
    with (HERE / "cases.csv").open() as f:
        selected = {(r["pdb"], r["start"], r["target"]): r for r in csv.DictReader(f)}
    result = io.StringIO()
    out = csv.writer(result, lineterminator="\n")
    out.writerow(
        ["pdb", "A", "B", "n_ca", "extra_in_b", "class", "rmsd_nm", "max_nm", "moving", "decision"]
    )
    chosen = 0
    with (HERE / "inventory.csv").open() as handle:
        for entry in csv.DictReader(handle):
            pdb = entry["pdb"]
            if not all_entries and not any(k[0] == pdb for k in selected):
                continue
            if compact:
                raw = fragments[pdb + ".pdb"]
                if hashlib.sha256(raw).hexdigest() != entry["screen_sha256"]:
                    raise ValueError("changed trace: " + pdb)
            else:
                raw = source_file(source, entry)
            rows = list(pair_rows(pdb, raw, selected))
            chosen += sum(r[-1].startswith("入选 ") for r in rows)
            out.writerows(rows or [[pdb, "", "", "", "", "single", "", "", "", REASONS["single"]]])
    if chosen != len(selected):
        raise ValueError("selected cases missing")
    return result.getvalue()


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="include rejected entries")
    parser.add_argument("--source", type=Path, help="PDB files, default download by source URL")
    parser.add_argument("--compact", action="store_true", help="read offline C-alpha records")
    args = parser.parse_args()
    if args.compact and args.source:
        parser.error("choose compact records or full PDB files")
    sys.stdout.write(run(args.source, args.all, args.compact))
