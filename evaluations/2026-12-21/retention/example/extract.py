"""把已核验的历史预测整理成通用评测表。仅使用本地文件。"""

import argparse
import csv
import hashlib
import io
import math
from pathlib import Path

SHA256 = "477079de8d842a846a7ba1dc54a3164b68df9e7986d7112fdf0ac00f1afeaa4b"
COUNTS = {"PMC3299623": 7, "PMC3907472": 7, "PMC6659274": 3}
METHODS = {"no_change", "mean", "median", "tm_linear", "tm_median", "linear_lad", "log_lad"}
FIELDS = ("source", "panel", "endpoint", "unit", "item", "method", "observed", "predicted")


def extract(payload):
    digest = hashlib.sha256(payload).hexdigest()
    if digest != SHA256:
        raise ValueError(f"输入文件的 SHA-256 与指定版本不符，实际为 {digest}")
    panels = {source: {} for source in COUNTS}
    items = {source: {} for source in COUNTS}
    observed, seen, records = {}, {}, []
    for row in csv.DictReader(io.StringIO(payload.decode("utf-8-sig"), newline="")):
        source = row["pmcid"]
        if row["scheme"] != "source" or source not in COUNTS:
            continue
        panel = panels[source].setdefault(row["panel"], len(panels[source]) + 1)
        item = items[source].setdefault((panel, row["case_id"]), len(items[source]) + 1)
        key = source, panel, item
        method = row["model"]
        y, pred = row["observed"], row["predicted"]
        if not all(math.isfinite(float(x)) for x in (y, pred)):
            raise ValueError("观测或预测值非有限数")
        if observed.setdefault(key, y) != y or method in seen.setdefault(key, set()):
            raise ValueError("同一样品的观测值不一致或方法重复")
        seen[key].add(method)
        records.append((source, f"P{panel:02}", "log_half_life_ratio", "ln",
                        f"I{item:03}", method, y, pred))
    if any(len(panels[s]) != 1 or len(items[s]) != n for s, n in COUNTS.items()):
        raise ValueError("来源内的分组数或样品数与历史记录不符")
    if any(methods != METHODS for methods in seen.values()):
        raise ValueError("方法集合与历史记录不符")
    result = io.StringIO(newline="")
    writer = csv.writer(result, lineterminator="\n")
    writer.writerow(FIELDS)
    writer.writerows(records)
    return result.getvalue().encode("utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, metavar="INPUT.csv")
    parser.add_argument("output", type=Path, metavar="OUTPUT.csv")
    args = parser.parse_args()
    try:
        result = extract(args.input.read_bytes())
        if args.output.exists():
            if args.output.samefile(args.input) or args.output.read_bytes() != result:
                raise ValueError("输出路径已占用，请另选文件名")
        else:
            with args.output.open("xb") as target:
                target.write(result)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
