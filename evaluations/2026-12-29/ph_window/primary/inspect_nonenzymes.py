"""Count selected published table cells, offline if PMC XML files already exist.

Usage: python3 inspect_nonenzymes.py --cache /tmp/pmc-xml > papers.csv
The program never writes article data to stdout, only metadata, counts, and hashes.
Selected endpoints and time points are explicit so that multiple fitted estimates
do not become independent cases. A 1-based coordinate counts every tr, including
headers, and every actual cell, ignoring column spans. No construct sequences.
"""

import argparse
import csv
import hashlib
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path


def text(element):
    return " ".join("".join(element.itertext()).split())


def read_table(pmc, n):
    file = cache / f"PMC{pmc}.xml"
    url = f"https://pmc-oa-opendata.s3.amazonaws.com/PMC{pmc}.1/PMC{pmc}.1.xml"
    if not file.is_file():
        body = subprocess.check_output(["curl", "-fsSL", "--max-time", "40", "--retry", "2", url])
        if not ET.fromstring(body).findall(".//table-wrap"):
            raise ValueError("Not an article")
        file.write_bytes(body)
    body = file.read_bytes()
    art = ET.fromstring(body)
    table = art.findall(".//table-wrap")[n - 1]
    cells = [[text(td) for td in tr] for tr in table.findall(".//tr")]
    doi = text(art.find(".//article-id[@pub-id-type='doi']"))
    title = text(art.find(".//article-title"))
    rights = re.search(
        r"https?://creativecommons.org/licenses/[a-z-]+/[.0-9]+/",
        text(art.find(".//license")),
    )
    source = f"https://pmc.ncbi.nlm.nih.gov/articles/PMC{pmc}/#{table.get('id')}"
    info = [
        pmc,
        doi,
        title,
        source,
        "T" + str(n),
        rights[0] if rights else "check original terms",
        url,
        hashlib.sha256(body).hexdigest(),
    ]
    return cells, info


def count(pmc, n, material, endpoint, pool, note, coords):
    rows, info = read_table(pmc, n)
    tests = []
    for i, j, identity in coords:
        cell = rows[i - 1][j - 1]
        if not re.match(r"^\d+(?:\.\d+)?(?:%| |±|$)", cell):
            raise ValueError([pmc, n, i, j, cell])
        tests.append(identity)
    if len(tests) != len({(i, j) for i, j, _ in coords}):
        raise ValueError("duplicate")
    sides = [tests.count(s) for s in ("acid", "base", "control")]
    assert sum(sides) == len(tests)
    if args.index:
        for i, j, identity in coords:
            writer.writerow([pmc, n, i, j, identity, material, endpoint, pool, info[3]])
    else:
        writer.writerow(info + [material, endpoint, pool, *sides, note])


def audit():
    count(
        2827033,
        1,
        "去辅基肌红蛋白",
        "圆二色谱复折叠可观测相速率",
        "acid_refolding",
        "表1b，酸性展开后回调至 pH 6，含共同野生型。速率不等于恢复比例。",
        [(i, 3, "acid") for i in (12, 13, 14)],
    )
    count(
        3143293,
        1,
        "去辅基肌红蛋白",
        "圆二色谱复折叠可观测相速率",
        "acid_refolding",
        "排除同表尿素参数，含共同野生型。",
        [(i, 3, "acid") for i in (3, 4, 5)],
    )
    count(
        4067146,
        2,
        "去辅基肌红蛋白",
        "荧光复折叠第一相速率",
        "acid_refolding",
        "仅 pH jump 两个区段中有值的第一相，排除尿素、第二相和重复光谱。与圆二色谱分开。",
        [(3, j, "acid") for j in (2, 3, 4)] + [(11, j, "acid") for j in (2, 4)],
    )
    count(
        3605742,
        4,
        "牛血清白蛋白",
        "α 螺旋比例",
        "in_situ",
        "pH 2 以天计，pH 9 以周计。含各自初值，处理前纯化及缓冲液不同，室温无精确值。",
        [(i, 2, "acid") for i in range(2, 9)] + [(i, 4, "base") for i in range(2, 11)],
    )
    count(
        6155906,
        3,
        "人和牛血清白蛋白",
        "α 螺旋比例",
        "ageing",
        "pH 9.2 储藏与未处理样本对照。复测环境另核，不作为同一材料在碱中和回调后成对观测。",
        [(2, 3, "control"), (3, 3, "base"), (4, 3, "control"), (5, 3, "base")],
    )
    for n in (3, 4, 5):
        count(
            6723850,
            n,
            "人血清白蛋白",
            "红外 α 螺旋比例",
            "no_ph",
            "表3至5分别标酸、酸、碱试剂，含零时刻。缺实测最终 pH，不能按试剂摩尔浓度替代。",
            [(i, 2, "base" if n == 5 else "acid") for i in range(2, 17)],
        )

    def food(pmc, name, notes, cells, end="α 螺旋比例"):
        count(pmc, 1, name, end, "food_mix", notes, cells)

    food(
        11545115,
        "花生蛋白组分",
        "回调后还经过透析、冻干。",
        [(2, j, "control" if j == 2 else "acid" if j < 6 else "base") for j in range(2, 9)],
    )
    food(
        9352455,
        "豌豆分离蛋白",
        "pH 转换组含一组单独处理及五组联合超声。其余为无 pH 转换参照。",
        [(i, j, "base" if j == 3 else "control") for i in range(3, 9) for j in (2, 3)],
    )
    food(
        13195590,
        "葵花籽蛋白",
        "一组单独转换，六组联合超声，处理顺序有别。",
        [(i, 2, "control" if i == 2 else "base") for i in range(2, 10)],
    )
    food(
        12810341,
        "豌豆提取物",
        "提取时已有 pH 变化。两组额外转换，含高压均质联合处理一组。",
        [(i, 2, "base" if i in (3, 5) else "control") for i in range(2, 6)],
    )
    a, _ = read_table(13512436, 1)
    food(
        13512436,
        "马铃薯与蛋清复合物",
        "三种超声顺序，各六个非中性条件，一组中性参照。",
        [
            (
                i,
                len(r) - 3,
                "acid" if float(r[-5]) < 7 else "base" if float(r[-5]) > 7 else "control",
            )
            for i, r in enumerate(a[1:], 2)
        ],
    )
    food(
        11396366,
        "甜瓜籽蛋白",
        "四组单独转换。另四组结合超声，回调细节需复核。",
        [(i, 2, "acid" if i <= 5 else "control" if i <= 7 else "base") for i in range(2, 12)],
    )
    food(
        9272034,
        "乳蛋白浓缩物、胶束酪蛋白、乳清分离物",
        "三种材料各五组超声联合碱处理，回调后测定。",
        [
            (i, j, "control" if i == 2 else "base")
            for i in range(2, 8)
            for j in range(3 if i == 2 else 2, 6 if i == 2 else 5)
        ],
        "溶解性指数",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", required=True, type=Path)
    cli.add_argument("--index", action="store_true", help="List audited source coordinates")
    args = cli.parse_args()
    cache = args.cache
    cache.mkdir(parents=True, exist_ok=True)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        (
            "pmcid table tr_1based cell_1based type material endpoint pool source"
            if args.index
            else "pmcid doi title source table terms xml sha256 material endpoint "
            "pool acid alkaline comparators notes"
        ).split()
    )
    audit()
