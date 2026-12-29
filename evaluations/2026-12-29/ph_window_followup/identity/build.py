"""Reconcile old identities with article-level decisions and selected original tables."""

import argparse
import csv
import hashlib
import json
import sqlite3
from collections import Counter, defaultdict
from pathlib import Path

from check_evidence import (
    DB,
    HASHES,
    HERE,
    KRON,
    LU,
    OKU,
    RUN,
    kron,
    lu,
    read,
    siegmund,
    track,
    verify_arms,
)

SIEG = "Siegmund_2025"
HONG = "Hong_2025"
OVA = "10.1002/pro.398"
YAM = "10.1074/jbc.M305926200"
FDA = "FDA-BLA-761072"
B = "10.1039/d4ob01289e"
C1 = "10.1271/bbb.67.830"
C2 = "10.3390/molecules22010034"
COMM = "10.1007/s11095-025-03825-3"
# Decisions from the reported materials and methods. No antibody strings or proprietary rows.
SOURCES = {
    SIEG: (
        "PMC12407640",
        "complete_construct",
        "Protein expression + Table 3 + SM1025 ¶27 + SM1024",
        "正文明确处理这些构型，补充说明将所有构型的完整序列明确指向另一附件，逐一复核链集合。"
        "共享 Fc，未核每批末端加工与糖型。",
    ),
    KRON: (
        "",
        "complete_product_backbone",
        "§4.1 + Figure S19 + mmc5",
        "正文指定唯一受测商品，S19 标明该商品轻重链，逐格复核全长与旧参考一致。"
        "未核批次加工、末端异质性和糖型。",
    ),
    LU: (
        "PMC6343770",
        "paired_variable_domains",
        "Expression + sequence workbook + S1/S2/S5A/S5B",
        "按名称、原表、读数回连实测重表达 IgG1，再双向核对两条可变区。"
        "药名只对应可变区，未给出完整恒定区与连接边界。",
    ),
    OKU: (
        "PMC13112020",
        "reported_construct",
        "Expression and purification + Protein concentration assay + Table S3",
        "原表区分两种实测构建。浓度试验保留含标签制备，"
        "SPR 专用追加标签和模拟输入均不能证明其完整实验链。",
    ),
    HONG: (
        "PMC12736099",
        "reported_material",
        "Materials + Table 1",
        "原文区分购入产品和内部制备材料，未提供逐样本的完整重轻链。",
    ),
    OVA: (
        "PMC2895244",
        "reported_construct",
        "Table I + RNA extraction, cloning and vector construction",
        "实测重组野生型与替换体对应表 I。可注释亲本与变化，缺受测表达产物的全部端点加工证据。",
    ),
    YAM: (
        "",
        "prepared_protein",
        "Fig. 1a/c + pp. 35525–35526",
        "原文定位鸡蛋蛋白 A1 制备物。"
        "旧成熟链按参考重建，后选晶体不能独立证明整个起始溶液的完整链。",
    ),
    FDA: (
        "",
        "product_lot_panel",
        "§3.2.R.3.2.3.1 and §3.2.R.3.3.3, printed pp. 97 and 108",
        "评审确认三产品主序列一致且分别有应力数据。未将每个应力批次逐一关联到完整链与末端异质性结果。",
    ),
    COMM: (
        "PMC11880144",
        "named_product",
        "Methods + Table I",
        "商业制剂经实测，旧表只取其中四项。商品名称与外部链参考不足以核对每个制剂的完整链。",
    ),
    "10.1016/j.jpba.2026.117716": (
        "",
        "study_sample",
        "§§2.1–2.2 + Table 4",
        "研究给出实测分子的内部代号与制剂组。不同配方沿用同一蛋白，未核完整链。",
    ),
    "10.1021/acsomega.1c06305": (
        "PMC8811765",
        "study_sample",
        "Materials and methods + Table S1",
        "作者明确描述重组双抗样本与补充表代号。未核完整链。",
    ),
    "10.1080/19420862.2018.1478646": (
        "PMC6152450",
        "study_sample",
        "Antibody panel + Tables S2/S4",
        "实测面板中的研究内抗体代号可追溯。个别 Fab 结构不能作为全抗体两条完整链。",
    ),
    "10.1080/19420862.2018.1504726": (
        "PMC6204805",
        "reported_construct",
        "Selected variants + Table 4",
        "表中编号回连作者复测的五个候选，未核完整链。",
    ),
    "10.1080/19420862.2024.2374607": (
        "PMC11225922",
        "study_sample",
        "Materials and methods + supplementary presentation",
        "作者区分四个抗体样品，补充表按样品报告。代号仅在本研究内有效。",
    ),
    "10.1186/s40643-024-00796-y": (
        "PMC11343937",
        "reported_construct",
        "Materials and methods + Figure 7A",
        "原文明确双抗构型与制备，组成结构域的商品亲本不能直接代表整个受测双抗。",
    ),
    "10.1371/journal.pone.0030295": (
        "PMC3260267",
        "study_sample",
        "Materials and methods + Table 2",
        "两种实测重组抗体按研究代号区分，靶点名称不能等同特定商品。",
    ),
    "WO2021126657A1": (
        "",
        "product_lot_panel",
        "§5.2.2 + Tables 9, 10, 12",
        "原文指定实际原液批次。一般性序列表述含可选形式，无法唯一确定该样本的完整末端。",
    ),
    C1: (
        "",
        "prepared_protein",
        "pp. 831–832 + Fig. 1",
        "三种起始制备同源，完整、预切与预去段分别保留，制备状态不可互换，未核各链段完整性。",
    ),
    C2: (
        "PMC6155906",
        "product_lot_panel",
        "§§3.1–3.2 + Table 3",
        "实验部分区分人源和牛源制剂、供应方与批号，未披露对应批次的完整链。",
    ),
    B: (
        "",
        "named_product",
        "Sample preparation + supplement S2 + Zenodo 13169259",
        "作者给出品种、脂质状态和产品号。同货号不同起始浓度分开，保留同亲本关联，未核完整制备链。",
    ),
}

EXTRA = {
    SIEG: "https://pmc-oa-opendata.s3.amazonaws.com/PMC12407640.1/KMAB_A_2553622_SM1025.docx",
    KRON: "https://ars.els-cdn.com/content/image/1-s2.0-S0141813026025419-mmc1.docx",
    B: "https://iris.uniroma1.it/bitstream/11573/1722304/1/DelGiudice_supplementare_An-albumin_2024.pdf",
    C1: "https://www.jstage.jst.go.jp/article/bbb/67/4/67_4_830/_pdf",
}


def source(study):
    pmcid, scope, where, reason = SOURCES[study]
    url = "https://doi.org/" + study
    if pmcid:
        url = "https://pmc.ncbi.nlm.nih.gov/articles/" + pmcid + "/"
    if study == FDA:
        url = "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2017/761072Orig1s000ChemR.pdf"
    if study.startswith("WO"):
        url = "https://patents.google.com/patent/" + study + "/en"
    return dict(
        source_url=url, attachment=EXTRA.get(study, ""), evidence=where, scope=scope, reason=reason
    )


def make_identity(study, material, label, config=""):
    """Only a verified article-to-full-chain link qualifies as chain."""
    proof = source(study)
    family = "IgG_related"
    alias = label
    if study in (OVA, YAM, C1):
        family = "P01012"
    if study == OKU:
        family = "Fc_gamma_RIIIa_PT"
    if study in (B, C2):
        family = "albumin_related"
    if study == HONG:
        alias = {"DENO": "denosumab (in-house)", "PEM": "pembrolizumab (BOC Sciences)"}[material]
    if study == KRON:
        alias = "Roche Herceptin SC (trastuzumab)"
    if study == FDA:
        alias = label + " (infliximab family)"
    if study == B:
        alias = (
            material
            + " "
            + {"HdT5": "A3782", "HdT10": "A3782", "BfT5": "05470", "HfT5": "A8763"}[config]
        )
    term = label.removeprefix("Lu2019_IgG1_").casefold()
    if study == HONG:
        term = alias.split()[0]
    name_group = term if study in (HONG, COMM, KRON, LU) else ""
    if study == FDA:
        name_group = "infliximab"
    if study in (B, C2):
        name_group = material
    if family in ("P01012", "Fc_gamma_RIIIa_PT"):
        name_group = family
    if study == SIEG:
        name_group = "Siegmund_Fc"
    full = study in (SIEG, KRON)
    return dict(
        study=study,
        material=material,
        configuration=config,
        identity="chain" if full else "entity",
        parent_group=family,
        alias=alias,
        alias_group=name_group,
        **proof,
        complete_author_chains=int(full),
        lot_specific_chain_verified=0,
        sequence_identity_gate="author_backbone_only" if full else "closed",
        independent_parent_confirmed=0,
        homology_status="shared_or_unresolved",
    )


def index_rows(ident, old_id, origin, unit):
    return dict(
        old_id=old_id,
        origin=origin,
        unit=unit,
        **{k: ident[k] for k in ("study", "material", "configuration", "identity", "parent_group")},
    )


def save(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def write_json(path, obj):
    path.write_text(
        json.dumps(obj, ensure_ascii=False, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )


def main(out):
    if not __debug__:
        raise RuntimeError("Assertions are required")
    out.mkdir(exist_ok=True, parents=True)
    a = read(RUN / "A/registry.csv")
    d = read(RUN / "D/return_review.csv")
    h = read(RUN / "H/identity.csv")
    manifest = {r["record_id"] for r in read(RUN / "H/split_manifest.csv")}
    track(HERE.parent / "protocol.md")
    db = sqlite3.connect(track(DB).resolve().as_uri() + "?mode=ro", uri=True)
    review = {LU: lu(a, db), SIEG: siegmund(d)}
    db.close()
    checks = {"S19": kron(), **verify_arms(a)}
    reg = defaultdict(list)
    for r in a + d:
        reg[r["study"], r["material"]].append(r)
    keys = [(r["study"], r["material"]) for r in h]
    assert set(keys) == set(reg) and len(keys) == len(set(keys)) == 102
    identity = []
    links = []
    for prior, key in zip(h, keys, strict=True):
        s, m = key
        subset = reg[key]
        labels = {r.get("material_label", m) for r in subset}
        assert len(labels) == 1
        row = make_identity(s, m, labels.pop())
        row["old_identity"] = prior["identity_level"]
        row["old_parent_id"] = prior["parent_id"]
        row["old_reference_id"] = prior["reference_id"]
        row["old_evidence"] = prior["evidence"]
        row["rights"] = subset[0].get("rights", subset[0].get("licence"))
        row["old_keys"] = len(subset)
        row["chain_roles"] = (
            subset[0].get("chain_headers", "") if s == SIEG else "HC|LC" if s == KRON else ""
        )
        if s in review:
            row["evidence"] += " / " + review[s][m]
        identity.append(row)
        for r in subset:
            if "record_id" in r:
                links.append(index_rows(row, r["record_id"], "A", "readout"))
            else:
                links.append(
                    index_rows(
                        row, r["reference_id"] + "@" + r["exposure_ph"], "D", "exposure_group"
                    )
                )
    assert len(links) == len(manifest) == 3977 and {m["old_id"] for m in links} == manifest
    checks["H_by_old_identity"] = Counter(r["old_identity"] for r in identity)
    checks["H_by_new_identity"] = Counter(r["identity"] for r in identity)
    checks["H_old_keys"] = Counter(r["origin"] + "_" + r["identity"] for r in links)
    checks["H_parent_group"] = Counter(r["parent_group"] for r in identity)
    assert checks["H_by_new_identity"] == {"chain": 16, "entity": 86}
    add = []
    b = [r for r in read(RUN / "B/recovery_stages.csv") if r["study"] == B]
    for config in sorted({r["trajectory_id"].split("_")[0] for r in b}):
        subset = [r for r in b if r["trajectory_id"].startswith(config + "_")]
        m = subset[0]["material"]
        assert all(r["material"] == m for r in subset)
        row = make_identity(B, m, m, config)
        row["source_layer"] = "B"
        row["old_keys"] = len(subset)
        add.append(row)
        links.extend(index_rows(row, r["record_id"], "B", "stage") for r in subset)
    c = read(RUN / "C/alkaline_readouts.csv")
    for candidate in (r for r in c if r["match_status"] == "new_condition_candidate"):
        s, m = candidate["study"], candidate["material"]
        subset = [r for r in c if (r["study"], r["material"]) == (s, m)]
        assert Counter(r["match_status"] for r in subset) == {
            "control": 1,
            "new_condition_candidate": 1,
        }
        row = make_identity(s, m, m)
        row["source_layer"] = "C"
        row["old_keys"] = len(subset)
        add.append(row)
        links.extend(index_rows(row, r["readout_id"], "C", r["match_status"]) for r in subset)
    assert all(r["identity"] == "entity" for r in add)
    assert len(add) == 9 and len(b) == 230
    assert len(links) == len({(r["origin"], r["old_id"]) for r in links}) == 4217
    assert set(r["study"] for r in identity + add) == set(SOURCES)
    checks["additional_by_layer"] = Counter(r["source_layer"] for r in add)
    checks["record_units"] = Counter(r["unit"] for r in links)
    checks["H_key_count"] = len(keys)
    checks["H_key_duplicates"] = len(keys) - len(set(keys))
    checks["H_unlinked_manifest_ids"] = len(manifest - {r["old_id"] for r in links})
    checks["new_readouts"] = 0
    checks["Lu_variable_pairs"] = len(review[LU])
    checks["Lu_matched_rows"] = sum(r["study"] == LU for r in a)
    checks["Siegmund_compositions"] = len(review[SIEG])
    checks["Lu_shared_name_only"] = len(
        {r["alias_group"] for r in identity if r["study"] == LU}
        & {r["alias_group"] for r in identity if r["study"] in (HONG, KRON, COMM)}
    )
    assert checks["Lu_shared_name_only"] == 4
    assert all(r["alias"] and r["evidence"] and r["reason"] for r in identity + add)
    save(out / "identity.csv", identity)
    save(out / "additional.csv", add)
    save(out / "record_links.csv", links)
    save(out / "sources.csv", [dict(study=s, **source(s)) for s in sorted(SOURCES)])
    write_json(out / "audit.json", dict(inputs=HASHES, checks=checks))
    code = ["build.py", "check_evidence.py", "README.md"]
    local = ["identity.csv", "additional.csv", "record_links.csv"]
    files = code + local + ["sources.csv", "audit.json"]
    digest = {
        fn: hashlib.sha256(((HERE if fn in code else out) / fn).read_bytes()).hexdigest()
        for fn in files
    }
    write_json(
        out / "handoff.json",
        dict(
            task="identity",
            status="ready",
            files=files,
            local_only=local,
            sha256=digest,
            checks=[
                "102 unique H keys, 3977 legacy records reconciled",
                "15 complete construct sets in SM1024 and one complete product in S19",
                "48 paired variable domains, 57 matching readouts in Lu",
                "12 matching S3 cells in Okuda and 3552 mmc5 cells in Kronsbein",
                "Five C candidate/control pairs, four B configurations",
            ],
            open_items=[
                "作者报告主链限构建层，批次加工与糖型未核。",
                "同源关系未排除，同组禁止跨折。",
                "身份不覆盖许可、观测资格或研究独立性。",
            ],
        ),
    )
    print(json.dumps(checks, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, default=HERE)
    main(p.parse_args().out)
