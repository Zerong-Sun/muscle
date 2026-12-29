"""Rebuild a scoped evidence audit. Refuse to create complete-profile labels by imputation."""

import csv
import json
import sqlite3
from collections import Counter, defaultdict

import duckdb
from harvest import HOME, B, read, write

ROOT = HOME.parents[3]
sources = {r["code"]: r for r in read(HOME / "sources.csv")}
obs = []


def minutes(value):
    return format(float(value) / 60, ".12g") if value else ""


def add(
    k,
    loc,
    material,
    parent,
    arm,
    context,
    stage,
    method,
    endpoint,
    denom,
    unit,
    value,
    quality,
    reason,
    *,
    ph="",
    hours="",
    temp="",
    ret="",
    delay="",
    ref="",
    old="",
):
    sid = f"R2-{len(obs) + 1:03d}"
    s = sources[k]
    obs.append(
        dict(
            record_id=sid,
            study=s["study"],
            pmcid=s["pmcid"],
            locator=loc,
            material=material,
            parent_group=parent,
            identity="entity",
            arm=arm,
            stage=stage,
            ph=ph,
            hours=hours,
            temp_c=temp,
            return_ph=ret,
            delay_h=delay,
            method=method,
            endpoint=endpoint,
            denominator=denom,
            unit=unit,
            value=value,
            quality=quality,
            reference_id=ref,
            context_id="R2-" + context,
            old_id=old,
            rights=s["rights"],
            reason=reason,
        )
    )
    return sid


def old_arms():
    old = read(B / "recovery_stages.csv")
    sk = [p for p in read(B / "recovery_pairs.csv") if p["status"] == "reported_design_only"]
    assert len(sk) == 18 and all(p["quant_gaps"] == "baseline|during|return" for p in sk)
    old_index = {r["record_id"]: r for r in old}
    assert all(
        old_index[p[i]]["kind"] == "caption_only"
        for p in sk
        for i in ("baseline_id", "during_id", "returned_id")
    )
    write(
        "skamris_review.csv",
        [
            dict(
                old_pair=p["pair_id"],
                old_context=p["trajectory_id"],
                delay_h=p["post_delay_h"],
                status="unresolved",
                reason="图注仅核到归一化与时间安排，原图读数和同一分装未核实",
            )
            for p in sk
        ],
    )
    album = read(HOME / "albumin_audit.csv")
    refs = {}
    for r in sorted(album, key=lambda r: not r["arm"].endswith("_stock")):
        if r["matrix"] == "time_course" and "source_commented" in r["flag"]:
            continue
        arm = r["arm"]
        loc = r["file"] + " data line " + r["line"] + " cols 1,2,4,5"
        stock = arm.endswith("_stock")
        st = "baseline" if stock else "other"
        if r["matrix"] == "static_hcl":
            if r["flag"]:
                continue
            st = "during"
            oid = ""
            reason = "固定酸对照，无回调。源表时间字段未证实为处理时长。对照 pH 冲突。"
        else:
            (prev,) = [
                x
                for x in old
                if x["source_id"] == "DEL"
                and x["endpoint"] == "Rg"
                and x["trajectory_id"] == arm
                and x["source_locator"].split(" cols")[0] == loc.split(" cols")[0]
            ]
            assert (
                prev["value"],
                prev["reported_ph"],
                prev["elapsed_min"],
                prev["time_or_assembly_flag"],
            ) == (r["rg_nm"], r["ph"], r["minutes"], r["flag"])
            oid = prev["record_id"]
            loc = prev["source_locator"]
            reason = "原液外参，未核同份" if stock else "连续 pH，非固定回调。" + r["flag"]
        material = "BSA" if arm.startswith("Bf") else "HSA"
        rid = add(
            "DEL",
            loc,
            material,
            "serum_albumin",
            arm,
            arm,
            st,
            "SAXS Guinier",
            "Rg",
            "半径，无分数分母",
            "nm",
            r["rg_nm"],
            "exact",
            reason,
            ph=r["ph"] if st != "other" else "",
            temp=25,
            old=oid,
            ref=refs[arm.split("_")[0]] if st == "other" else "",
        )
        if stock:
            refs[arm.split("_")[0]] = rid
    assert len(refs) == 4
    assert sum(bool(r["old_id"]) for r in obs) == 95
    assert len(obs) == 99


def manual():
    refs = {}
    for r in read(HOME / "manual.csv") + read(HOME / "digitization.csv"):
        c = r["code"]
        a = r["arm"]
        stage = r["stage"]
        context = c
        ret = r["returned"]
        delay = minutes(r["delay_min"])
        ref = ""
        if c == "GFP":
            material, parent, method = "purified GFP", "GFP", "fluorescence"
            denom = "pmol GFP" if stage == "returned" else "酸中定性"
            reason = "无伴侣组。室温未给数值，图示变化量。没有原生基线。"
        elif c == "HUA":
            material, parent, method = a, "GFP", "fluorescence"
            context += "-" + a
            denom = "同构建天然态荧光"
            reason = "同一条合并陈述。图 9 不同孵育时间。"
            delay = ""  # upper time bound only
        elif c == "TTR":
            material, parent, method = "WT TTR", "TTR", "AFM"
            denom = dict(
                native="原生颗粒分布众数", protofibrils="原纤维节点", disassembly="回调后形貌亚群"
            )[a]
            reason = "预聚集体解聚。取样和统计颗粒群变化。回调后室温，观察前另有稀释。"
        elif c == "AFM":
            material, parent, method = "equine apoferritin on mica", "equine_apoferritin", "AFM"
            denom = "视野内当次可见颗粒"
            reason = "材料层。更换介质多步回调，无各步时长，颗粒重排。"
            if stage != "baseline":
                ref = refs[context]
        elif c == "ACP":
            material, parent, method = (
                "horse spleen apoferritin batch 2",
                "equine_apoferritin",
                "DLS",
            )
            denom = "各组体积加权分布主峰"
            context += "-" + a
            reason = "材料层。直接配制组为平行参照。无 DLS 回调数据。"
            if stage != "baseline":
                ref = refs[context]
        else:
            raise ValueError(c)
        if r.get("x"):
            v = round((float(r["zero"]) - float(r["y"])) * float(r["per_px"]), 3)
            error = float(r["tol_px"]) * float(r["per_px"])
            reason += f"人工像素误差约 ±{error:.3g} {r['unit']}。"
            quality = "estimate"
        else:
            v = r["value"]
            quality = r["quality"]
            reason += r["note"] + r["source_error"]
        sid = add(
            c,
            r["locator"],
            material,
            parent,
            a,
            context,
            stage,
            method,
            r["endpoint"],
            denom,
            r["unit"],
            v,
            quality,
            reason,
            ph=r["ph"],
            hours=minutes(r["minutes"]),
            temp=r["temp"],
            ret=ret,
            delay=delay,
            ref=ref,
        )
        if stage == "baseline":
            refs[context] = sid


def old_hits():
    keys = {
        alias.lower(): code
        for code, src in sources.items()
        for alias in [src["study"], src["pmcid"], src["pmcid"].removeprefix("PMC"), src["pmid"]]
        if alias
    }
    keys.update({"10.5281/zenodo.13169259": "DEL", "10.3929/ethz-b-000391914": "ACP"})
    hits = Counter()

    def scan(db, name, tables):
        for t, fields in tables.items():
            if not fields:
                continue
            expr = ",".join(f'"{k}"' for k in fields)
            for row in db.execute(f'SELECT DISTINCT {expr} FROM "{t}"').fetchall():
                seen = set()
                for value in row:
                    if not value:
                        continue
                    item = str(value).lower().strip().rstrip("/")
                    if item in keys:
                        seen.add(keys[item])
                    if "/" in item:
                        for k, c in keys.items():
                            if ("/" in k or k.startswith("pmc")) and k in item:
                                seen.add(c)
                for c in seen:
                    hits[(name, t, c)] += 1

    for name, path in [
        ("old_AF", "outputs/properties/ph_window/2026-12-29/ph_window.sqlite"),
        ("training", "outputs/alkali-mac-training/ephod-training/data/training.sqlite"),
    ]:
        db = sqlite3.connect((ROOT / path).as_uri() + "?mode=ro&immutable=1", uri=True)
        fields = {
            "pmid",
            "pmcid",
            "doi",
            "study",
            "study_id",
            "source",
            "source_url",
            "source_urls_json",
            "matched_doi",
            "matched_pmcid",
        }
        tables = {
            t: [c[1] for c in db.execute(f'pragma table_info("{t}")') if c[1] in fields]
            for (t,) in db.execute("select name from sqlite_master where type='table'")
            if name == "training" or t[:2] in {k + "_" for k in "abcdef"}
        }
        scan(db, name, tables)
        db.close()
    db = duckdb.connect(
        str(ROOT / "outputs/properties/v10/local/properties.duckdb"), read_only=True
    )
    tables = defaultdict(list)
    for t, col in db.execute(
        "select table_name,column_name from information_schema.columns "
        "where column_name in ('doi','pmid','pmcid')"
    ).fetchall():
        tables[t].append(col)
    scan(db, "v10", tables)
    db.close()
    write(
        "source_overlap.csv",
        [
            dict(database=n, table=t, source=k, matched_keys=count)
            for (n, t, k), count in sorted(hits.items())
        ],
    )


def main():
    old_arms()
    manual()
    fields = next(
        csv.reader((HOME.parent / "exchange.csv").read_text(encoding="utf-8-sig").splitlines())
    )
    assert list(obs[0]) == fields
    idx = {r["record_id"]: r for r in obs}
    assert len(idx) == len(obs) == 149
    sig = set()
    for r in obs:
        key = tuple(
            r[k]
            for k in (
                "study",
                "locator",
                "material",
                "arm",
                "stage",
                "method",
                "endpoint",
                "reference_id",
                "denominator",
                "delay_h",
            )
        )
        assert key not in sig
        sig.add(key)
        if r["reference_id"]:
            b = idx[r["reference_id"]]
            assert b["stage"] == "baseline" and all(
                r[k] == b[k] for k in ("study", "material", "endpoint", "method", "unit")
            )
        assert (r["value"] == "") == (r["quality"] == "qualitative")
    new = [r for r in obs if not r["old_id"]]
    groups = defaultdict(list)
    for r in obs:
        groups[r["context_id"]].append(r)
    eligible = []
    rows = []
    for name, rs in groups.items():
        sel = [
            r
            for r in rs
            if r["stage"] in ("during", "returned")
            and r["quality"] == "exact"
            and r["rights"] == "open"
            and r["ph"]
            and r["hours"]
            and r["temp_c"]
            and r["reference_id"]
        ]
        if any(r["stage"] == "during" for r in sel) and any(
            r["stage"] == "returned" and r["delay_h"] and r["return_ph"] for r in sel
        ):
            eligible.append(name)
        rows.append(
            dict(
                context_id=name,
                study=rs[0]["study"],
                material=rs[0]["material"],
                ids="|".join(x["record_id"] for x in rs),
                baseline_ids="|".join(sorted({x["reference_id"] for x in rs if x["reference_id"]})),
                stages="|".join(sorted({r["stage"] for r in rs})),
                n_new=sum(not r["old_id"] for r in rs),
                candidate=int(name in eligible),
                reason=next(
                    s["decision"] for s in sources.values() if s["study"] == rs[0]["study"]
                ),
            )
        )
    assert not eligible
    aux = read(HOME / "aux_profiles.csv")
    assert Counter(r["endpoint"] for r in aux) == {"frozen_fraction": 411, "volume_fraction": 276}
    assert sum(bool(r["flag"]) for r in aux) == 4
    write("observations.csv", obs)
    write("groups.csv", rows)
    old_hits()
    summary = dict(
        studies_reviewed=len(sources),
        exchange_rows=len(obs),
        contexts=len(groups),
        old=len(obs) - len(new),
        new=len(new),
        new_quality=Counter(r["quality"] for r in new),
        new_stage=Counter(r["stage"] for r in new),
        new_studies=Counter(r["study"] for r in new),
        eligible=len(eligible),
        aux_profiles=len(aux),
        nonmonotone_means=4,
        skamris_unresolved=18,
    )
    print(summary)
    (HOME / "audit.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main()
