# 非酶蛋白酸碱耐受数据审查｜2026-12-29 复算说明

[四周并行计划与数据结论](../../../prd/alkali/ph_window_plan.md)是固定入口。本目录保存只读快照的派生统计、可核查的文献位置和两张回调表的数值。工作表未写回项目训练库。

[文件与单位](#files) · [复算](#run) · [来源与限制](#source)

<a id="files"></a>
## 哪些表可以直接用于数值回放？

| 文件 | 一行代表什么 | 使用边界 |
|---|---|---|
| [return.csv](return.csv) · [return.json](return.json) | 一组处理及回调后的质量读数。时间用小时，组分和回收为百分数，标准差沿用原文的百分点 | 唯一新整理的逐组原始结果数值表。按来源分别回放。先按许可、身份和方法审查，不能直接训练通用恢复模型 |
| [groups.csv](groups.csv) · [groups.json](groups.json) | 一组条件的读数个数，温度为 °C，时长为小时 | physical 和 chemical 为计数。207 组含 40 组 middle，保留 167 组进入两端统计。来源与筛选白名单见 [audit_groups.py](audit_groups.py) |
| [materials.csv](materials.csv) | 酸碱两档内一个来源的一个材料编号 | 统计 pH 档数与同 pH、同温度下最多有几个时长。没有假设配方和测量法一致 |
| [legacy.json](legacy.json) · [panels.json](panels.json) · [inventory.json](inventory.json) | 原库、补表和跨表覆盖审计 | 来源可重叠。原始表计数与清洗后候选数不能累加 |
| [local_sources.csv](local_sources.csv) | 历史资料目录及相对此文件的位置 | 仅标有具体备注的目录经过本轮针对性整理 |
| [primary/papers.csv](primary/papers.csv) · [primary/cells.csv](primary/cells.csv) · [primary/camsol.csv](primary/camsol.csv) | 文献表、数值所在行列或补表行号 | 行列自 1 开始，含表头，不展开合并单元格。原文中的零时点和共享参照需单独核对。未转录这些数值 |
| [audit_public.json](audit_public.json) | 公开数据复核和来源哈希 | 只保存统计，不导出外部单条蛋白信息。裂解液严格口径见 with_support_without_disputed_5_8 的 same_reference_min_two_unique_peptides 字段 |
| [queries.csv](queries.csv) · [leads.csv](leads.csv) · [screening.csv](screening.csv) | 原始检索式、去重题录、有 PMCID 且不匹配 V10 目录的题录 | 题名分组帮助排队。无 PMCID 的题录仍可通过原刊或机构附件补查。原始检索量与各主题去重后数量分别记录 |
| [workstreams.csv](workstreams.csv) | 一个工作方向 | 优先级、建议负责人、第一批资料、依赖、时间、文件名及验收要求 |

回调表的 reference_id 是共享基线编号，重复显示的基线值只计一次。tr 表示 XML 表格含表头的行号。post_delay_h 留空表示未核准回调至检测的准确间隔。chain_headers 只核对附件标题。表内保留原始读数，delta_rounding 标记原文差值舍入，above_100 标记回收率超百，insufficient_recovery 标记因低回收缺失的组分值。空标准差不代表零误差。

<a id="run"></a>
## 如何在不覆盖快照的情况下复算？

从项目根目录使用 Python 3.11 以上版本、DuckDB 和 curl。先复算本地部分。inventory.py 与 triage.py 读取本目录已保存的检索和归组快照。比较时输出写入临时目录。

```sh
d=evaluations/2026-12-29/ph_window
out=$(mktemp -d)
py=.venv/bin/python
"$py" "$d/audit_legacy.py" > "$out/legacy.json"
"$py" "$d/audit_panels.py" > "$out/panels.json"
"$py" "$d/audit_groups.py" "$out" > "$out/groups.json"
"$py" "$d/inventory.py" > "$out/inventory.json"
"$py" "$d/triage.py" "$out"
for file in legacy.json panels.json groups.csv groups.json inventory.json local_sources.csv screening.csv materials.csv
do
    diff -q "$d/$file" "$out/$file"
done
```

其余脚本会读取公开来源，数据库更新后请对照哈希和版本。audit_return.py 也可在输出目录后传入本地 PMC12736099 原文 XML。两项文献坐标脚本只记录原文位置。完整 DOCX 下载受限时，inspect_camsol.py 也接受该附件完整的 word/document.xml，并校验其哈希。重跑题录检索只写新目录，搜索索引随时间变化。

```sh
"$py" "$d/audit_return.py" "$out" > "$out/return.json"
"$py" "$d/audit_public.py" > "$out/audit_public.json"
"$py" "$d/primary/inspect_nonenzymes.py" --cache "$out/xml" > "$out/papers.csv"
"$py" "$d/primary/inspect_nonenzymes.py" --cache "$out/xml" --index > "$out/cells.csv"
curl -fSL https://pmc-oa-opendata.s3.amazonaws.com/PMC10025429.1/camsol_ph_si_r1_bbad004.docx -o "$out/camsol.docx"
"$py" "$d/primary/inspect_camsol.py" "$out/camsol.docx" > "$out/camsol.csv"
"$py" "$d/search.py" "$out/search"
```

<a id="source"></a>
## 来源和许可如何核对？

- 冻结 SQLite（本地路径 `outputs/alkali-mac-training/ephod-training/data/training.sqlite`） · V10 DuckDB（本地路径 `outputs/properties/v10/local/properties.duckdb`） · [ph_sec.csv](../../../properties/sources/v7_form/ph_sec.csv)。本项目本地路径依赖原工作树中的快照。
- [Siegmund 等，2025，表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12407640/#t0003)，CC BY-NC 4.0。[Hong 等，2025，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12736099/#pharmaceuticals-18-01846-t001)，CC BY 4.0。回调表转换了行列格式，加入基线编号、方法、质量和来源标志。
- [论文原表与许可索引](primary/papers.csv) · [CamSol 补充材料入口](https://pmc.ncbi.nlm.nih.gov/articles/PMC10025429/) · [公开数据地址及原文件哈希](audit_public.json)。能读取公开资料不代表已确认所有训练与再分发权利。
