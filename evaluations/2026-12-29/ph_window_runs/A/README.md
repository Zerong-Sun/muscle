# A　非酶蛋白损伤主表已复核，严格时间诊断限于 12 个浓度读数

2026-12-29，Muscle 本地审查。15 个来源的 167 个酸碱条件组可追到 3,937 个物理或化学读数。首版只合并原有快照。相同方法且身份和阶段可核的重复条件集中于两项研究。其中只有 Okuda 两种材料在相同 pH 和温度下可组成至少三个正时点的浓度序列。此处“可评测”只限同一材料的时间诊断，未验证对未知蛋白的预测。

[统计范围](#scope) · [核重](#duplicates) · [验收与交接](#checks) · [来源](#refs)

<a id="scope"></a>
## 同法筛选和移除单项研究后还剩多少？

下表据 [audit.json](audit.json) 复算。全量限于首轮白名单内 pH、温度和正暴露时长齐备的定量点。酸侧 pH ≤ 6，碱侧 pH ≥ 8。材料按“来源和研究内编号”计数。同法和评测的具体条件见[字段说明](schema.md#gate)。

| 范围与单位 | 全量 | 酸碱两档 | 同法可比 | 可评测 |
|---|---:|---:|---:|---:|
| 读数 | 5,229 | 3,937 | 3,564 | 12 |
| 处理组 | 207 | 167 | 60 | 12 |
| 研究内材料 | 86 | 85 | 3 | 2 |
| 来源 | 15 | 15 | 2 | 1 |
| 去除 Kronsbein 后的读数 | 493 | 385 | 12 | 12 |
| 去除后处理组 | 143 | 119 | 12 | 12 |
| 去除后材料 | 85 | 84 | 2 | 2 |
| 去除后来源 | 14 | 14 | 1 | 1 |

[冻结审计](../../ph_window/legacy.json)中 3,942 条原观测经端点登记选取 257 条物理化学证据，非酶家族保留 231 条，数值条件齐备的点有 157 条。排除 18 条电荷代理值后，有 139 条进入本次两档。V10 的 3,752 条及 Okuda、B-Body 补表的 46 条构成其余 3,798 条。冻结准入标志不沿用。完整数据另有 40 个中间档组、1,292 个数值。共享对照计一次。室温条件不转成固定数值，功能和电荷留在辅助表。

<a id="duplicates"></a>
## 哪些原始资料已经重复？

[处置记录（本地）](../artifacts.csv)按源行定位。Yan 的 60 项处理及 14 项唯一对照全部匹配，净增 0。另有 24 个未测单元格。Çelik 有 3 项原研制剂读数已匹配，5 项仅有室温资料，4 个对照交 D 区分。Kronsbein 的 64 组共 4,800 个原表数值及字符串（含功能）与本地转录和 V10 对齐。Dostarlimab 同专利家族的两张补表与 V10 匹配 123 个单元格，保留原有数值、未检出和界限语义。NISTmAb 的 9 行与 Zirabev 的 36 行仅记来源和排除原因。处置表同时记录多次转录及非目标行，不能与主表相加。

<a id="checks"></a>
## 验收与复算

两个只读源库及输入文件的摘要在复算前后不变。原审计的 8 个输出逐字节相同。207 组按完整条件键逐域比对，差异 0。酸档 62 组、碱档 105 组。物理 194 条，化学 3,743 条，64 组同时有两类。主表和辅助表合计 5,950 个记录编号及源行键均唯一。[单 pH 清单](single_ph.csv)有 80 个材料，[同 pH 同温多时长清单](multi_time.csv)有 13 个。两次独立重建的 7 份 CSV 和审计 JSON 均逐字节一致。

项目根目录下用 Python 3.11 以上版本和 DuckDB 复算。临时输出与源表隔离。缺少本地输入时先依据 [audit.json](audit.json) 核对原文件和版本。脚本只接受 A 下的新输出目录。

```sh
a=evaluations/2026-12-29/ph_window_runs/A
t=$(mktemp -d "$a/.verify.XXXXXX")
.venv/bin/python -B "$a/build.py" "$t/first"
.venv/bin/python -B "$a/build.py" "$t/second"
diff -qr "$t/first" "$t/second"
for f in "$t/first"/*
do
    diff -q "$f" "$a/$(basename "$f")"
done
```

交 G 和 H 的 [registry.csv（本地）](../artifacts.csv) 是逐读数主表，[coverage.csv](coverage.csv) 是 85 个研究内材料的覆盖。另有 [support.csv（本地）](../artifacts.csv) 保留 2,013 条中间档、对照、资料不足与非主任务证据。D 的两篇回调面板未在本次主表中重复吸收，B、C、D、E、F 新资料应按原表行和共享基线复核后另行发布。对未知亲本、同一分装、复测间隔或使用权仍待核的条目，保留原缺口。**主表、辅助表、逐项示例和处置表仅留本地**，含非商业或禁止改编条款及未核许可。不能由原文公开访问推断可公开分发。

<a id="refs"></a>
## 原始入口

[任务书](../../../../prd/alkali/ph_window_tasks/A.md) · [原条件表](../../ph_window/groups.csv) · [原覆盖表](../../ph_window/materials.csv) · [补表复核](../../ph_window/panels.json) · [数据库与附件摘要](audit.json) · [取数脚本](collect.py) · [核对和去重脚本](build.py) · [字段与样例](schema.md)

training.sqlite（本地路径 `outputs/alkali-mac-training/ephod-training/data/training.sqlite`） · properties.duckdb（本地路径 `outputs/properties/v10/local/properties.duckdb`） · Kronsbein 原表说明（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/kronsbein-trastuzumab/README.md`） · Yan 补表（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/yan-igg1-ph85-sites/alkaline_deamidation_time_series.tsv`） · Okuda 原表（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/okuda-fcgriia-p12/soluble_protein.tsv`） · B-Body 原表（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/bbody-paired-panel/assay_readouts.tsv`）
