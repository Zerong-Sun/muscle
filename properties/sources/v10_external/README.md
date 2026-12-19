# 热失活证据库 v0.10　新增 25 篇论文，4 篇进入跨研究检验

2026 年 12 月 19 日，本批主要补查热转变测量与活性半衰期是否可以逐项连接。25 篇中，4 篇提供 11 项主比较，6 篇用于检查条件或其他终点，15 篇暂留为背景证据。[逐篇判读](review.csv)记录原文定位和保留理由。文献计数、原表行数和模型可用比较数分别统计。

**目录**　[检索](#search)　[原表核对](#cells)　[历史分类](#pass)　[复算与更新](#update)　[原件](#refs)

<a id="search"></a>

## 原文、附件和图片如何核实

[Europe PMC 四组检索](queries.csv)命中 93、83、72、10 条。共 258 次命中，保留 PMC 编号、PMID、DOI 齐全的 187 个唯一条目，77 篇已在库。题名范围初筛后有 98 篇。按是否可能提供热失活、反向结果或不同条件测量，人工选 27 篇，另从网页补查 1 篇。此次定向取样不能用来推断总体失败率。

[28 篇候选](candidates.txt)中，2 篇未通过身份或元数据核查，1 篇不满足本批开放原文条件，见[筛查表](screen.csv)。接收 25 篇研究论文，核对 DOI、PMID、PMC 编号及规范化题名。22 篇有附件，共 33 份补件，正文另计 25 份。[原件清单](documents.csv)保留来源链接、UTC 下载时间、字节数和 SHA-256。[格式表](formats.csv)校验容器，[正文表索引](table_index.csv)覆盖 69 张 XML 表，不含所有附表。

- PMC5203636 的附件索引页未通过摘要或文件长度验证，列入[隔离表](quarantine.csv)。[对应 PDF](../../../outputs/properties/v10/documents/20261219v10/open/PMC5203636/AEM.02624-16_zam999117620s1.pdf)已独立通过校验。
- [7 张核查图](figures.csv)按上游元数据核验摘要，单独计数。图件文件编号与论文图号可能不同，依据 XML 关联。以 PMC13042536 为例，文件 g004 对应正文图 2。

<a id="cells"></a>

## 11 个主比较从何而来

[thermal.csv](thermal.csv)保存 5 篇的 31 行，含 5 个参照。11 个非参照进入主分析，13 个超过文中明确的观测范围或图示范围，另 2 个受参照曲线冲突影响。所有时间按分钟存储，保留原字段和单位线索。r 和 c 从 1 起算并包含表头，正文 p 为 XML 正文段落顺序。

| 来源与对照 | 进入主比较 | 怎样处理不确定性 |
|---|---:|---|
| [葡萄糖氧化酶表 1](https://www.mdpi.com/1422-0067/19/2/425) | 2 | 55 °C，正文观测至 180 分钟。其余 5 项超过时窗 |
| [酯酶表 1](https://www.mdpi.com/2218-273X/9/12/880) | 2 | 40 °C，按表中顺序取第一种热转变测量。另一种荧光读数只用于检查结果对测法的敏感程度。各组完整时间上限未见明确说明 |
| [异构酶表 2 和图 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10165151/) | 3 | 65 °C，按正文时间与表 2 对齐。[图 2](../../../outputs/properties/v10/figures/PMC10165151/gr2.jpg)最长 22 小时，28.41 小时单列。图 a 用参照起始活性，图 b 给出衰减率，另报整篇移除结果 |
| [普鲁兰酶补表 S3](../../../outputs/properties/v10/documents/20261219v10/open/PMC7811066/mmc1.docx) | 4 | 70 °C，正文列出采样至 240 分钟。4 项超过此范围，包含 243 分钟的边缘值 |
| [角蛋白酶补表 S1](../../../outputs/properties/v10/documents/20261219v10/open/PMC4720410/MBT2-9-035-s001.doc) | 0 | [图 2B](../../../outputs/properties/v10/figures/PMC4720410/MBT2-9-035-g002.jpg)只显示到 90 分钟，3 项更长。参照表列 41 分钟，图示 60 分钟仍余约 60%。可能与拟合方式有关，另外 2 项只作敏感性检查 |

本批先读完两篇有正文完整表格的论文并做了初算，后续复核附件又补入两篇。方法和旧数据估参规则未改。所有结果都是回顾性复算。拟合得到的半衰期不等于直接在某时刻观察到恰好 50% 的活性。各类排除对评分的影响见 [checks.csv](../../../evaluations/2026-12-19/v10/checks.csv)。

<a id="pass"></a>

## 现有方法的分类结果能否复算

[PMC13042536 图 2B](../../../outputs/properties/v10/figures/PMC13042536/ADVS-13-e09314-g004.jpg)配合[补件第 32–33 页表 S3](../../../outputs/properties/v10/documents/20261219v10/open/PMC13042536/ADVS-13-e09314-s001.pdf#page=32)能按原分类复核 PASS。以表中参照残余活性 20.7% 为界，预报升高和预报下降两组各 34 项，各有 30 项方向相符，合计 60/68。两组各有 1 项的误差条与参照重叠。[汇总](pass.csv)仅按中心值判断，不把重叠当作显著性检验。

[论文正文](https://doi.org/10.1002/advs.202509314)说明这里比较的是定时热处理后的残余活性。两组是按预测类别抽取，不能解释为全部材料的自然比例或大语言模型独立贡献。图 2D 另列 3 个入选材料的转变温度，补表 S4 的时间与正文、补图在末位存在差异。[S4 单独核查](../v10_negative/README.md#extra)未混入跨研究主分析。

<a id="update"></a>

## 如何复算并继续更新

本批固定入口为[阶段报告](../../../evaluations/2026-12-19/v10/README.md)和[离线检索页](../../../evaluations/2026-12-19/v10/library.html)。以下命令在仓库根目录运行。第一条只读校验，后续命令用已核验的本地原件重建本版本。旧版 DOC 由 macOS 的 textutil 读取，PDF 复核使用已有 PyMuPDF 环境。

```sh
.venv/bin/python -m properties.review_v10 --check
.venv/bin/python properties/sources/v10_external/media.py
.venv/bin/python properties/sources/v10_external/formats.py
.venv/bin/python properties/sources/v10_external/extract.py
outputs/properties/v6/cache/env/bin/python properties/sources/v10_external/pass_audit.py
.venv/bin/python properties/sources/v10_negative/check.py
outputs/properties/v6/cache/env/bin/python properties/sources/v10_negative/extra.py
.venv/bin/python properties/sources/v10_paired/extract.py
.venv/bin/python properties/sources/v10_fair/check.py
.venv/bin/python evaluations/2026-12-19/v10/benchmark.py
.venv/bin/python evaluations/2026-12-19/v10/transport.py
.venv/bin/python evaluations/2026-12-19/v10/diagnostics.py
.venv/bin/python -m properties.review_v10
.venv/bin/python evaluations/2026-12-19/v10/library.py
```

资料维护人员下轮先复制本批检索脚本至新版本目录，更新日期、批号与排重集合。检索依赖 v6_literature 模块和 NCBI_SKILLS 指向的文献工具目录。保留[检索式](discover.py)、候选、[下载核验](collect.py)、[入库记录](index.py)和人工判读。更新数据库前先核对参照、时窗和重复来源，确认新旧行数变化均有原件支持。[发布程序](../../review_v10.py)验证旧版指纹，在副本上建表和复算，上一版本库保持原样。需要追加文献时另建批次，避免改变本轮结论。

常用视图包括 v10_catalog、v10_documents、v10_negative_all、v10_paired_reported、v10_recalculated 和 v10_transport_check。v10_followup 只延续上轮 4 篇冲突，新增文献的保留原因见 review.csv。原件在本地 outputs 目录，单独复制项目源代码不包含这些文件。

<a id="refs"></a>

## 原件和核验程序

[papers.csv](papers.csv) · [documents.csv](documents.csv) · [figures.csv](figures.csv) · [review.csv](review.csv) · [thermal.csv](thermal.csv) · [extract.py](extract.py) · [pass_audit.py](pass_audit.py) · [release.json](../../../outputs/properties/v10/local/release.json)
