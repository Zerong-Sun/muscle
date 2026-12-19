# 热失活证据库 v0.9　49 篇新增文献中有 11 篇能复核半衰期变化

2026 年 12 月 19 日，针对[上期](../../../evaluations/2026-12-18/v8/README.md)精确比较全部延长的问题，定向寻找缩短、小变化和多温度报告。49 篇研究均有[逐篇定位和取舍](review.csv)。其中 11 篇进入主比较，8 篇用于补充检查，30 篇保留为其他证据。结果反映这批定向检索的资料，不能估算所有研究的效果分布。

**目录**　[检索](#find)　[文件核验](#files)　[取数与修订](#rules)　[查库和更新](#update)　[依据](#refs)

<a id="find"></a>

## 论文如何进入本批

[四组 Europe PMC 检索式](queries.csv)分别返回 132、91、23、7 条。合计 253 次命中，按 PMC 编号合并并要求 PMID 和 DOI 齐全后有 213 篇。与前两批按 PMC 编号重叠 37 篇，题名和范围初筛后余 142 篇。人工按是否可能同时给出热转变和失活证据选 52 篇，另从定向搜索补查 3 篇。[55 篇候选](candidates.txt)中有 4 篇未通过身份或元数据筛选，2 篇缺合格开放记录。[筛查表](screen.csv)逐篇记录状态。最终 48 篇来自数据库命中，1 篇来自补查。

- 以[开放原文清单](papers.csv)记录的版本和元数据为准。逐篇核对 XML 内的 PMID 与 DOI，排除撤回条目，按 PMC 编号、PMID、DOI、规范化题名与旧库查重。这不能保证不同论文的材料彼此独立。
- [正文表索引](table_index.csv)共 113 张，按 XML 顺序定位，不包括嵌在图片、工作簿或 PDF 中的表。[逐篇判读](review.csv)给出具体页表或正文段落。并未将每一份补件中的每一个数值全部录入。

<a id="files"></a>

## 哪些原件已核实

[本批清单](documents.csv)含 49 份正文 XML，42 篇随附 97 份补件。校验文件长度、上游提供的摘要及本地 SHA-256。压缩包按下载文件数计，包内成员不重复统计。文件按本地日期分批，清单时间为 UTC。

- [PMC5478988 的附件索引页](quarantine.csv)未通过上游摘要核验，没有纳入 97 份。其[配套 PDF](../../../outputs/properties/v9/documents/20261219v9/open/PMC5478988/AEM.00449-17_zam999117915s1.pdf)校验通过。索引页仍待上游版本核对。
- [格式核对表](formats.csv)显示 96 份的容器与扩展名相符。PMC13729590 的第一份附件原名以 .csv 结尾，内部实际为 XLSX 工作簿。保留原名，读取时按工作簿处理。格式相符不能保证表头、单位和内容正确。

<a id="rules"></a>

## 如何从 111 条读数得到 54 个比较

[原表摘录](thermal.csv)涉及 14 篇、22 个条件组，含 22 个参照。原始单位连同表中误差、脚注保留，统一时间另存为分钟。每组非参照只与同组参照配对。89 个可连接记录中，[54 个进入主分析](../../../evaluations/2026-12-19/v9/cases.csv)，[35 个另存](../../../evaluations/2026-12-19/v9/excluded.csv)。

| 单列原因 | 比较数 | 证据和处理 |
|---|---:|---|
| 不同复测条件或条件不明 | 21 | [PMC4906821 表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4906821/)按材料采用不同最适 pH。[PMC6627800 表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC6627800/)与正文拼接，复测条件未能统一 |
| 超过已报告或图示观测范围 | 6 | [PMC3299623 表 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC3299623/)的 6 小时、[PMC3466181 补图 S7](../../../outputs/properties/v9/documents/20261219v9/open/PMC3466181/pone.0046881.s007.tif)的 40 分钟和 [PMC13261307 表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13261307/)的 120 分钟各涉及 2 项。图外是否另有测量待核 |
| 测法冲突 | 5 | [PMC6148764](https://pmc.ncbi.nlm.nih.gov/articles/PMC6148764/)对圆二色谱与量热法的说明不一致 |
| 正文与表格中心值冲突 | 3 | [PMC6479498 表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6479498/)两项时间冲突，PMC6627800 一项温度冲突。优先标冲突，不进入任何误差汇总 |

定位的 r 和 c 表示 XML 中从 1 起算的行与单元格，含表头，不展开跨列。p 表示正文中所有 p 元素的文档顺序，从 1 起算。[PMC7568399](https://pmc.ncbi.nlm.nih.gov/articles/PMC7568399/)以表 3 行号作为跨温度统一标识，实际所在的表 1、表 2 行号见 locator。[PMC7492553](https://pmc.ncbi.nlm.nih.gov/articles/PMC7492553/)逐材料连接正文与表 2，按名称校对正文次序。半衰期指作者根据实验报告的中心值，其中可能包括曲线拟合。未公布观测窗的研究不能据此断定时间都在窗内。

[方案](../../../evaluations/2026-12-19/v9/protocol.md)先于本批误差计算写入。首轮粗算后，第二次核对原表和补图，追加 PMC7568399 的 6 项，另移出 4 项超窗及 2 项表文冲突。原先已单列 2 项超窗。纳入规则有这些事后细化，本批属于回顾性检验。所有评分系数保持上轮数值。

<a id="update"></a>

## 如何查库、复算和保留历史

资料维护人员从仓库根目录运行下列命令。第一条只校验已有本地版本。其余命令从校验过的快照重建本批原始读数、评分、数据库和目录，需保留前几批的本地文件。人工证据定位以本目录的 review.csv 为准。

```sh
.venv/bin/python -m properties.review_v9 --check
.venv/bin/python properties/sources/v9_external/formats.py
.venv/bin/python properties/sources/v9_external/extract.py
.venv/bin/python evaluations/2026-12-19/v9/validate.py
.venv/bin/python -m properties.review_v9
.venv/bin/python evaluations/2026-12-19/v9/library.py
```

[数据库](../../../outputs/properties/v9/local/properties.duckdb)中 v9_catalog 可查最新判读及上期状态，v9_documents 和 v9_figures 可按 pmcid 追到原件。v9_pressure_reported 只含标签核清的压力读数。v9_followup 仅列上轮遗留的 4 篇冲突，不包括本轮所有排除项。v9_thermal_pairs 和 v9_recalculated 由 SQL 独立计算。

下一批更新时另建日期目录和新批号。先用 [discover.py](discover.py) 生成检索快照，保存候选清单，再由 [collect.py](collect.py) 和 [index.py](index.py) 复核元数据、原件及去重结果。检索依赖 v6_literature 模块和 NCBI_SKILLS 指向的文献工具目录。将本批标识纳入下一批的排重集合后再接收新论文。保留每张有冲突的原表。评估人员在发布前复查单位、对照、时窗、组间重用和逐篇判读。新版本先在旧库副本上验证，核对清单摘要及上轮固定参数后发布。同批重建前一版保存在本地 history 目录。

<a id="refs"></a>

## 原件与维护依据

[Europe PMC](https://europepmc.org/) · [queries.csv](queries.csv) · [papers.csv](papers.csv) · [documents.csv](documents.csv) · [review.csv](review.csv) · [thermal.csv](thermal.csv) · [extract.py](extract.py) · [formats.py](formats.py) · [review_v9.py](../../review_v9.py) · [release.json](../../../outputs/properties/v9/local/release.json) · [报告](../../../evaluations/2026-12-19/v9/README.md)
