# 跨 pH 热稳定性开发集审计与修订依据

2026 年 12 月 18 日，复核原开发集的 959 个热转变温度（Tm）差距变化。**建议隔离 5 篇来源，另有 1 篇改用同一补充表。** 余下 857 个比较只涉及 9 个亲本，适合回顾性研究。没有改写上游文件，也没有查询验证集或测试集读数。[来源清单](papers.csv)和[逐行核查](records.csv)可用于检查新库。

**目录**　[计数](#scope)　[三个问题](#findings)　[独立性](#independence)　[复核与归档](#files)

<a id="scope"></a>

## 纳入开发比较的来源如何变化

| 处理 | 来源数 | 原始行数 | 比较数 | 表内标记 |
|---|---:|---:|---:|---|
| 原开发集 | 22 | 300 | 959 | [原始回测](../../../evaluations/2026-12-18/README.md) |
| 本轮研究范围外，仅保留计数 | 2 | 14 | 11 | out_of_scope |
| 疑似把参考温度当成变体温度 | 2 | 30 | 72 | hold_reference |
| 插入被编码为替换 | 1 | 16 | 19 | hold_insertion |
| 保留原值，仅用于开发 | 16 | 231 | 848 | development_only |
| 整组采用补充表 S2 | 1 | 9 | 9 | use_s2_only |

范围内 20 个 PubMed 编号均与上游 DOI 匹配。文献核实深度分别记录在 [evidence.csv](evidence.csv)。其中一个编号指向更正稿，按其原研究归并。其他来源主要核对题名和摘要，尚不能认定实验协议全部一致。上表最后两行合计为 17 个来源、240 行、857 个比较。[审计脚本](audit.py)按 v4 训练文件行号关联 v5，重算了范围内全部 948 个原始比较，均与旧开发记录一致。

<a id="findings"></a>

## 哪些原始记录会改变结论

**两篇的参考温度可由第三篇交叉核实。** [Hu 等](https://pubmed.ncbi.nlm.nih.gov/1737020/)明确指出 pH 2.5 下 46.2 °C 是野生型变性温度。[Connelly 等](https://pubmed.ncbi.nlm.nih.gov/1993203/)报告可逆热展开及自由能差，摘要没有给出逐变体 Tm。这两篇所对应的 30 行在三个 pH 下均只有一个温度，且未记录 ΔTm。ΔTm 表示变体相对参比的温度差。

[同组后续研究](https://pubmed.ncbi.nlm.nih.gov/1420185/)明确 38.8 °C 是 pH 2.0 时的野生型变性温度，也在 pH 3.0 报告了 53.6 °C 的自由能评价温度。其上游 15 行，每个 pH 各 5 行，按 Tm 减去 ΔTm 反推的参考值如下。[记录明细](records.csv)中保留原始列和计算列。

| pH | 两篇中所有变体都被记为（°C） | 第三篇推算参考值（°C） |
|---|---:|---:|
| 2.0 | 38.8 | 38.75 |
| 2.5 | 46.2 | 46.16 |
| 3.0 | 53.6 | 53.56 |

三个温度按 0.1 °C 精度均吻合。这是隔离依据。前两篇尚未取得可核对的原表，不能凭摘要把参考值转换成各变体的 Tm。

**插入和替换具有不同的序列含义。** [PMID 8889173](https://pubmed.ncbi.nlm.nih.gov/8889173/)摘要明确有两种插入和一种替换，且包含三态展开。库把两种插入当作替换。即使位点原始氨基酸匹配，也无法排除此类误标。该组 19 个比较均涉及至少一个插入，整组暂不参与比较。

**同一论文内跨表混用会改变差值。** [原研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC6370780/)的[补充文件](../../../outputs/properties/v6/special/audit/41598_2019_39429_MOESM1_ESM.pdf)第 12 页图 S6、第 17 页表 S2 给出同组圆二色谱 pH 系列。旧库 pH 6 和 8 与表 S2 相同，pH 7 的三个值与[更正稿表 1](https://www.nature.com/articles/s41598-020-57572-z.pdf)一致。两表的用途不同，本轮采用同一 pH 系列表，不推定表 1 错误。

| 构建体 | pH 7 旧库 Tm（°C） | pH 7 表 S2 Tm（°C） |
|---|---:|---:|
| L198C | 66.1 | 66.4 ± 0.2 |
| L200C | 62.3 | 66.6 ± 0.2 |
| L203C | 71.0 | 71.3 ± 0.2 |

[frataxin.csv](frataxin.csv)保存全部九项读数与原表标注的 ± 数值，误差类型和重复次数待核。三个数值替换后，九个比较中四个改变了 4.0 °C。该系列来自同一研究，不增加独立来源数。

<a id="independence"></a>

## 857 个比较有多少独立信息

**9 条不同亲本序列、9 个上游同源簇和 9 个代表结构编号是三个计数口径。** 它们指向同一批亲本，不能相加。PDB 结构编号只用作骨架的近似标记，尚未核实全部成熟链、实验构建体与结构域的对应关系，不能声称有 9 种独立折叠。[逐来源记录](papers.csv)列出结构编号和核查限制。

- 72 个不同变体对应 240 行。将相同变体、pH、缓冲液及浓度、盐及浓度、温度、方法、检测手段和状态合为一个键，范围内 286 行未发现同键重复。有一对跨来源变体与 pH 相同，但盐和缓冲条件不同。
- 每个比较都复用四行。按这四行的加减系数建立矩阵，其秩为 123，即所有 857 个比较都可以由 123 个线性独立的差值表示。该数字不能用作统计学上的独立样本量。[泛素一篇](https://pubmed.ncbi.nlm.nih.gov/15515183/)就贡献了 550 个比较，每行被用 40 次，该来源矩阵的秩为 40。
- 240 行中 147 行缺少盐名称，31 行缺少 ΔTm。缺失盐记录不能当作无盐。下一次训练前由数据整理人员优先核实泛素构建体、[蛋白浓度变化](https://pubmed.ncbi.nlm.nih.gov/8518730/)及各来源的扫描条件与误差。补齐表号、构建体和条件对应证据后，由评估人员复核再调整隔离标记。

<a id="files"></a>

## 怎样复算和追踪原件

[records.csv](records.csv) 的 `source_row` 为 v4 文件从 0 开始的行号。`tm`、`dtm` 和 `tm_minus_dtm_c` 均来自原始口径，不能与修订后的 `development_tm_c` 混用。只有后一列非空的记录才用于本轮回顾。原始来源与归并来源分别见 `pmid` 和 `primary_pmid`。

从仓库根目录复算至独立目录并比较两张导出表。可选的 `--check-pdf` 需要 pypdf，用于核对第 17 页所有九个读数及误差。

```bash
d=properties/sources/v6_audit
cache=outputs/properties/v6/special/audit
PYTHONPATH="$cache/lib" .venv/bin/python "$d/audit.py" --check-pdf --out "$cache/check"
diff "$d/papers.csv" "$cache/check/papers.csv"
diff "$d/records.csv" "$cache/check/records.csv"
```

- [audit.py](audit.py)、[evidence.csv](evidence.csv)、[frataxin.csv](frataxin.csv)、[papers.csv](papers.csv)、[records.csv](records.csv)
- 原始开发数据为 [heldout.json](../../../outputs/properties/multienvironment/heldout.json)、[train.parquet](../../../outputs/properties/v4/raw/data/subsets/mutation_tm/train.parquet)、[properties.duckdb](../../../outputs/properties/v5/local/properties.duckdb)
- [PubMed 原始响应 pubmed.xml](../../../outputs/properties/v6/special/audit/pubmed.xml)、[PMC6370780.xml](../../../outputs/properties/v6/special/audit/PMC6370780.xml)、[原文补充文件 41598_2019_39429_MOESM1_ESM.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC6370780.1/41598_2019_39429_MOESM1_ESM.pdf)、[更正稿](https://www.nature.com/articles/s41598-020-57572-z.pdf)
