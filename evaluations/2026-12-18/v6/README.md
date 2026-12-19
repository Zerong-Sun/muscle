# 多环境蛋白质评分复验与数据室 v0.6　扩库后仍应暂缓选序列

[最新进展 v0.10 · 跨研究与跨温度复验](../../2026-12-19/v10/README.md) · [检索 288 篇论文及附件](../../2026-12-19/v10/library.html) · [同条件比较结果](../../2026-12-19/v10/scores.csv)

[v0.9 · 温差公式未超过固定中位数](../../2026-12-19/v9/README.md) · [检索 263 篇论文及附件](../../2026-12-19/v9/library.html) · [4 篇旧文冲突](../../2026-12-19/v9/followup.csv)

[v0.8 · 热失活与抗体功能外部复验](../v8/README.md) · [检索 214 篇论文及附件](../v8/library.html) · [17 篇待补证](../v8/followup.csv)

[v0.7 · 158 篇文献复核与跨研究回测](../v7/README.md) · [检索 171 篇论文及附件](../v7/library.html) · [67 篇待补证清单](../v7/review_queue.csv)

2026 年 12 月 18 日，已归档 **171 篇不同论文的开放全文，143 篇附带 244 份补充文件**。其中 9 篇已有定量核查结果，4 篇按题录预留，158 篇等待逐表复核。另取 2 份补充文件用于隔离核查和旧数据修订。跨 pH 热稳定性与跨材料结合活性的两项开发回测，都没有超过各自的简单基线。现阶段继续做数据核验和回顾性分析，暂缓据此选择新序列或启动湿实验。

[打开可检索论文库](library.html) · [本地 DuckDB 数据库](../../../outputs/properties/v6/local/properties.duckdb) · [数据库查询与更新手册](../../../properties/sources/v6_literature/README.md) · [发布校验清单](../../../outputs/properties/v6/local/release.json)

**目录**　[四项交付](#work)　[文献和附件](#papers)　[数据重审](#audit)　[化学与功能](#chem)　[温度和压力](#physical)　[独立验证与创新](#validation)　[文件与来源](#sources)

<a id="work"></a>

## 四项任务分别推进到哪里

| 任务 | 本次已交付 | 决策依据 |
|---|---|---|
| 重审训练集 | [22 篇来源](../../../properties/sources/v6_audit/papers.csv)，隔离 5 篇，1 篇改用同一补充表 | 857 个比较只来自 9 个亲本组。保留原表，另建修订视图 |
| 扩充联合测量 | [7 篇化学与功能配对](../../../properties/sources/v6_chemistry/README.md)，75 组，其中 37 组另有同列单体比例 | 23 组处理读数无已知文本冲突。化学、单体与功能三项俱全且满足这个条件的有 20 组 |
| 重跑对照 | [序列与静态结构](../models_v6/README.md)及[跨材料化学辅助对照](transfer.csv) | 两项均未超过简单基线。现有分子动力学（MD）模拟和训练测量的材料与条件无法对齐 |
| 留出验证 | 沿用旧划分，4 篇新增候选单列。已知亲本重复的 117 个读数另行隔离 | 旧验证与测试标签未参与拟合。本次没有新增通过独立性核验的外部测试集 |

<a id="papers"></a>

## 找到的论文有多少可以用于分析

[10 组 PubMed 检索](../../../properties/sources/v6_literature/queries.csv)按相关度各取前 100 条以内的免费全文题录，共 809 个不同 PMID。题名初筛并要求有 DOI 和 PMC 编号后得到 538 条候选。经开放状态、撤稿标记、旧库标识和主题筛查，选取 168 篇，另定向补入 [PMC3984323](https://pmc.ncbi.nlm.nih.gov/articles/PMC3984323/)、[PMC11906491](https://pmc.ncbi.nlm.nih.gov/articles/PMC11906491/) 和 [PMC13509498](https://pmc.ncbi.nlm.nih.gov/articles/PMC13509498/)。171 条的 DOI、PMID、PMCID 和归一化题名分别唯一。与 v0.5 现有标识比对后未命中。仍需检查匿名材料、数据重用和跨论文同源关系。

| 主要主题，每篇只计一次 | 篇数 | 有补充文件的论文数 | 补充文件数 |
|---|---:|---:|---:|
| 抗体化学修饰、制剂、功能和聚集 | 72 | 66 | 84 |
| 淀粉酶、纤维素酶、木聚糖酶和脂肪酶 | 53 | 49 | 80 |
| 工业酶与 MD | 22 | 20 | 41 |
| 酸碱与热稳定性 | 11 | 5 | 31 |
| 压力与蛋白质物性 | 9 | 2 | 7 |
| 外部候选 | 4 | 1 | 1 |
| **合计** | **171** | **143** | **244** |

统计来自[论文清单](../../../properties/sources/v6_literature/papers.csv)和[文件清单](../../../properties/sources/v6_literature/documents.csv)。原文是可解析的 XML。244 份附件含 107 份 PDF、70 份 DOCX、28 份 ZIP、4 份 XLSX 和 35 份其他文件。每份原件都已记录大小、来源和 SHA-256。另有 28 篇在这次 PMC 文件清单中未取得补充文件，出版商是否另有附件尚待核实。详见[主目录外两份补表](../../../properties/sources/v6_literature/extras.csv)。全部附件按文件摘要去重共 246 份。

在开放阅读的 167 篇中，程序为 143 篇建立了 [378 个正文表格索引](../../../properties/sources/v6_literature/table_index.csv)。这个 143 与有附件的篇数恰好相同，涉及的论文集合不同。表题和表头关键词只用于安排复核顺序。搜索偏向开放论文，不能据此估计全领域有多少篇研究。

<a id="audit"></a>

## 训练来源修订后，模型为什么仍然没有优势

**独立亲本少，同位点重复比较多。** [来源审计](../../../properties/sources/v6_audit/README.md)从 300 行重建了旧版 959 个比较。剔除范围外 11 个、疑似误用参考温度 72 个、插入误记为替换 19 个。另据 [Frataxin 原文](https://www.nature.com/articles/s41598-019-39429-2)的[补充表 S2，第 17 页](../../../outputs/properties/v6/special/audit/41598_2019_39429_MOESM1_ESM.pdf#page=17)统一同一 pH 系列的 9 行，3 行数值变化，最大相差 4.3 °C。两篇疑似误用参考值的原表尚未取得，继续隔离。其余记录的来源审计也包含摘要核对，不能视为全部完成原表复核。

修订后为 17 篇、240 行、72 个变体、9 个亲本组。857 个差值中 777 个比较同一位置，做差时相同的局部结构信息抵消。比较矩阵的秩为 123，即这些比较可以由 123 个线性独立差值表示。147 行未给盐名称，不能按无盐处理。[逐行记录](../../../properties/sources/v6_audit/records.csv)保留原值、修订值和复用次数。

下表预测两个变体之间的热转变温度（Tm）差距在 pH 改变后变化多少。按亲本和来源整组留出，先按面板、再按组等权计算平均绝对误差，越小越好。以下均为同一批 857 个开发比较的[逐组结果](../models_v6/folds.csv)，单位 °C。

| 输入与模型 | 平均绝对误差 |
|---|---:|
| 假定差距不变 | **2.181** |
| 替换类别与 pH 跨度 | 2.420 |
| 加序列邻域 | 2.458 |
| 加静态结构邻域 | 2.456 |
| 两种邻域都加 | 2.471 |
| 在内层留组选择正则化强度，允许退回零变化 | 2.189 |

最后一项在 9 组中有 8 组选择零变化。只取结构唯一且精确匹配的 4 组，基线仍最好。当前结论限于[本次结构描述符、数据及划分](../models_v6/README.md)。未比较大型蛋白质模型、通用大语言模型或全原子模拟。

<a id="chem"></a>

## 化学监督能否帮助另一种材料预测结合活性

**在这次两材料复验中没有观察到增益。** [7 篇主表](../../../properties/sources/v6_chemistry/panels.tsv)的 75 组包含 666 个化学读数和 119 个功能读数。32 组为处理组，23 组无已知文本冲突且报告直接数值，来自 3 篇、4 个研究内材料。其余 43 组是参考、过程对照、分离峰或分离前样品。[37 组同列的体积排阻色谱（SEC）单体比例](../../../properties/sources/v6_literature/sec.csv)补全了两个研究的第三项读数。相同处理组不保证同一次复测，重复出现的参考组也不能增加独立材料数。

[Diepold 等表 2 和表 3](https://journals.plos.org/plosone/article?id=10.1371%2Fjournal.pone.0030295)是可直接对齐的两种材料。每种材料都有五个温度与时间组合，使用相同的表面等离子体共振方法，以各自未处理样品为 100%。两者配方浓度有差异。40 °C 下，7 天的结合活性相差 5 个百分点，2 个月时相差 37 个百分点。

每次留出整种材料，另一种材料的五组用于拟合。模型输入为温度和原文时长类别，月数不折算成天。化学辅助量取该组已报告的最高单项修饰比例，各材料可测位点不同，解释受限。辅助量用训练材料内部逐组留一预测。测试时只给工况，替换所有留出材料的实测值后，预测逐项不变。[代码](transfer.py)和[70 条逐次误差](transfer.csv)可复算以下结果，单位为结合活性百分点。

| 预测方式 | 留出 HER2 | 留出 Mab1 | 平均绝对误差 |
|---|---:|---:|---:|
| 直接沿用另一材料同工况的结合读数 | 15.40 | 15.40 | **15.40** |
| 仅温度和时长 | 15.40 | 15.54 | 15.47 |
| 加化学辅助监督 | 16.68 | 16.94 | 16.81 |
| 加 SEC 辅助监督 | 15.80 | 16.82 | 16.31 |
| 同时加两项 | 16.49 | 17.15 | 16.82 |

这是单篇研究内的探索性复算。它检验了同工况跨材料预测，未复现旧任务中的 pH 差值和特定位点监督。仍无法判断跨实验室迁移或新序列排序能力。[10 组代理](../../../properties/sources/v6_chemistry/proxy.tsv)与[46 组未配对记录](../../../properties/sources/v6_chemistry/unmatched.tsv)没有混入训练。

<a id="physical"></a>

## 酸碱、温度、压力和 MD 能合并到什么程度

- **pH 与温度。** [鸡蛋清溶菌酶原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3318136/)和[补充表 SI3 第 13 页](../../../outputs/properties/v6/special/hewl/1-s2.0-S0006349512002883-mmc1.pdf#page=13)提供 9 个构建体在 13 个 pH 下的 117 个 Tm。按阅读顺序和表格坐标两次解析一致，保留原始 K 与换算 °C。亲本 P00698 出现在上游验证分区，故[单独隔离](../../../properties/sources/v6_literature/hewl_quarantine.csv)，不计入训练或新盲测。
- **处理先后可能重要。** [乳清蛋白研究表 1–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9689503/)给出 15 组、5 项物性，共 [75 项均值与标准差](../../../properties/sources/v6_literature/physics.csv)。相同的 pH 7、100 MPa 动态高压和 85 °C 热处理条件下，先压力后热处理的平均粒径为 178.1 ± 0.8 nm，反向为 170.8 ± 1.9 nm。两表不提供这两个数的直接显著性检验。该材料为混合物，可用于研究处理顺序，不能赋给某一条序列。
- **压力模拟。** 从[β-乳球蛋白研究补表 S2 和 S3](https://journals.plos.org/plosone/article?id=10.1371%2Fjournal.pone.0255866)按组和时间对齐出 2,500 个模拟时间点，包含 4 个体系和 1 个对照。37 项重算均值与论文报告精度一致。5 个螺旋数单元格包含无法直接解析的文本，保留原值，数值视图置空。[逐项核验](../../../properties/sources/v6_literature/md_check.csv)给出有效点数。时间点不作为独立实验，动态高压处理也不能与模拟静态压力直接配对。

<a id="validation"></a>

## 下一轮怎样判断是否值得继续

**最值得验证的问题是处理历史能否解释终点条件相同、结果不同的样品。** 只给终点 pH、温度、压力的模型，对同一种材料的两种处理顺序给出相同预测。这提供一个可检验的假设。已有论文报告了顺序差异，论文创新仍需跨材料证据。仅有数据整合、速度或一个材料上的差异，均不足以宣称优于现有条件模型或大语言模型。[已有方法与证据边界](../../../prd/multienvironment_literature_2026-12-17.md)

| 时间和负责人 | 交付与验收 |
|---|---|
| 下一批入库前，数据维护 | 从库内 158 篇待核查清单先复核同材料、同读出、同一对照、改变处理顺序或条件的研究。每条保留表号、单位、误差、重复数及材料身份，缺失不填零 |
| 整理后，评估人员 | 对 4 篇 α-半乳糖苷酶候选先核对来源、同源簇、构建体及测量协议。与开发组重叠或终点不匹配的继续隔离。它们不用于验证抗体结合任务。旧 664 项保留比较继续封存 |
| 新一轮拟合前，建模人员 | 固定可用输入和误差门槛。比较同工况近邻、仅终点条件、再加入处理顺序、仅训练时加入化学监督。只有同材料和条件匹配的 MD 才能做增益对照。语言模型也使用同一证据与同一评测集，并报告成本 |
| 独立评估后，项目负责人 | 按研究和亲本分别汇总误差、区间及有效组数。改善需超过测量重复性和预先约定的实用门槛，且去掉任何一个主要来源后仍成立。未达到时继续保留数据工具，暂缓实验 |

<a id="sources"></a>

## 文件与原始来源

- [library.html 论文检索](library.html)、[papers.csv 逐篇链接](../../../properties/sources/v6_literature/papers.csv)、[documents.csv 原件与摘要](../../../properties/sources/v6_literature/documents.csv)、[extras.csv 另取补充文件](../../../properties/sources/v6_literature/extras.csv)
- [来源重审 README.md](../../../properties/sources/v6_audit/README.md)、[化学配对 README.md](../../../properties/sources/v6_chemistry/README.md)、[模型对照 README.md](../models_v6/README.md)、[原开发复盘 README.md](../README.md)
- [Frataxin 原文](https://www.nature.com/articles/s41598-019-39429-2)、[抗体结合表 2、3](https://journals.plos.org/plosone/article?id=10.1371%2Fjournal.pone.0030295)、[鸡蛋清溶菌酶补表 SI3](https://ars.els-cdn.com/content/image/1-s2.0-S0006349512002883-mmc1.pdf)、[乳清蛋白物性表 1–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9689503/)、[压力模拟 S2、S3](https://journals.plos.org/plosone/article?id=10.1371%2Fjournal.pone.0255866)
- [本地 PubMed 来源记录 pubmed.xml](../../../outputs/properties/v6/special/audit/pubmed.xml)、[本地结构坐标](../../../outputs/properties/v6/special/models/)、[坐标来源与摘要](../models_v6/coordinates.json)、[本地原文归档](../../../outputs/properties/v6/documents/20261218/open/)
- [literature.py 建库与校验](../../../properties/literature.py)、[test_literature_v6.py 回归测试](../../../tests/test_literature_v6.py)、[本地 release.json](../../../outputs/properties/v6/local/release.json)
