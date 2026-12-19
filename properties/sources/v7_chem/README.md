# 抗体应激证据复核，四种抗体有 14 组化学、物性和功能联合读数

2026 年 12 月 18 日，在 v0.6 待核查清单的化学与功能两个主题中，复核了 34 篇论文的正文表格、结果和重点附件。6 篇提取了数值，18 篇有待补证，10 篇作为背景。最完整的一篇提供 4 种材料、14 组处理和 7 组起始值，可做同研究内的跨材料回顾。各材料的靶标和修饰位点不完全相同，不能据此判定跨研究效果。

[逐篇结论](review.csv) · [79 组样品](arms.csv) · [285 项读数](readouts.csv)

**目录**　[补充表的核查结果](#supp)　[其余论文](#others)　[使用和复核](#check)　[原件](#sources)

<a id="supp"></a>

## 哪些化学和功能读数能严格对齐

[原文图 2–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC11225922/)对应的四份演示文稿中存有可解析的表格。每份取第 1 页。按材料、pH、温度和时点核对列名，使用原表数值。四种材料处理温度均为 40 °C。表中百分比是表面等离子体共振（SPR）测得的相对结合活性，归一化至各自系列参考，初始均为 100%。

| 材料 | pH | 处理时间（周） | 依次测得的相对结合活性（%） | 附件 |
|---|---:|---|---|---|
| mAb-A | 5.5 | 2、4 | 33.93、23.33 | [SM1816](../../../outputs/properties/v6/documents/20261218/open/PMC11225922/KMAB_A_2374607_SM1816.pptx) |
| mAb-A | 7.4 | 2、4 | 80.23、66.33 | [SM1816](../../../outputs/properties/v6/documents/20261218/open/PMC11225922/KMAB_A_2374607_SM1816.pptx) |
| mAb-B | 6.0 | 1、2 | 93.93、83.47 | [SM1813](../../../outputs/properties/v6/documents/20261218/open/PMC11225922/KMAB_A_2374607_SM1813.pptx) |
| mAb-B | 7.4 | 1、2 | 69.87、51.70 | [SM1813](../../../outputs/properties/v6/documents/20261218/open/PMC11225922/KMAB_A_2374607_SM1813.pptx) |
| mAb-C | 5.5 | 2、4 | 77.77、60.87 | [SM1818](../../../outputs/properties/v6/documents/20261218/open/PMC11225922/KMAB_A_2374607_SM1818.pptx) |
| mAb-D | 5.5 | 2、4 | 89.70、80.00 | [SM1815](../../../outputs/properties/v6/documents/20261218/open/PMC11225922/KMAB_A_2374607_SM1815.pptx) |
| mAb-D | 7.4 | 2、4 | 84.10、71.60 | [SM1815](../../../outputs/properties/v6/documents/20261218/open/PMC11225922/KMAB_A_2374607_SM1815.pptx) |

A、B、C 的活性为三行读数的平均，D 只有一行。各处理组还提供位点修饰比例和体积排阻色谱（SEC）聚集比例。未建立逐次重复配对。D 的 pH 7.4 系列未列独立化学起始值，留空。B 的片段变化只有图形，不能用聚集比例代替。处理组内各修饰比例使用各自的位点分母，不宜相加。

**同条件也会产生不同幅度的功能变化。** pH 5.5、4 周时，A 和 D 的相对结合活性相差 56.67 个百分点。A 和 B 在两种缓冲条件间的变化方向也不相同。不同缓冲液和抗体靶标限制了因果解释。相对活性由相对亲和力和相对最大响应相乘得到，这两个测量量直接泄露终点，均不应充当预测输入。

<a id="others"></a>

## 其他五篇提取了什么

| 原文 | 处理和参考组数 | 可以核对的证据与限制 |
|---|---:|---|
| [西妥昔单抗表 5、8](https://pmc.ncbi.nlm.nih.gov/articles/PMC11435379/) | 7 | SEC 单体与酶联免疫吸附（ELISA）结合活性。变性阳性对照单列在原表，未计入 |
| [纳武利尤单抗表 5、6、9](https://pmc.ncbi.nlm.nih.gov/articles/PMC9025134/) | 7 | 同一处理组单体及 ELISA，5 组另有三种糖型的相对丰度。糖型组成不计入损伤修饰 |
| [氧化研究表 I、II 和图 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC6290686/) | 2 | 抗原浓度 40 nM 下的相对平衡响应。mAb4 涉及单体富集，样品阶段不明，标为待核 |
| [XGFR 表 3–4](https://pmc.ncbi.nlm.nih.gov/articles/PMC5098445/) | 6 | 修饰肽与亲和常数。一个处理后亲和常数未测定，一个材料的目标位点不适用，保留单侧记录 |
| [CD52 研究表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6748592/) | 36 | 仅保留各温度系列的亲和常数，零周不可按两个独立样品计数。没有将图 6 化学变化外推至各格 |

两篇 ELISA 论文都报告 40 °C 或 60 °C 处理 1 小时、冻融一次、300 rpm 振荡 24 小时、250 W/m² 光照 24 小时。五项只按名义条件对齐，抗原、制剂和分析校准不同，重复作者或实验室不得视为独立验证。ELISA、SPR 相对活性和亲和常数的单位与含义不同，应分别报告。

<a id="check"></a>

## 如何复算并避免把缺测当成零

按 `arm_id` 将 [arms.csv](arms.csv) 和 [readouts.csv](readouts.csv) 关联。142 项位点化学、50 项物性、78 项功能和 15 项组成读数共 285 项。处理组与起始组由 `role` 区分。仅取 `linkage=same_arm` 且 `role=treated` 时，有 16 组同时具备位点化学和功能，含前述 14 组三项联合记录。限制在同一研究、同一功能终点内比较。不同材料出现相同匿名编号时仍按论文分别记录。

`raw_value` 保存原值，SPR 多次测量以竖线分隔，`magnitude` 取这些测量的平均。带 ± 的原始值保留原文误差，仅以中心值进入数值列。处理起始值留空温度，避免把后续温度直接赋给未处理材料。手工复核清单标记的是本次核查覆盖范围，未逐格转录所有附件。

数据维护人员每次归档前从仓库根目录运行以下命令。脚本逐篇核对 XML 文件摘要、DOI、四个补表摘要、字段关系、相对活性的乘积误差及输出文件。默认不写入文件，传入 `--write` 只补齐缺失表。新数据另建版本。

```bash
.venv/bin/python properties/sources/v7_chem/extract.py
```

<a id="sources"></a>

## 原始材料和代码

- [extract.py](extract.py)、[review.csv](review.csv)、[arms.csv](arms.csv)、[readouts.csv](readouts.csv)
- [论文题录与原始链接](../v6_literature/papers.csv)、[原文和附件来源清单](../v6_literature/documents.csv)、[公开阅读原件目录](../../../outputs/properties/v6/documents/20261218/open/)
- [PMC11225922.1.xml](../../../outputs/properties/v6/documents/20261218/open/PMC11225922/PMC11225922.1.xml)、[SM1813](../../../outputs/properties/v6/documents/20261218/open/PMC11225922/KMAB_A_2374607_SM1813.pptx)、[SM1815](../../../outputs/properties/v6/documents/20261218/open/PMC11225922/KMAB_A_2374607_SM1815.pptx)、[SM1816](../../../outputs/properties/v6/documents/20261218/open/PMC11225922/KMAB_A_2374607_SM1816.pptx)、[SM1818](../../../outputs/properties/v6/documents/20261218/open/PMC11225922/KMAB_A_2374607_SM1818.pptx)
