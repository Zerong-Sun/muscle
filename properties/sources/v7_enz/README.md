# 工业酶文献核查与数据使用说明

2026 年 12 月 18 日，按 v0.6 待核查清单复核 53 篇工业酶论文。**从 19 篇提取数值，其中 6 篇的正文表格可将同一材料的热转变温度与实测失活半衰期配对。** 另有 28 篇待核原图或协议、3 篇只提供背景、3 篇按题名排除。详见[逐篇记录](review.csv)。本轮不把测量次数当作独立样品数。

**目录**　[失活与热转变](#pairs)　[其他测量](#other)　[复核与更新](#checks)　[原始来源](#sources)

<a id="pairs"></a>

## 哪些失活记录适合同组比较

[thermal.csv](thermal.csv) 中 85 个表格位置有 70 格同时提供两项数值，另有 4 个下限和 11 格无法测定或未测。先取 `status=paired`，按 `panel` 区分论文、制备宿主或亲本和失活温度。需要参照时，只采用同组有 `reference=1` 实测值且另有其他材料的组。半衰期对应活性下降到一半的时间，原始值与单位分别见 `half_raw`、`half_unit`，统一换算值见 `half_life_min`。4 个下限虽然有数值，均不能用于精确时间回归。

| 来源 | 完整数值格 | 主要限制 |
|---|---:|---|
| [TrEGI 表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4347658/) | 14 | 按制备宿主分开。表观热转变与失活缓冲液浓度不同。补充表 S1 第 11 页可核对材料及部分转变温度 |
| [HT1 表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7435748/) | 15 | 表 5 的原始参照来自另一论文，未混入 |
| [Lip1 表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC9077275/) | 2 | 测量表观熔解温度，失活样品去除聚集体后复测 |
| [X11P 表 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11618197/) | 24 | 时间脚注 a、b、c 依次指天、小时、分钟 |
| [SoxB 表 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3907472/) | 11 | 80 °C 时 SoxB 未得到可拟合数值，另一天然同源蛋白 TfxA 单列 |
| [PjxA 表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6659274/) | 4 | 蛋白浓度口径有差别，秒和分钟混排 |

`tm_method` 区分差示扫描量热法（DSC）、差示扫描荧光法（DSF）和圆二色法（CD）。配对以论文内材料为单位，未宣称同管复测。两种读数分别记录 pH，缺失留空。多个失活温度可复用同一熔解温度，不能拆入不同评估分组。原表行列号从 1 起算，含表头。

<a id="other"></a>

## 其他表格应如何解读

- [thermal_text.csv](thermal_text.csv) 收录两个单材料温度系列，共 8 格。7 格同时有失活与热转变读数，其中 3 项时长为约数。[AcCel12B 补图 S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4632791/)的两种酸碱条件对应不同缓冲盐，另一个 pH 的转变值单列。[BcelFp 图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC9617004/)同一转变温度由三个时间点复用。
- [activity.csv](activity.csv) 将 10 篇研究的 133 条读数分开保存。含 49 条未处理基线、28 条近半失活时长、28 条随该时长选取的残活、14 条直接报告值、4 条冲突、4 条酸碱条件待核、4 条外推和 2 条限值。比活、相对活性和处理后残活各用自己的单位和分母。温度和时间为处理条件，未说明时留空。
- [CTendo45 表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC7045587/)中的时长对应近一半残活，不能把由结局选取的时长当作预测条件。[固定化淀粉酶表 1 与图 7A](https://pmc.ncbi.nlm.nih.gov/articles/PMC7056624/)所述游离酶在 60 °C 处理 30 分钟后残活 41.5%，但表中拟合半衰期为 67.60 分钟，暂时整表隔离。
- [kinetics.csv](kinetics.csv) 从[木聚糖酶表 3、4](https://pmc.ncbi.nlm.nih.gov/articles/PMC7151638/)提取 24 个条件，17 个同时有米氏常数与周转数，6 个未测，1 个信号不足。它们反映反应动力学，不能作为稳定性读数。

<a id="checks"></a>

## 如何复核并更新

从仓库根目录执行 `.venv/bin/python properties/sources/v7_enz/verify.py`。脚本校验在范围内的 50 篇 XML 摘要和 DOI、字段覆盖、单位与读数表的逐字节复算。论文判读和组别映射由人工核查。补充材料选择性复核，未对全部图线进行数字化。下一批由资料整理人员优先回查候选组图中的轴单位、基线和误差棒。双人核对数值、材料身份和表图定位后另存新版本。

<a id="sources"></a>

## 清单、原件及代码

- [review.csv](review.csv) 的 PMCID 对应 [papers.csv](../v6_literature/papers.csv) 中的原文链接及 [documents.csv](../v6_literature/documents.csv) 中的附件与摘要。[离线原件位置](../../../outputs/properties/v6/documents/20261218/open/)
- [extract.py](extract.py)、[function.py](function.py)、[verify.py](verify.py)、[thermal.csv](thermal.csv)、[thermal_text.csv](thermal_text.csv)、[activity.csv](activity.csv)、[kinetics.csv](kinetics.csv)
