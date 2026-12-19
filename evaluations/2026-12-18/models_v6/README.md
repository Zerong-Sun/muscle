# 跨 pH 热稳定性对照报告，加入局部结构后仍未超过零变化基线

2026 年 12 月 18 日，按[来源审计](../../../properties/sources/v6_audit/evidence.csv)重算后，17 个来源、9 个亲本组的 857 个开发比较中，假定变体间的热转变温度差距不变，平均绝对误差为 **2.181 °C**。加入序列邻域与静态结构后的误差为 2.471 °C。调节正则化强度后为 2.189 °C，其中 8 组退回零变化。建议保留独立验证集，继续核对可比较的材料和协议。[汇总结果](results.json)与[逐组结果](folds.csv)均只涉及训练分区。

**目录**

- [同一批样本上哪些输入有用](#s1)
- [为什么结构信息很难起作用](#s2)
- [参考值和结构匹配如何影响判断](#s3)
- [如何复算并验收下一轮](#s4)
- [原始记录和程序](#s5)

<a id="s1"></a>

## 同一批样本上哪些输入有用

六类替换特征乘上 pH 跨度后，固定惩罚模型的平均绝对误差从 2.544 降到 2.420 °C。继续加入邻域信息未带来稳定改善。以序列与结构联合模型为例，9 组中 2 组优于零变化，7 组更差。小样本下的差异不支持推广到新蛋白质。[逐组误差](folds.csv)可按 `screened_s2` 筛选。

先计算每个 pH 下两种变体的热转变温度（Tm）之差，再用高 pH 的差距减低 pH 的差距。以这个变化量为预测目标。单独的环境效应对两种变体相同，在相减时抵消。仅按序列给出固定差距的模型也预测零变化。

|输入|固定惩罚误差（°C）|内层选惩罚误差（°C）|
|---|---:|---:|
|零变化|2.181|2.181|
|替换类别，不给 pH 跨度|2.544|2.182|
|替换类别与 pH 跨度|2.420|2.190|
|再加序列邻域|2.458|2.190|
|再加静态结构邻域|2.456|2.190|
|同时加两种邻域|2.471|2.189|
|序列邻域及其与替换类别的交互|2.625|2.192|
|结构邻域及其与替换类别的交互|2.738|2.191|

[汇总结果](results.json)中的每一行均使用相同的 240 条训练记录、124 个面板和 9 个亲本组。面板指同一亲本、同一组已记录的实验条件和同一对 pH。沿用[原分组方法](../../../properties/multienvironment.py)，把论文、序列或上游同源簇相连的记录放在同组。每次留一组，先在面板内求平均，再在组内求平均，最后各组等权。组数不能解释为独立折叠类型数。

固定惩罚的岭回归沿用强度 1。内层只在剩余训练组中轮流留出一组，比较零变化和强度 100、10、1、0.1 的岭回归，按组平均误差选择。平局优先收缩较多的模型。最接近基线的模型往往选择零变化，不能据此宣称获得新能力。

<a id="s2"></a>

## 为什么结构信息很难起作用

**857 个比较中有 777 个位于同一位置。** 同一亲本同一位置的两种替换共享邻域，作差后信息抵消。序列和静态结构的邻域差分别只在 79 和 80 个比较中非零。让替换类别与邻域组成相乘后，结构交互特征在 523 个比较中非零，误差仍为 2.738 °C。[特征与消融统计](results.json)只支持对这套简单描述符的判断。

序列邻域取线性距离最近的六个残基。结构邻域取同链内 α 碳空间距离最近的六个残基。两者都计算六类氨基酸的比例。每一类用两种变体的差乘以 pH 跨度。额外限制序列邻域只使用有坐标的残基后，汇总误差相同。结构只取作者标识为 A 的链及首个模型，不含配体、其他链或随时间变化的信息。

[本地 v0.5 库](../../../outputs/properties/v5/local/properties.duckdb)的酶测定表中无分子动力学（MD）运行号或接触比例，Tm 视图也无已核对的配对轨迹或化学终点。本轮未检验 MD、化学监督、预训练蛋白语言模型或生成式设计的相对收益。

<a id="s3"></a>

## 参考值和结构匹配如何影响判断

按[训练来源表](../../../properties/sources/v6_audit/evidence.csv)隔离疑似重复参考值及插入记录，再将同一研究三个 pH 下的九项读数统一到[补充表 S2 第 17 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC6370780.1/41598_2019_39429_MOESM1_ESM.pdf#page=17)。其中三项读数改变了四个差距变化量。保留[逐行对照](../../../properties/sources/v6_audit/frataxin.csv)，未改写原始库。下表各行都重新训练，行间样本不同，不能把误差变化归因于模型改进。

|[开发集范围](results.json)|比较数|组数|零变化（°C）|联合固定惩罚（°C）|联合内层选惩罚（°C）|
|---|---:|---:|---:|---:|---:|
|按研究范围筛选|948|9|1.978|2.210|1.994|
|再隔离两篇参考值可疑来源|876|9|2.025|2.259|2.041|
|再隔离一篇插入记录，保留旧表|857|9|2.354|2.645|2.362|
|主分析，统一为补充表 S2|857|9|2.181|2.471|2.189|
|整篇剔除 S2 所属研究|848|8|2.376|2.692|2.385|
|只保留唯一精确匹配的结构|203|4|2.273|2.874|2.305|

[结构核对表](structures.csv)记录了上游列出的 12 个候选坐标及每个亲本的选择。先按结构链完整序列与亲本片段无缺口比对，优先保留登记号相同、片段唯一且完全相同的条目。严格子集包括 [1STN](https://www.rcsb.org/structure/1STN)、[1YCC](https://www.rcsb.org/structure/1YCC)、[3SSI](https://www.rcsb.org/structure/3SSI) 和 [1RGG](https://www.rcsb.org/structure/1RGG)。序列一致仍无法证实实验构建体、缓冲液和晶体环境一致。

其余五组仅作近似对照。按最少错配比例选择，允许不超过 3% 的错配，每个分析位置须有唯一对应坐标且原残基相同。比如 [1UBQ](https://www.rcsb.org/structure/1UBQ) 在前体中有九个完全匹配的片段，只有一个包含数据库所记位置。这组贡献 550 个比较，仍只按一组计权。其余近似结构为 [1BNZ](https://www.rcsb.org/structure/1BNZ)、[2LZM](https://www.rcsb.org/structure/2LZM)、[1GUY](https://www.rcsb.org/structure/1GUY) 和 [1EKG](https://www.rcsb.org/structure/1EKG)。

<a id="s4"></a>

## 如何复算并验收下一轮

每次入库前，数据整理人员需交付可追溯到同一测量协议的多位置、跨条件读数及构建体映射。评估人员随后更新组间重叠检查，分别统计有效组数和邻域差非零的比较数。增加同位点重复比较不能替代新亲本。待同批对照在多个亲本上稳定超过零变化后，再按[研究计划](../../../prd/multienvironment_dry_plan_2026-12-17.md)决定是否启用独立验证。

复算使用仓库根目录、Python 3.11、Biopython 1.88、NumPy、DuckDB、pytest 和本地锁定的数据。脚本核验输入摘要。坐标缓存若缺失会从 [wwPDB 归档](https://www.wwpdb.org/download/downloads)重新下载并核验解压后的文件摘要。归档变更会中止复算，须另存新版本并重新核查。

```bash
d=evaluations/2026-12-18/models_v6
PYTHONPATH=. .venv/bin/python "$d/contrast.py"
.venv/bin/python -m pytest "$d/test_contrast.py"
```

<a id="s5"></a>

## 原始记录和程序

- [results.json 汇总结果](results.json)和 [folds.csv 逐组误差](folds.csv)
- [structures.csv 结构核对表](structures.csv)和 [coordinates.json 坐标来源与摘要](coordinates.json)
- [contrast.py 对照脚本](contrast.py)和 [test_contrast.py 复算测试](test_contrast.py)
- [evidence.csv 审计决定](../../../properties/sources/v6_audit/evidence.csv)和 [frataxin.csv 同表转录](../../../properties/sources/v6_audit/frataxin.csv)
- [41598_2019_39429_MOESM1_ESM.pdf 补充资料第 17 页](../../../outputs/properties/v6/special/audit/41598_2019_39429_MOESM1_ESM.pdf)
- [properties.duckdb 冻结数据库](../../../outputs/properties/v5/local/properties.duckdb)和 [train.parquet 训练数据](../../../outputs/properties/v4/raw/data/subsets/mutation_tm/train.parquet)
- [multienvironment.py 原分组规则](../../../properties/multienvironment.py)和 [multienvironment_dry_plan_2026-12-17.md 研究计划](../../../prd/multienvironment_dry_plan_2026-12-17.md)
- [12 份 wwPDB 坐标与题录本地目录](../../../outputs/properties/v6/special/models/)。清单中的 SHA-256 对应解压后的 CIF 内容。
