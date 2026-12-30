# D4｜逐位更新未改变历史排序，按占比设计仍暂缓

2026 年 12 月 30 日。五个母体、24 个候选、15 组工况。按研究留出的逐位更新与静态矩阵相比，排名变化 0/24。两组按既有概率加权的残活均为 63.43%。D1 和 A3 尚未通过，未生成新序列，也未开展新功能实验。 [逐次记录](v1/results/2026-12-30/r01/design_eval.csv)

[方法与结果](#results) · [失败与下一轮](#limits) · [复算与来源](#files)

<a id="results"></a>
## 怎样比较，结果支持什么判断

先从旧概率表的 heldout 行[冻结排序](v1/results/2026-12-30/r01/ranks.csv)，再按母体和工况匹配原文读数。只对读数区间互不重叠的候选对判方向，预测同分计半。先按工况，再按母体等权。三个方案的方向一致率均为 77.79%。[独立核算](v1/results/2026-12-30/r01/parents.csv)保留读数上下限，逐母体与历史 expected.csv 核对。

| 母体 | 工况数 | 候选数 | 原版期望残活，% | 静态与逐位更新，% |
|---|---:|---:|---:|---:|
| BPN′ | 3 | 3 | 55.17 | 55.17 |
| BSP165 | 6 | 4 | 64.37 | 61.10 |
| BacPelA | 1 | 8 | 75.60 | 75.60 |
| GlcDH | 4 | 4 | 53.50 | 56.70 |
| XynR | 1 | 5 | 68.03 | 68.57 |

[按母体重抽 10,000 次](v1/results/2026-12-30/r01/summary.csv)，逐位更新减原版为 +0.096 个百分点，双侧 95% 区间 −1.850 至 +1.921。计时只覆盖读取既有概率后的排序与核算。

<a id="limits"></a>
## 哪些结论仍不能采用

历史评分器更新的是序列背景，缺少同一批候选的可核实构象占比。不能据此判定真实动态信息无用。历史研究曾用于方法选择，复核不构成前瞻盲测。[抽象双状态正对照](v1/results/2026-12-30/r01/control.csv)只验证加权排序在权重跨过 0.5 时能翻转。

下一轮只在上游通过后加入同条件实测状态权重，保持候选及工况不变。

<a id="files"></a>
## 从哪里复算和检查原件

在仓库根目录执行下列命令。临时目录重跑后逐项比较主实验的非计时结果，保留归档不变。

~~~sh
.venv/bin/python molecular_dynamics/database/frontier/verify_studies.py --repeat d4
~~~

[首轮规则](v1/PLAN.md) · [实验与判分](v1/run.py) · [输入和预测摘要](v1/results/2026-12-30/r01/freeze.json) · [判分回执](v1/results/2026-12-30/r01/receipt.json) · [环境与过程](../../../../prd/dynamic_protein_progress/2026-12-30-d2-e4.md#files)

[probabilities.csv](../../../../evaluations/2026-12-26/alkali_dynamic/probabilities.csv) · [measurements.csv 与 DOI](../../../../evaluations/2026-12-26/alkali_sampling/measurements.csv) · [expected.csv](../../../../evaluations/2026-12-26/alkali_dynamic/expected.csv) · [D1](../d1/README.md) · [A3](../a3/README.md)
