# 工业酶补证 v0.9　五篇补得曲线，四篇仍有图文冲突

2026 年 12 月 19 日，按[上期补证清单](../../../evaluations/2026-12-18/v8/followup.csv)回查 9 篇工业酶研究。**5 篇补出 21 条曲线的 52 个残余活性图点。4 篇需原始数据澄清。** 没有新增可直接用于热转变温差与失活半衰期主比较的成对实测值。既有原件均未改动。

**目录**　[可读图点](#points)　[冲突记录](#conflicts)　[复算与原件](#files)

<a id="points"></a>

## 哪些图点可以用于补充分析

[graph_points.csv](graph_points.csv) 按论文、原图分区、材料、条件和时间保存。40 个常规估读点涉及 15 条曲线，其中 12 条按温度分组，3 条按酸碱分组。另有 8 个点接近其他曲线，2 个点的时间只能粗估，2 个点所在曲线有图文冲突。后 12 个点保留专门标记，不与常规估读合并。

| 原件 | 点数 | 判读依据 |
|---|---:|---|
| [木聚糖酶图 3B、3C](../../../outputs/properties/v8/work/enz/PMC11430584-3.jpg) | 12 | 横轴刻度间隔不等，两图起始后的第一个标签分别是 3 和 2.5 分钟。按标签逐个对应。图 3C 中两条高值曲线即便在后期仍接近，4 个点标为 near_overlap |
| [淀粉酶补图 S10，第 11 页](../../../outputs/properties/v6/documents/20261218/open/PMC5355875/srep44067-s1.pdf#page=11) | 20 | 同为含钙、不溶性底物的测量。每条曲线记录约 30、60、300、600 分钟，后两点仅补查长时间变化。五条曲线各只代表一种材料 |
| [脂肪酶图 2b](../../../outputs/properties/v8/work/enz/PMC11156721-2.webp) | 6 | 只读时间轴上的 30 和 60 分钟。40 °C 曲线有起点与末点问题，两点均标为 figure_conflict |
| [脂肪酶图 9d](../../../outputs/properties/v8/work/enz/PMC9091645-9.jpg) | 2 | 两个方形标记只按线性横轴估计为 120 和 240 分钟，横向 3 像素约合 12.6 分钟。标为 time_estimate，不据此断定精确等距 |
| [脂肪酶图 3D、3F](../../../outputs/properties/v8/work/enz/PMC9817002-3.jpg) | 12 | 酸碱图取五条曲线，温度图只取分离明显的一条。各读 1 和 2 小时。酸碱图中两条曲线的早期标记部分重合，4 个点单列 |

所有时间均换算为分钟。纵轴按原图百分比读取，保留可能超过 100% 的读数。图点来自同一研究，不能按点数估计独立研究数量。只做了本轮坐标判读与原件核对，尚未完成第二位读者独立数字化。

<a id="conflicts"></a>

## 哪些证据仍需原始记录

[conflicts.csv](conflicts.csv) 单列 8 个定位点，均不作为评估标签。表内引用的正文段落序号按 XML 的 body 内所有 p 节点顺序计数，含嵌套段落。四篇未解决文献的补件也未找到可直接替代争议测量的数值表。

- [图 3c 与 3d](../../../outputs/properties/v8/work/enz/PMC6556019-3.jpg) 同为 60 °C 标记，蓝线在半小时约 96% 和 71%。[原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6556019/)另提 65 °C，不能直接据此重命名图 3d。
- [图 8](../../../outputs/properties/v8/work/enz/PMC11438973-8.jpg) 的曲线终点约为 72 小时，[正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11438973/)却写 96 小时。早期游离组图值和正文换算值也不一致。
- [图 3B](../../../outputs/properties/v8/work/enz/PMC11277018-3.jpg) 蓝线末点约为 86%，[正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11277018/)为 75%，后者接近图示误差棒下端。图上误差棒下端不能替代均值。
- [图 3](../../../outputs/properties/v8/work/enz/PMC3462767-3.jpg) 方形标记在 10 分钟时剩余约 8%，[原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3462767/)称约 95%。可能混淆剩余和损失，未改写原文。即使[图 4](../../../outputs/properties/v8/work/enz/PMC3462767-4.jpg)有热转变信息，仍不能构成可靠的时间配对。
- 上述四篇之外，已取数的[图 2b 研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC11156721/)中 40 °C 曲线零时约 74%，末点约 89%，正文概述为 80%。只隔离该条曲线。

<a id="files"></a>

## 如何复算与核对原件

资料维护人员在刷新前从仓库根目录运行 `.venv/bin/python properties/sources/v9_enz/extract.py`。脚本检查原件的 SHA-256、九篇题录覆盖、人工选点坐标的换算、争议文本及导出表的字节一致性。它不替代原图上的人工判读。若有补证，另存新批次，保留旧版定位。

原点取图像左上角，向下为 y 正方向。用 100 乘以零刻度和读数点的纵坐标差，再除以零刻度和百分之百刻度的纵坐标差。readout_3px_pp 表示上下 3 像素对应的百分点变化，不是实验置信区间。补图 S10 使用 pdftoppm 以 144 dpi 渲染未经裁切的整页，横轴零点为 315 像素，600 分钟为 795 像素。

[review.csv 逐篇结论](review.csv) · [graph_points.csv 图点](graph_points.csv) · [conflicts.csv 隔离点](conflicts.csv) · [extract.py 复算程序](extract.py) · [上期 graphics.csv 图件来源](../v8_enz/graphics.csv) · [原文和附件 documents.csv](../v6_literature/documents.csv) · [题录 papers.csv](../v6_literature/papers.csv)
