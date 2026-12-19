# 工业酶 28 篇补证　4 组有多时点正文读数，图估值单列

2026 年 12 月 18 日，逐篇核查[上期工业酶待补证清单](../v7_enz/review.csv)。从 3 篇正文得到 4 组可用的早晚读数，另从 7 篇曲线估读 30 组时长翻倍的相对活性。**没有新的研究满足同时报告参照材料、热转变温度与确切同温失活半衰期的要求。** 同一项研究可能贡献多条曲线，不能把这些曲线当作独立研究。酶活性数据也不能直接验证抗体结合预测。

**目录**　[正文证据](#reported)　[曲线估读](#curves)　[核查与来源](#sources)

<a id="reported"></a>

公开清单使用仓库相对路径。从仓库根目录执行 `cp -n properties/sources/v8_enz/portable/graphics.csv properties/sources/v8_enz/graphics.csv` 后可核对本地原件。原发布机的 graphics.csv 含绝对路径，参与历史版本哈希校验，请保留已有文件。

## 哪些正文结果可以配对

[timepoints.csv](timepoints.csv) 保存 18 个正文百分比，含 11 个可用值、6 个图文冲突值及 1 个时长待核值。筛选时先取 `quality=reported`，再按 `series` 分组，只保留有两个或更多时点的组。每个百分比都保留图号、原始数字和 XML 正文段落位置。文中未逐点给出误差时，不把图示误差棒换成精确标准差。

| 原始证据 | 可配对的时间 | 限制 |
|---|---|---|
| [图 4B 及结果](https://pmc.ncbi.nlm.nih.gov/articles/PMC7063977/) | 两组分别为 60 到 90 分钟、75 到 90 分钟 | 另外两组早期文字与图中位置不符，仅剩一个可用时点 |
| [图 1d 及结果](https://pmc.ncbi.nlm.nih.gov/articles/PMC8520190/) | 10 到 30 分钟 | 其他材料只有一个明确报告的时间点 |
| [图 6A 及结果](https://pmc.ncbi.nlm.nih.gov/articles/PMC9583313/) | 游离组 7、10、14 天 | 正文另提及两周，30 天待核。固定化组在多个时点与图文不符，整组隔离 |

上述时间均已换算为分钟。时长为两倍的正文对只有第 7 到 14 天一组。游离组原始百分比以初始活性为分母。储存稳定性与高温热失活的机制可能不同，分析需单列。

<a id="curves"></a>

## 图中估计值如何复查

[graph_points.csv](graph_points.csv) 的 60 点全部标为 `graph_estimate`，只用于探索性复核。表内保存图中像素位置和纵轴刻度。以原图左上角为原点，将标记中心与零点的纵坐标差除以零点与 100% 刻度之差，再乘 100，取整到百分点。横轴时间按标记及图注读取。每条曲线选择一对有独立标记、时长翻倍的时点。选择发生在查阅图形后，未覆盖全部曲线与条件。

`readout_3px_pp` 表示纵坐标上下移动 3 像素时读数的变化量，单位为百分点。这个量只描述读图敏感性，不能替代研究中的重复误差。图上近零和高于 100% 的点保留原有尺度。尚未由第二人独立复读，不用于精确半衰期拟合。

| 原图 | 组数 | 复核要点 |
|---|---:|---|
| [图 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC10201518/) | 2 | 空心与实心圆分开，读观测点而非拟合线 |
| [图 3a、b](https://pmc.ncbi.nlm.nih.gov/articles/PMC6479618/) | 6 | 同一材料两种底物分别保留 |
| [图 4C、D](https://pmc.ncbi.nlm.nih.gov/articles/PMC7160368/) | 8 | 底物与温度均不同，近零点可能重叠 |
| [图 5A](https://pmc.ncbi.nlm.nih.gov/articles/PMC8116177/) | 4 | 只读无盐组 |
| [图 7](https://pmc.ncbi.nlm.nih.gov/articles/PMC8929556/) | 2 | 两种制备物分开 |
| [图 2F](https://pmc.ncbi.nlm.nih.gov/articles/PMC9459120/) | 3 | 图 2E 为固定时长的温度系列，未合并 |
| [图 4C](https://pmc.ncbi.nlm.nih.gov/articles/PMC9669568/) | 5 | 图 6 转变温度增幅在原文中有算术矛盾，未用作标签 |

<a id="sources"></a>

## 如何复算并核查待补证理由

[review.csv](review.csv) 中 10 篇已取数，5 篇仍需读图，9 篇端点或时长不匹配，4 篇存在待确认的图文矛盾。27 篇共 35 份原图的版本链接、SHA-256 和本地路径见 [portable/graphics.csv](portable/graphics.csv)，均为正文配图。余下 1 篇采用[补充 PDF 第 11 页图 S10](../../../outputs/properties/v6/documents/20261218/open/PMC5355875/srep44067-s1.pdf#page=11)。

资料维护人员每次更新前，在仓库根目录运行 `.venv/bin/python properties/sources/v8_enz/extract.py --images`。脚本核对 28 篇原文、35 份配图与一份补充 PDF 的文件摘要，检查正文数字、图坐标换算、时长及分区。人工判读的曲线身份和坐标仍需独立核对。新增读数另存新批次。

[extract.py 核查程序](extract.py) · [原文及补件清单 documents.csv](../v6_literature/documents.csv) · [原始题录 papers.csv](../v6_literature/papers.csv) · [上期研究报告](../../../evaluations/2026-12-18/v7/README.md)
