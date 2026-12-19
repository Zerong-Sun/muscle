# 抗体结合复核 v0.8　新增三篇等距时序，读图误差限制了结论

2026 年 12 月 18 日，复查上期 18 篇候选，并核对本轮另行归档的 3 篇抗体制剂研究。**三篇新增论文可辨识 12 条等距曲线，但只涉及 3 个产品。** 48 个有明确小时数的点中，39 个与邻近曲线标记相距不超过 7 像素。只能作读图敏感性分析。原始表格、带数字标签的图和按像素估读的曲线分开存放。

**目录**　[新增时序](#extra)　[旧候选](#prior)　[读图与误差](#graph)　[复核与来源](#sources)

<a id="extra"></a>

## 哪些新增曲线具有相同时间间隔

[extra_binding.csv](extra_binding.csv) 取各论文的相对结合活性。三篇原文表 1 都以各自的标准品为分母。起始值可以高于或低于 100%，没有重新缩放。中和效价和抗增殖效价未并入。下表仅统计明确以日或周计时的 48 个图估读位置。

| 原文与原图 | 论文内条件 | 可读天数 | 曲线与点数 |
|---|---|---|---:|
| [SB5](https://pmc.ncbi.nlm.nih.gov/articles/PMC6824449/) · [图 2a](../../../outputs/properties/v8/work/chem/PMC6824449_2.jpg) | 已储存 36 个月的三个批次，25 °C。以荧光共振能量转移法（FRET）测 TNF-α 结合 | 0、14、28 | 3 条，9 点 |
| [SB3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6824460/) · [图 9b、9c](../../../outputs/properties/v8/work/chem/PMC6824460_9.jpg) | 稀释液 5 °C 和 25 °C。每档三个批次，FRET 测 HER2 结合。批次和浓度对应，不能分开估计 | 0、7、14、21、28 | 6 条，30 点 |
| [SB11](https://pmc.ncbi.nlm.nih.gov/articles/PMC10011347/) · [图 2f](../../../outputs/properties/v8/work/chem/PMC10011347_2.jpg) | 5 °C，两批次、三组容器条件。第二批次有两种容器。酶联免疫吸附法测 VEGF 结合 | 0、21、42 | 3 条，9 点 |

SB3 优先使用 7 至 14 天。14 至 28 天复用同一条曲线，不独立计数。SB11 的 98 和 99 天涉及末段换温及点位重叠，未取。另有[图 1f](../../../outputs/properties/v8/work/chem/PMC10011347_1.jpg)三批未开封制剂的 0、1 和 2 月，共 9 点。方法以月计，图中横轴以日计，不假设一月等于 30 天。保留 `time_month`，`time_h` 留空，标记 `month_only`。这些资料没有直接复现原来 40 °C 下用表面等离子体共振（SPR）测量的场景。

<a id="prior"></a>

## 上期 18 篇有多少能复核功能变化

[review.csv](review.csv) 按篇列出证据。12 篇取到了新数值，5 篇的时间、分离组或功能口径与本轮任务不符。剩余[一篇图 5](../../../outputs/properties/v8/work/chem/9709354_5.jpg)是脱酰胺与碎片曲线，误差棒重叠，未估读。

- **找到一项不同间隔的功能测量。** [mAb-a 原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10215015/)表 1 报告起始和第 5 天的电荷与化学指标。[图 4A](../../../outputs/properties/v8/work/chem/f4.jpg)按未处理样品归一化，使用流式细胞术测相对细胞结合效力。图中只读出 0、48 和 120 小时的 9 个点。方法另提到更早的取样时间，首个点仅按横轴原点记录。pH 5、6、7 分别使用不同的缓冲剂。三条曲线来自同一个材料，末次时间为 48 小时的 2.5 倍。单列在 [facs.csv](facs.csv)。
- **发现一处标签冲突。** [另一篇原文表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10525203/)和正文将化学分离组记作 A 至 F，而[图 6B](../../../outputs/properties/v8/work/chem/10525203_6.jpg)的六个柱顶有直接标注的效价，横轴却为 B 至 G。24 个化学值及 6 个效价值均标为 `fraction_conflict`，不能按位置或部分同名组拼接。
- [readouts.csv](readouts.csv) 共 275 格，258 格有值，其中包括上述 30 个冲突值和一项梯度备注。另有 8 格未见热转变峰、5 格未检出、4 格不适用。读数包含同一材料的分项及合计，不应直接相加。其中[冻干制剂表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8541347/)的 39 项残余水分读数仅作配方资料。

<a id="graph"></a>

## 读图时如何处理曲线重叠

原图左上角为像素原点，向下为正。按图示符号及相连的线段读取中心，按纵轴两个刻度作线性换算，报告至整数百分点。旧候选图 4A 以纵坐标 57 和 242 对应 100% 和 40%，设正负 2 个百分点读图范围。新图的两刻度、每个点的坐标及批次映射可在 [extra.py](extra.py) 核对。原图与文件校验值见 [figures.csv](figures.csv)。

新图先留正负 3 个百分点，SB5 的标记较大，留正负 4 个百分点。在同一横坐标上，如其他曲线中心与它相距不超过 7 像素，标为 `near_overlap=1`，区间至少覆盖这些中心值各自再向外 2 个百分点。上下界仅表示所选读图扰动范围，不是实验误差、统计置信区间或批次归属保证。遇到重叠，不宜报告精细的批次差异。重新执行脚本只能复核标记后的换算和文件一致性，仍需第二位读者独立核图。

<a id="sources"></a>

## 如何复算与查找原件

更新前从仓库根目录依次执行以下命令。第一条校验 18 篇对应的原件并从 XML 与补表重算，第二条核对另外三篇的像素记录及 19 张原图的文件清单。脚本默认逐字节比较现存文件。输入有变动时另存版本，不覆盖旧档。

```bash
.venv/bin/python properties/sources/v8_chem/extract.py
.venv/bin/python properties/sources/v8_chem/extra.py
```

- [上期判读 review.csv](../v7_chem/review.csv) · [上期原件 documents.csv](../v6_literature/documents.csv) · [本期新增原件 documents.csv](../v8_external/documents.csv)
- [原图索引 figures.csv](figures.csv) · [逐表提取 extract.py](extract.py) · [新增读图 extra.py](extra.py)
- [转变峰与高分子组分补充表 S1 和 S6](../../../outputs/properties/v6/documents/20261218/open/PMC10761137/KMAB_A_2292688_SM2308.docx) · [逐篇结论 review.csv](review.csv) · [原表值 readouts.csv](readouts.csv) · [流式曲线 facs.csv](facs.csv) · [其他相对结合曲线 extra_binding.csv](extra_binding.csv)
