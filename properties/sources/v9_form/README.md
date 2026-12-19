# 制剂与压力资料 v0.9　补回 19 组化学与物性估读，仍缺同组功能值

2026 年 12 月 19 日，回查[上期清单](../../../evaluations/2026-12-18/v8/followup.csv)中制剂、压力等 7 篇及化学 1 篇。8 篇均补到数值。[英夫利昔单抗原图](../../../outputs/properties/v8/work/chem/9709354_5.jpg)可以按温度与日期对齐两种读数，其中 7 组的标记重叠。压力补件还提供 352 个物性表格位置。没有新增可直接验证半衰期或结合功能的完整测量组。

**目录**　[化学与物性](#pair)　[压力与酸碱](#pressure)　[其他图表](#charts)　[核验与原件](#check)

<a id="pair"></a>

## 两种测量能按什么条件配对

[原文表 1 与图 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9709354/)给出同一产品 Remicade 的加速储存数据。[paired.csv](paired.csv)按温度和日期对齐图 5A 的 N57 脱酰胺比例及图 5B 游离链碎片比例。30、35、40 °C 各有 5 个非零时间点，45 °C 有 4 个。两者分母不同，不能相加。原文没有逐重复配对，不能据此推断因果关系。图 4 是另一批样品，图 7 是模型预测，均未混入。

- 19 组中 12 组标记为 digitized，7 组标为 overlap。后者包含低温早期点，须有独立复读或原表才能判断中心值。零时未检出碎片没有填成零。
- 纵坐标以原图像素计，从上到下增加。图 5A 的 0% 与 15% 对应 172.5 与 7 像素。图 5B 的 0% 与 2% 对应 172.5 与 3 像素。按 3 像素变化，分别相当于约 0.27、0.035 个百分点。重叠时按 5 像素检查。该范围只评估读图偏移，无法覆盖误认曲线或实验波动。
- 45 °C 第 15 天的脱酰胺估读约 8.6%，40 °C 第 30 天碎片估读约 1.6%，均与原文结果段的近似值一致。[补件 DOCX](../../../outputs/properties/v6/documents/20261218/open/PMC9709354/216_2022_4396_MOESM1_ESM.docx)的等转化曲线未用作重复。

<a id="pressure"></a>

## 压力记录怎样保留处理历史

[乳清蛋白与果胶原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10705890/)的[补件 ZIP](../../../outputs/properties/v6/documents/20261218/open/PMC10705890/foods-12-04217-s001.zip)含 foods-2700030-supplementary.pdf。第 2 至 7 页的 S1–S6 可直接读取均值、标准差及显著性字母。[pressure.csv](pressure.csv)收录 352 个原表位置。其中 296 个为直接读数，表 S2 有两个区块均使用 HM0 至 HM3 标记，56 个读数保留原值并隔离，不能擅自将第二组归给另一种果胶。正文统计段说明每组有三次重复。

[图 4 与图 5 对应的原表](pressure.csv)分别记录复合物和后续经热处理的颗粒。处理 pH 固定为 4.5，终点 pH 单独记录。在终点也为 4.5 时，表 S3 的 WHM1C 粒径为 264.5 ± 21.3 nm，表 S5 的 WHM1P 为 407.5 ± 26.6 nm。两者在处理阶段上有差别。缺少相反顺序的测量，不能用这组数据证明顺序效应。未加压组的压力栏留空。表中疏水性保留原尺度 ×10⁵。

<a id="charts"></a>

## 其他六篇的读数能支持哪些比较

[graph.csv](graph.csv)收录 136 个位置。17 项按原图的数字标签转录，1 项有图文冲突，96 项为估读，另 22 项存在标记重叠。每条估读保留原图坐标及纵轴两处刻度，文件中的小数位只用于复算。

| 研究与原件 | 位置数 | 取值范围和限制 |
|---|---:|---|
| [热转变与残活图 3–4](https://pmc.ncbi.nlm.nih.gov/articles/PMC9408933/) | 22 | 同序 11 组分别按两幅图的上半段坐标换算。固定时间残活不能换算半衰期。[补件表 S1](../../../outputs/properties/v6/documents/20261218/open/PMC9408933/ijms-23-08963-s001.zip)是模拟指标 |
| [完整抗体图 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC10561141/) | 24 | 两种 pH 各 6 档标称离子强度，横轴按对数刻度识别，第二维里系数与扩散相互作用参数分别用左、右轴。[补件](../../../outputs/properties/v6/documents/20261218/open/PMC10561141/jp3c03928_si_001.pdf)还含拟合参数 |
| [抗体拐点与质量光度图 6–7](https://pmc.ncbi.nlm.nih.gov/articles/PMC12510943/) | 18 | 独立 scFv1 在图例标 67 °C，结果段为 66 °C，保留冲突。质量光度的计数和百分数来自同一组峰。[补件](../../../outputs/properties/v6/documents/20261218/open/PMC12510943/Supplementaryfile1.docx)另有多浓度结果 |
| [制剂翻转图 6E–F](https://pmc.ncbi.nlm.nih.gov/articles/PMC13736479/) | 16 | 按容器与顶空分开取体积排阻色谱单体面积橙色柱，不取超速离心虚线。[补图 S1](../../../outputs/properties/v6/documents/20261218/open/PMC13736479/NIHMS2216497-supplement-Supplement.pdf)为另一种检测 |
| [辅料研究图 10B–C](https://pmc.ncbi.nlm.nih.gov/articles/PMC9572940/) | 32 | 四种配方在四个时点有碎片与单体回收率，两者分母不同。[补件 S4](../../../outputs/properties/v6/documents/20261218/open/PMC9572940/molecules-27-06497-s001.zip)的电荷组分无法指定单个位点修饰 |
| [乳球蛋白与阿拉伯胶图 3a](https://pmc.ncbi.nlm.nih.gov/articles/PMC7504125/) | 24 | 三种体系各 8 个 pH 位置的 ζ 电位。图 4 的混合物浓度不同，不能跨图拼成同一测量 |

<a id="check"></a>

## 如何复算和更新

资料维护人员在新版本入库前从仓库根目录运行以下两项。第一项核验本批新增的 15 张原图，第二项校验原文和附件摘要、重建补表与图点并逐字节比较。脚本复算坐标到数值的换算，曲线身份和像素点仍需独立读者复核。若取得原始数表，保留本版并另开批次。

```bash
.venv/bin/python properties/sources/v9_form/media.py
outputs/properties/v6/cache/env/bin/python properties/sources/v9_form/extract.py
```

[逐篇 review.csv](review.csv) · [采集 media.py](media.py) · [提取 extract.py](extract.py) · [本期原图 figures.csv](figures.csv) · [前期制剂原图](../v8_form/figures.csv) · [前期化学原图](../v8_chem/figures.csv) · [原文与补充材料 documents.csv](../v6_literature/documents.csv)
