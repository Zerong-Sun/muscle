# 制剂与压力资料复核　单体读数可按时间对照，未补齐结合功能

2026 年 12 月 18 日，逐篇复核上期制剂组 15 篇、处理史组 6 篇候选。12 篇新增读数，7 篇仍需读图，2 篇无法用于本轮对照。新增 9 篇的 24 张原图。**两篇有可估读的多材料单体时间序列。另一篇有明确报告值，但只涉及一种材料。** 单体峰面积占比不能代替结合功能。

**目录**　[正文数值](#text)　[图形估读](#graph)　[其他测量](#other)　[验收与来源](#sources)

<a id="text"></a>

## 正文数值中哪些能够对齐

[双特异性抗体研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC11343937/)的体积排阻色谱（SEC）用 280 nm 相对峰面积测量纯度。按正文整理了 [26 个位置](monomer.csv)，共 9 种条件。其中 6 组有初始和至少两个后续读数，但有一处正文与图不符，保留 5 组。各组时间间隔并不相同。

- [图 2A](../../../outputs/properties/v8/work/form/figures/PMC11343937/40643_2024_796_Fig2_HTML.jpg)标示的 pH 5.5 第一天灰柱约在 92% 至 93% 之间，正文写 91.2%，与零时相同。原值保留，标为 `text_figure_conflict`。换液前样品不当作零时。
- [图 5](../../../outputs/properties/v8/work/form/figures/PMC11343937/40643_2024_796_Fig5_HTML.jpg)、[图 6](../../../outputs/properties/v8/work/form/figures/PMC11343937/40643_2024_796_Fig6_HTML.jpg)与[图 7](../../../outputs/properties/v8/work/form/figures/PMC11343937/40643_2024_796_Fig7_HTML.jpg)中同配方室温、1 mg/mL 的系列按一组保守合并。第 3 天取图 7 相关正文，第 7 天取图 6 相关正文。图 7 的室温标为 25 ± 1 °C。没有将其他图的室温自动填成这一精确范围。
- 图 6 高浓度组的单体面积占比在早期升高，但对应单体浓度下降。两个指标不能互换。

<a id="graph"></a>

## 怎样区分图形读数与作者直接报告的数字

[graph.csv](graph.csv)有 68 个估读点。按材料和配方逐条定位。纵坐标原点在图顶，100% 处为 `y100_px`，轴下端为 `ybottom_px`，按两点线性换算。保留两位小数便于复算，未声称测量有此精度。容差是人工选择的图上定位误差范围，不包括重复实验误差。尚未完成第二人独立读图。

| 原图 | 已提取的内容 | 读图限制 |
|---|---|---|
| [抗体一图 4](../../../outputs/properties/v8/work/form/figures/PMC4162492/gr4.jpg)、[抗体三图 5](../../../outputs/properties/v8/work/form/figures/PMC4162492/gr5.jpg)、[抗体四图 6](../../../outputs/properties/v8/work/form/figures/PMC4162492/gr6.jpg) | 40 °C 下 3 种抗体各 2 条曲线，共 44 点。纵轴为剩余单体比例。[原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4162492/)图注列出各材料共享的零时数值 | 图 4 改变 pH，图 5 和图 6 改变辅料。图 6 自第 3 周起。一般点取 ±4 像素，14 个重叠点取 ±6 像素并标为 `overlap`。图 5 的纵轴下限为 30%，与另两图的 90% 不同 |
| [抗体基质研究图 4](../../../outputs/properties/v8/work/form/figures/PMC8224624/pharmaceutics-13-00774-g004.jpg) | 中间一排为单体面积占比。2 种抗体各 4 种环境、3 个时点，共 24 点。容差取 ±2 像素，约 0.34 个百分点 | [原文方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC8224624/)将 30 分钟记为 T0d，`hour` 记录 0.5。组氨酸缓冲组与其他三组温度和 pH 不同。未将 5 °C 参考材料并入 |

两篇图中的局部编号 mAb1 各自独立。合并时必须把论文编号也作为材料标识的一部分。

<a id="other"></a>

## 其他 304 个表格或文字位置如何使用

[readouts.csv](readouts.csv)含 221 个直接报告位置、69 个图片表格数字、6 个作者拟合结果、3 个未检出、2 个缺报、2 个定义待核和 1 个文字冲突。它们有不同单位，不可合并成同一端点。

- [运输研究表 2–4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10710995/)的 10 个材料同时有浊度与粒子测量记录。两种粒子阈值在一个热处理组均为 NA。批次没有逐单元对齐。误差是表列标准差。
- [抗体探针原图表 2](../../../outputs/properties/v8/work/form/figures/PMC9291693/KMAB_A_2094750_ILG0001.jpg)直接印出 23 行、每行 3 个值，按印刷数字转录并保留负值。该项为[等离子体波长偏移](https://pmc.ncbi.nlm.nih.gov/articles/PMC9291693/)，不计为曲线估读。
- [片段聚集表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406249/)中热转变温度误差为三次测量的均值标准误，速率常数误差为拟合标准误。[单域抗体表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8523659/)的 Z18 解离常数与正文不符，标记冲突。[电荷馏分表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10519368/)按酶切方法分别记录。
- [压力原图 1](../../../outputs/properties/v8/work/form/figures/PMC5302320/foods-04-00229-g001.jpg)核对了 400 MPa 下两组变性指标的方向。[原文公式 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5302320/)所示面积比与变性比例的对应关系待核。图 2 的盐是在加压后加入，图 3 的力学比较同时改变 pH。[糖化泛素图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC5064455/)列的是拟合的变性压力中点。
- [酶热稳定研究图 3C](https://pmc.ncbi.nlm.nih.gov/articles/PMC10764553/)提供一个半衰期但无成组热转变温度。[脂肪酶研究图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10894483/)报告固定时间残活及相对热转变温差。不能将二者拼接成同一材料的热稳定性对照。

<a id="sources"></a>

## 如何核验原件和提取表

数据维护人员在每次入库前从仓库根目录运行以下命令。首个脚本对照已缓存的 PMC 元数据，校验 24 张图的 MD5 并生成 SHA-256 索引。缺失原图时在首行末尾加 `--fetch`。第二个脚本核对 21 篇原文摘要和图文件，按表格单元、正文位置及固定像素坐标复算。图的人工定位和文字判读仍需独立复核，更新时另存批次。

```bash
.venv/bin/python properties/sources/v8_form/media.py
.venv/bin/python properties/sources/v8_form/extract.py
```

[review.csv 判读清单](review.csv) · [figures.csv 图片与许可](figures.csv) · [media.py 原图校验](media.py) · [extract.py 复算逻辑](extract.py) · [documents.csv 原文路径](../v6_literature/documents.csv) · [制剂组初审](../v7_form/review.csv) · [处理史组初审](../v7_history/review.csv)
