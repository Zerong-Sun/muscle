# 食品蛋白酸碱处理复核｜174 项读数仅用于材料或流程比较

2026-12-29 · F 组 · [任务书](../../../../prd/alkali/ph_window_tasks/F.md)

本次逐项核对了 12 篇研究。原表 78 个位置全部有值，另从 5 篇取得 96 项处理、复测和参照读数。**单链训练标签新增 0 条。** 同一研究内可按配方、处理顺序和分母比较，提取得率、上清溶解性、剩余样品结构占比需分开。[数量核查](summary.json) · [读数（本地）](../artifacts.csv) · [比较（本地）](../artifacts.csv)

[证据与缺口](#evidence) · [比较规则](#compare) · [交接](#handoff) · [复算与来源](#checks)

<a id="evidence"></a>
## 01　哪些记录已经逐项核实？

| 范围 | 结果 | 使用限制 |
|---|---|---|
| F00 原表 | 7 篇、78 个[原始位置](../../ph_window/primary/cells.csv)。16 参照与 62 处理，按处理方向为 16 酸、46 碱，按指标为 47 个 α 螺旋比例和 15 个溶解性指数 | 78 个均值与误差成对，误差不另算样本。19 个复配物表值未明示 ± 的统计含义 |
| F01 扩展 | 5 篇、96 项，其中 10 个表格数值、13 个正文数值和 73 个读图区间。包括 13 个参照、5 个流程比较基准及 1 个曲线内锚点 | 原始表和正文记录在 [selected_cells.csv（本地）](../artifacts.csv)，图读见 [figure_axes.csv](figure_axes.csv) 和读数表的像素字段。不能把 96 项解释成独立材料 |
| F02 初筛 | 72 项逐条处置，29 优先复核、32 暂缓、11 排除，进入数值表 0 项 | 题名初筛结合 Europe PMC 的摘要相关句。71 个开放摘要有长度和哈希记录，另 1 条题名已足以排除。只将有相关句的记录标为摘要初筛。见 [筛查记录](screening_log.csv) |
| 本地另列 | Accardo 乳清（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/accardo-whey-intact-signals/README.md`） 的 15 条件为检出类证据。Su 蛋清（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/su-ovotransferrin-extraction/README.md`） 的 5 个提取条件与 1 个结合参照不属于三阶段损伤测量 | 两项均保留旧位置。前者不能用条带有无代替完整回收率，后者的凝胶纯度和提取得率分母不同 |

**F00 的计量区别。** [花生表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11545115/#foods-13-03467-t001)和[甜瓜籽表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11396366/#t0005)使用圆二色谱。后者单独转换后回调明确，联用处理组的回调及总时间未确认。[豌豆分离物](https://pmc.ncbi.nlm.nih.gov/articles/PMC9352455/#t0005)、[葵花籽组分](https://pmc.ncbi.nlm.nih.gov/articles/PMC13195590/#t0005)、[豌豆湿提取物](https://pmc.ncbi.nlm.nih.gov/articles/PMC12810341/#tbl1)与[马铃薯和蛋清复配物](https://pmc.ncbi.nlm.nih.gov/articles/PMC13512436/#gels-12-00686-t001)按红外光谱方法登记。复配物表中合并首列使实际单元格位置随行变化。同一中性参照只保留一条。

**F01 的新增范围。** 五篇均已核对原文、表格或图和方法。在核查的 PMC XML 中均未见独立补充材料块。只纳入与溶解、提取及物理状态相关的选定读数。

| 研究 | 项数 | 测量范围 |
|---|---:|---|
| [绿豆分离物图 1 及正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12870881/) | 6 | 溶解性、ANS 表面疏水性各 3 个值，含乳清参照。处理组先移除不溶物，后续复溶不能证明总量恢复。摘要和正文对最高溶解性排序不一致，取正文明确数值。排除模拟的二级结构 |
| [鲑鱼残余物表 5、8](https://pmc.ncbi.nlm.nih.gov/articles/PMC13763306/#foods-15-03947-t005) | 4 | 两条工艺各有得率和复溶指标。pH 11 用于提取，5.5 用于沉淀，9 用于复溶试验。表 5 的 g/100 g 分母未完全明确 |
| [黄鳍金枪鱼卵图 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6392840/#fsn3793-fig-0003) | 56 | 五种鱼卵材料及两个外部参照，各有 7 个测量 pH 和 1 个未调 pH 条件。7 个正文点优先于图读值。未调 pH 和调到 7 分开登记 |
| [油菜籽图 2A](https://pmc.ncbi.nlm.nih.gov/articles/PMC8227346/#foods-10-01283-f002) | 4 | 去酚和未去酚背景分别配对。正文所说的 58% 改善不能当作柱高 |
| [猪脑蛋白图 1b、表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8909572/#foods-11-00695-f001) | 26 | 匀浆在各 pH 的 20 个上清读数以 g/100 g 样品计。另列两条提取路线的干物质得率、残余血红素蛋白和染料结合量 |

<a id="compare"></a>
## 02　同一处理组为何可能有两条比较？

[乳蛋白表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9272034/#t0005) 中，同一乳蛋白浓缩物的 pH 8 和 12 组均经过超声及回调，溶解性指数为 96.21% 和 99.72%，相差 3.51 个百分点。**这是同制剂、同流程的描述性差异。** 该指标采用干燥后上清与未离心液的重量比。若改用原样 93.35% 作参照，超声与处理时间也变了，不能将差值全部归因于 pH。比较表保留这两对记录，混杂项不算差值。

共 220 条比较，139 条为预定参照，81 条为补充对照。96 条同背景不同 pH，4 条仅改变共处理步骤，3 条为不同提取路径，25 条有共同变化的因素，92 条背景未能充分核实。各比较共享读数，不能当作 220 次独立重复。同背景比较仍可能有盐浓度或制剂差异，只能描述同一研究内的条件关联。

图读取原图左上角为坐标原点，按两刻度线性换算。手工定位端点或点心，容差取 ±3 原始像素，范围向外取整至 0.1 个纵轴或横轴单位。图读区间表示定位容差，不是统计置信区间或作者标准差。正文有对应值时保留正文，像素位置仅作校验。图中的统计误差条未转为数值。

<a id="handoff"></a>
## 03　如何交给其他窗口？

- **A** 以 study、material_id、arm、endpoint 和 source_locator 追溯。共 23 个研究内材料编号，包含外部参照。按 DOI 和 PMCID 查重，86 个来源有 86 个 DOI，未匹配 V10 目录、两档基准来源及回调面板。去重只证明标识级差异，跨文同名原料的批次是否相同待核。
- **G** 先筛 kind 为 ph_matched，再限制到同材料、同阶段、同指标。hours 的含义由 hours_basis 限定，可能只是一段搅拌时间。对有图读的比较使用原值区间。不能直接把这些指标放入抗体回调面板的阈值规则。
- **H** 用研究、材料编号和共享参照建立关联。primary 表示预设参照关系，不代表独立性。所有记录的 single_chain_eligible 为 0。
- **B、C、D** 在筛查表按 route 检查 8 条跨组候选。黄鳍金枪鱼卵研究中的两种外部参照可转 C 核品类、纯度和链证据，尚不能授予单链身份。未将任何混合物结果复制给组分。

<a id="checks"></a>
## 04　如何复算与验证？

从项目根目录运行。默认命令只读核对现有交付物。V10 复查另需项目本地 DuckDB。原始 XML 和图未复制到项目中。

```sh
f=evaluations/2026-12-29/ph_window_runs/F
.venv/bin/python -B "$f/build.py" --check-v10
.venv/bin/python -B -m unittest discover -s "$f" -p test_f.py -v
.venv/bin/ruff check --no-cache "$f"
```

若要刷新外部来源，在空子目录执行 `collect.py --out "$f/refresh"`，可加 `--xml-dir` 指向本地 PMC XML 缓存。对照 [source_versions.csv](source_versions.csv) 的原文 SHA-256、[abstracts.csv](abstracts.csv) 的摘要哈希及 [decisions.tsv](decisions.tsv) 的人工初筛记录。在线索引更新时先核差异。离线重建使用 `build.py --out "$f/replay"`，需使用空目录。源库不变。

**来源与使用范围。** [任务输入](../../../../prd/alkali/ph_window_tasks/inputs/F_sources.csv) · [原始表格索引](../../ph_window/primary/papers.csv) · [数值定位规则](../../ph_window/primary/inspect_nonenzymes.py) · 乳清检出表（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/accardo-whey-intact-signals/intact_protein_detection.tsv`） · 卵转铁蛋白转录表（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/su-ovotransferrin-extraction/ph-series.tsv`）。论文许可按原文逐项列明，含 BY-NC 和 BY-NC-ND。本地研究审查不授予额外许可，数值明细、比较表和衍生数据在核实许可前保留本地。F02 的许可字段仅取检索元数据，使用前仍须核原文。
