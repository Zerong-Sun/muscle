# C　碱侧补查发现 5 组候选工况，尚未补出同背景 pH 梯度

2026-12-29 执行并核验同日快照。原有 **105 个碱侧条件组、69 个研究内材料**，其中 1 个材料有多个碱侧 pH。补查后可另列 5 组工况完整的单点候选，暂不并入 A。严格口径新增亲本、可训练条件、同背景碱侧梯度均为 0。最优先补牛乳球蛋白 B 的实际暴露时长、加样后 pH 与离子强度。

[覆盖与去重](#coverage) · [补查结果](#evidence) · [如何复核](#checks) · [交接与来源](#sources)

<a id="coverage"></a>
## 原有覆盖如何去重？

在 [groups.csv](../../ph_window/groups.csv) 取 `partition=base`，按研究、材料、处理臂、pH、温度及小时数匹配 [A 登记表（本地）](../artifacts.csv)。105 组含 98 个物理值和 1,334 个化学值。pH ≥ 10 的 14 组均只有物理值，卵清蛋白占 8 组，Okuda 占 6 组。数值个数与独立样品数须分开。

- [Okuda 原文](https://doi.org/10.1093/jb/mvag023) 对应 补表 3（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/okuda-fcgriia-p12/soluble_protein.tsv`） 的 16 行全部匹配。PT 与 Y59F 各有两档 pH、3 个正时长，合计 12 组，另有 4 个零时刻。pH 5.5 仅作对照。指标限于过滤后可溶浓度。
- [Lu 原文](https://doi.org/10.1080/19420862.2018.1548233) 按 A 的材料、位点及补表 S2 位置区分 48 组、57 个数值和另 1 条上界记录。后者在 [A 辅助表（本地）](../artifacts.csv)，未以 0 或上界代入。未重新逐格核对外站补表。
- [Yamasaki 图 1 和表 II](https://doi.org/10.1074/jbc.M305926200) 中溶液的两个热转变温度与 A 的同一差值逐项匹配。新增晶体复溶液读数和两个晶体分子的解析长度共 3 项，归同一处理，存在选择性回收。

[缺口表](alkaline_gaps.csv) 按研究内材料、指标与位点拆为 272 行。每行的 `all_ids` 可回查 [证据表（本地）](../artifacts.csv) 的 `readout_id`。前者的 `old_ph` 和 `additional_ph` 分别列 A 和补查材料的已知碱侧 pH，后者包括辅助记录。时长为小时，原始时间见 `time_original`。数列各自去重，不能按列位置配对。空值按 `missing`、`limits`、`reason` 理解，未报告的原液或复测 pH 留空。

<a id="evidence"></a>
## 哪些证据有进一步核实的价值？

| 来源 | 可回查结果 | 准入限制 |
|---|---|---|
| [Yamamoto 图 1](https://doi.org/10.1271/bbb.67.830) | 3 组 pH 9.9 的热转变和独立参照 | 同一亲本的完整、预切口、预缺段初态。须核受试身份及预处理，不由热转变推断链连续性 |
| [人和牛白蛋白表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6155906/#molecules-22-00034-t003) | 2 组 pH 9.2 储藏后复测的圆二色谱，储藏 3 °C、96 小时，复测 pH 7.4、25 °C | 对照介质不同，缺碱中同分装读数，不能估算恢复率 |
| [牛乳球蛋白图 1–3](https://doi.org/10.1002/jms.1019) | B 型有多个标称碱侧 pH，另有猪混合来源样品 | 加蛋白前调 pH，平衡时间缺失，仪器进样口温度和测量温度均未填作暴露温度 |
| [牛白蛋白表 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC3605742/#T4) | pH 2 有 6 个正时长，以天计。pH 9 有 8 个正时长，以周计。各有一个初值 | 室温无确值，预透析和缓冲液不同。各臂内可作描述性时序 |
| [人白蛋白表 3–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC6723850/) | 45 条红外光谱读数，含 3 个零时刻 | 缺最终 pH，按三种试剂条件单列，均未用摩尔浓度换算 |
| [Rieder 第 2374 页图 3](https://doi.org/10.1172/JCI106456) | 3 个混合后 pH 下的普通溶血液，7 个可辨实测点的图读近似值 | 多组分，缓冲比例变化。只用于复核趋势，待第二人独立读图 |
| [人血清白蛋白图 5、8](https://www.mdpi.com/2076-3921/15/11/1379) | 图 5 泳道 10 标注 pH >13，仅保留下界。图 8 登记 13 个检出位点 | 补充图注下界，原表无精确 pH。条带减弱和位点检出均缺定量分母，不转整链比例 |

对梯度和时序均匹配研究、材料、指标、位点、基质、方法、分母、单位、阶段、其他处理、温度和复测 pH。梯度固定时长，时序固定 pH，仅比较正时长。未知测量阶段、仅定性、近似读图和未核工况均不进入严格比较。未设通过阈值，单侧观测不外推另一侧边界。

A 中仅曲妥珠单抗有多个碱侧 pH，其他处理同时变化。加入辅助记录后，同指标多标称碱侧 pH 的研究内材料为 3 个，另两个为牛乳球蛋白 B 和普通溶血液。无同背景梯度。A 中 6 个材料的 16 个指标或位点有同条件时序候选，`time_ids` 可逐组回查，涉及 4 个抗体材料及 2 个 Okuda 构型。候选仍受 A 的身份与准入限制。

读图按原刊 PDF 第 7 页渲染为 1040 × 1400 像素。图 3 仅取时间及图例可辨的空心圆，不取重叠点。纵轴 100%、10%、1% 对应距顶部约 109、401、694 像素。脚本用对数刻度还原并保留圆心位置。`lower_plot` 和 `upper_plot` 为上下 3 像素敏感性范围，不能作为实验置信区间。氧化态及配体不同的结果未并入。

<a id="checks"></a>
## 如何从项目根目录复算？

```sh
.venv/bin/python evaluations/2026-12-29/ph_window_runs/C/review.py
.venv/bin/ruff check --no-cache evaluations/2026-12-29/ph_window_runs/C/review.py
```

[review.py](review.py) 只读快照、源表、A 结果及公开 XML。优先读已有的 `C_XML_CACHE` 和 `C_ANCHOR_CACHE` 目录，默认为 `/tmp/muscle_ph_recovery` 与 `/tmp/muscle_ph_plan`。缺 XML 时按固定版本网址在内存中读取，核对 SHA-256。脚本须先有 A 本地两表及历史资料。曾人工复核的摘要、图位置和处置保存在脚本中，复跑不重新抓取这些网页。结果变化时上一版移存本地 `history/`。输入版本与计数见 [audit.json](audit.json)，交接与校验值见 [handoff.json](handoff.json)。

验收通过。8 条队列、6 份历史资料对应的 8 篇原始研究、3 篇补核原文与另外 7 个 A 基线来源共 26 项。证据表共 1,587 行，含 A 的 1,432 条碱侧值、6 条 Okuda 对照、5 条 A 辅助项，以及 144 条分层补查记录。补查记录含重复组成值、定性、对照和缺条件项，仅 5 条标 `new_condition_candidate`。65 个原始 XML 表格坐标全部回查。各计数以 [来源审查表](source_review.csv) 和 [审计结果](audit.json) 为准。

<a id="sources"></a>
## 怎样交接，哪些原文待补？

G、H 按 `a_record_id` 回连 A，5 组单点只作候选。没有需要移交 F 的混合食品观测，未将不同分装当作可交 B 的回调配对。证据表及历史副本仅限本地复核，未在源库写入记录。未完成身份核实和全文复核前，新增材料不得计入确认亲本。

[队列 C_sources.csv](../../../../prd/alkali/ph_window_tasks/inputs/C_sources.csv) 中 [PMC2094677](https://pubmed.ncbi.nlm.nih.gov/13863605/) 无 DOI，与 [PMC477492](https://pubmed.ncbi.nlm.nih.gov/5076810/) 只能核到索引。[PMC1300999](https://pubmed.ncbi.nlm.nih.gov/10920033/) 与 [PMC498420](https://pubmed.ncbi.nlm.nih.gov/6192154/) 核到摘要，[PMC3776335](https://doi.org/10.1002/pro.2310) 核到方法片段和摘要。其余图表的复核层级逐项见 [source_review.csv](source_review.csv)。历史转录暂不视为已对原图逐格双录。

- 快照和筛选依据见 [materials.csv](../../ph_window/materials.csv)、[groups.json](../../ph_window/groups.json)、[audit_groups.py](../../ph_window/audit_groups.py)、[papers.csv](../../ph_window/primary/papers.csv)、[cells.csv](../../ph_window/primary/cells.csv) 和 [local_sources.csv](../../ph_window/local_sources.csv)。
- 历史文件见 白蛋白 README.md（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/ogasawara-hsa/README.md`）、牛猪乳球蛋白 README.md（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/bovine-porcine-lactoglobulin/README.md`）、混合乳球蛋白 README.md（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/taulier-chalikian-lactoglobulin/README.md`）、卵清蛋白 README.md（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/ovalbumin-fold-and-chain/README.md`）、decorin README.md（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/decorin-s34a-sec-ph10/README.md`） 和 HFBI README.md（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/vereman-hfbi/README.md`）。
