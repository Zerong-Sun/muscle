# F　整理食品与制剂中的酸碱处理数据，分清材料、配方和单一蛋白

你负责食品与制剂材料级证据。现有 7 篇论文定位了 78 个表格位置，其中 62 个是处理读数。混合组分、超声、均质及提取流程都可能改变结果。请还原原始数值和对照，明确哪些只适用于特定材料，哪些值得转交单一蛋白审查。

[读取文件](#read) · [执行步骤](#do) · [交付物](#give) · [验收标准](#check) · [交接与来源](#end)

**负责人**　食品与制剂数据复核 · P1　｜　**建议节点**　第 1 周核原表，第 2 周交扩展初筛与材料级表

**工作区**　`项目根目录`

**本窗口只写**　`evaluations/2026-12-29/ph_window_runs/F/`

直接执行到验收。目录不存在就创建，脚本、缓存和结果均放在本窗口目录。原库、输入快照和其他窗口的目录只读。日期标识基准批次，实际执行日另记。已有成果先按版本归档，保留可回退的入口。

<a id="read"></a>
## 01　先读哪些文件？

1. 打开 [本窗口来源清单](inputs/F_sources.csv)。F00 是 7 篇已有坐标的研究，F01 是首批 5 条，F02 是后续初筛 72 条。后两批对应 [screening.csv](../../../evaluations/2026-12-29/ph_window/screening.csv) 的 `F01` 和 `先查混合物`。
2. 用 [papers.csv](../../../evaluations/2026-12-29/ph_window/primary/papers.csv)、[cells.csv](../../../evaluations/2026-12-29/ph_window/primary/cells.csv) 和 [inspect_nonenzymes.py](../../../evaluations/2026-12-29/ph_window/primary/inspect_nonenzymes.py) 核对 `pool=food_mix`。第一份有文章链接、表号和许可，第二份给出含表头的实际行列号，未录入测量数值。PMCID 和表号比较前分别统一 PMC 和 T 前缀。
3. 另读 乳清配方说明（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/accardo-whey-intact-signals/README.md`）与检出表（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/accardo-whey-intact-signals/intact_protein_detection.tsv`）、卵转铁蛋白提取说明（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/su-ovotransferrin-extraction/README.md`）与提取序列（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/su-ovotransferrin-extraction/ph-series.tsv`）。这两项单列核重，不计入 7 篇基准。

<a id="do"></a>
## 02　具体怎么做？

1. **先核完 F00。** 从原刊或附件逐位置记录原始表达、均值、误差、单位、分母和对照。区分作者原值、读图范围和未报告。共用参照只保留一个编号，均值与误差不拆成两次测量。
2. **分材料和流程。** 记录纯品、分离物、浓缩物、混合配方或原料。名称中有蛋白名不代表单一构建体。暴露前处理、酸碱转换、回调、超声、均质、干燥的相对顺序分列。提取得率、纯度、溶解性指数、二级结构比例、完整链检出和功能分开。
3. **检查可比对照。** 区分只改变 pH、只改变共处理、两者共同改变和背景不清。只在同材料、同分母和相同共处理背景下描述 pH 差异。无对照仍可保留原值，不能计算归因于 pH 的变化。
4. **再做扩展。** F01 五条追到可取得的全文与附件，提取符合条件的测量。F02 全部完成题录初筛，必要时读摘要，按优先复核、暂缓、排除、无法核实分类。初筛线索不能计入已提取量。按同文不同版本、同材料不同论文和本地两项资料查重。
5. **单列转交项。** 若发现可追溯到单一受测材料的独立测量，说明材料、纯度与身份依据，转交 B 或 C 再核。任何混合物整体值不得复制给组分蛋白。

<a id="give"></a>
## 03　交付哪些文件？

文件名均相对于本窗口目录。CSV 使用 UTF-8 和表头。原始缺失留空并标原因，保留原单位与来源定位。涉及不同研究时，先核对 DOI、PMCID 或其他来源标识，再核对研究内材料、处理组和读数，不能只按名称合并。

| 文件 | 内容与粒度 |
|---|---|
| `mixtures.csv` | 每项实际读数或参照一行。含 `study, material, matrix, arm, process_order, exposure_ph, return_ph, hours, stage, co_treatment, reference_id, endpoint, denominator, value, unit, source_locator, use_scope` |
| `comparisons.csv` | 每个比较一行。含处理、参照编号、可比性、共同变化的因素、可解释范围与转交方 |
| `screening_log.csv` | 逐项记录批次、标识、核到的材料层级、阅读深度、可用性、许可和排除理由。两项本地资料另加来源标记 |

在本目录附 `README.md`，写清运行命令、输入版本、实际处理范围、未解决项和验收结果。保存可复算脚本或逐项复核记录。

<a id="check"></a>
## 04　怎样判定完成？

- [ ] F00 可对到 7 篇、78 个位置。16 个参照另列。62 个处理读数按方向是 16 酸与 46 碱，按所选指标是 47 个 α 螺旋比例与 15 个溶解性指数。两个划分指同一批数据。
- [ ] 78 个位置均有原值或可核查的缺口说明。至少展示一条同背景比较和一条共处理混杂的实例，若找不到可比对照要给出具体原因。
- [ ] F01 五项均有全文核查状态，F02 的 72 项均有初筛处置。汇总中分开报告原表、净新增和待核数量。混合物数值转作单链标签的条数为零。

以上数量用于核对 **2026-12-29 快照**。发现原始证据有误时并列旧值、新值、原因与出处，不为凑数修改原始读数。确实无法核对的项目单列，完成其他可独立验收的部分。

<a id="end"></a>
## 05　如何独立启动并交接？

可直接开工。向 A 提供材料编号和来源映射，向 G 标明仅能用于指定制剂的可比组，向 H 标记共享原料与对照。即使没有独立单链读数，材料级表和初筛记录仍应交付。不要修改 B、C 或 A 各自的队列。

交付前核对所有可独立完成的项目。最后写 `handoff.json`，列出 `task`（F）、`status`（`ready` 或 `partial`）、`as_of`、`files`（相对路径列表）、`checks` 和 `open_items`。只发布已核查文件，缺项写明影响。回到对话报告交付路径、实测结果、未决项及接收方。

**依据**　[总计划](../ph_window_plan.md) · [原始分工](../../../evaluations/2026-12-29/ph_window/workstreams.csv) · [原刊与附件索引](../../../evaluations/2026-12-29/ph_window/primary/papers.csv) · [题录分组规则](../../../evaluations/2026-12-29/ph_window/triage.py) · [八个窗口入口](README.md)
