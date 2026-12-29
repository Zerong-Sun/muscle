# B　核查蛋白损伤后的恢复，逐条找齐三个测量阶段

你负责回答“已经发生的损伤能恢复多少”。回到原 pH 后有读数，只能说明回调后的状态。现有审查尚未确认同时满足受测链明确、基线、暴露中、回调后同法可比的定量三联。先把可用轨迹与缺失阶段查实，零条合格也能形成有用的结论。

[读取文件](#read) · [执行步骤](#do) · [交付物](#give) · [验收标准](#check) · [交接与来源](#end)

**负责人**　恢复文献与时间序列复核 · P0　｜　**建议节点**　第 1 周完成首筛，第 2 周交复核表

**工作区**　`项目根目录`

**本窗口只写**　`evaluations/2026-12-29/ph_window_runs/B/`

直接执行到验收。目录不存在就创建，脚本、缓存和结果均放在本窗口目录。原库、输入快照和其他窗口的目录只读。日期标识基准批次，实际执行日另记。已有成果先按版本归档，保留可回退的入口。

<a id="read"></a>
## 01　先读哪些文件？

1. 从 [本窗口 6 个来源](inputs/B_sources.csv) 开始。B00 中两篇没有 PMCID，在 [leads.csv](../../../evaluations/2026-12-29/ph_window/leads.csv) 的 `identifier` 查 39359130 和 26563206。B01 三篇来自 [screening.csv](../../../evaluations/2026-12-29/ph_window/screening.csv)，按 `queue` 前缀找。
2. 读 [return.csv](../../../evaluations/2026-12-29/ph_window/return.csv)、[audit_return.py](../../../evaluations/2026-12-29/ph_window/audit_return.py)，核清立即回调的 T0、未经处理的基线和回调后延迟测量的差别。Hong 表 1 的数值归 D，B 只从其图和其他时序取增量。
3. 用 [papers.csv](../../../evaluations/2026-12-29/ph_window/primary/papers.csv) 与 [cells.csv](../../../evaluations/2026-12-29/ph_window/primary/cells.csv) 中 `pool=acid_refolding` 的三篇作为速率反例。坐标文件的 PMCID 没有 PMC 前缀，表号在两文件中分别为 T1 和 1。

<a id="do"></a>
## 02　具体怎么做？

1. **先查两类轨迹。** 对照 [Del Giudice 补充材料表 S2、图 S3 和 S4](https://iris.uniroma1.it/bitstream/11573/1722304/1/DelGiudice_supplementare_An-albumin_2024.pdf)，核对每个样品的起点、pH 与时间对齐、气泡或作者剔除的时段。查 [PMID 26563206](https://pubmed.ncbi.nlm.nih.gov/26563206/) 中酸中和回调后测量是否同法、分母是否相同。不能仅凭摘要确认三联。
2. **分开处理和复测两条时间轴。** 对 [Hong 图 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12736099/#pharmaceuticals-18-01846-f001) 和[图 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC12736099/#pharmaceuticals-18-01846-f005)分别登记材料、配方、回调时刻与延迟时长。区分持续变化的 pH 和固定条件。跟进 B01 三条，记录没有可比数据的原因。
3. **按原始样品配对。** 区分原样、平行分装、同研究不同制剂和无法链接的材料。保留阶段、测量仪器或方法、单位、分母、过滤与沉淀处理、检测下限、误差及图表位置。另标是否有足够证据确认实际受测链。图读值带不确定度，不作为作者直接报告的点。
4. **计算前检查可比性。** 对同一指标且高值更好的可比三阶段，记基线 b、暴露中 d、回调后 r。只有 b−d 确认超过测量噪声且量纲允许时才算 `(r−d)/(b−d)`。无噪声依据时保留差值。结果小于 0 或大于 1 保留并复核。质量回收率、复折叠速率和结构恢复比例分别登记。
5. **报告可用边界。** 分开统计严格三联、仅表型可比三联、两阶段记录、回调后时序和速率。用同一轨迹编号串联不同复测时长，避免把重复观测当独立材料。

<a id="give"></a>
## 03　交付哪些文件？

文件名均相对于本窗口目录。CSV 使用 UTF-8 和表头。原始缺失留空并标原因，保留原单位与来源定位。涉及不同研究时，先核对 DOI、PMCID 或其他来源标识，再核对研究内材料、处理组和读数，不能只按名称合并。

| 文件 | 内容与粒度 |
|---|---|
| `recovery_stages.csv` | 每个轨迹、阶段、时间、读数一行。含 `trajectory_id, study, material, arm, stage, exposure_ph, hours, return_ph, post_delay_h, endpoint, method, denominator, value, unit, source_locator` |
| `recovery_pairs.csv` | 每个候选三联和复测时长一行。列三条记录编号、分装关系、链证据、可比性、缺失阶段、可计算项和理由 |
| `screening_log.csv` | 每个来源一行，覆盖 6 个入口和 3 篇速率反例，写明可访问性、许可、图表和处置 |

在本目录附 `README.md`，写清运行命令、输入版本、实际处理范围、未解决项和验收结果。保存可复算脚本或逐项复核记录。

<a id="check"></a>
## 04　怎样判定完成？

- [ ] 6 个来源逐条有结论。Del Giudice 的 4 种配置、10 个动态处理条目逐项检查，不能预设 10 条完整轨迹。Hong 两组图按配方和时间拆开，表 1 不计新增。
- [ ] 11 个肌红蛋白速率坐标只用于核对速率类别。无暴露中读数、分母改变、基线与损伤差接近零时均不输出恢复比例。
- [ ] 每个合格三联可追溯到三个原始读数及同法证据。输出独立来源数、亲本数、轨迹数、合格三联数和缺失原因。能读到的来源均已核完而严格三联为零，允许通过。

以上数量用于核对 **2026-12-29 快照**。发现原始证据有误时并列旧值、新值、原因与出处，不为凑数修改原始读数。确实无法核对的项目单列，完成其他可独立验收的部分。

<a id="end"></a>
## 05　如何独立启动并交接？

无需等待 A、D。沿用原论文的材料名和组号。向 D 标注共享论文中已覆盖的图表，向 G 交可判定阶段和适用条件，向 H 交轨迹与对照编号。若全文受限，标为未核实，继续查其他来源，不把无法访问写成不存在。

交付前核对所有可独立完成的项目。最后写 `handoff.json`，列出 `task`（B）、`status`（`ready` 或 `partial`）、`as_of`、`files`（相对路径列表）、`checks` 和 `open_items`。只发布已核查文件，缺项写明影响。回到对话报告交付路径、实测结果、未决项及接收方。

**依据**　[总计划](../ph_window_plan.md) · [原始分工](../../../evaluations/2026-12-29/ph_window/workstreams.csv) · [白蛋白原文](https://pubs.rsc.org/en/content/articlelanding/2024/ob/d4ob01289e) · [表格定位规则](../../../evaluations/2026-12-29/ph_window/primary/inspect_nonenzymes.py) · [八个窗口入口](README.md)
