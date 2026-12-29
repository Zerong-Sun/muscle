# C　补齐碱侧与非抗体数据，识别真正可比的 pH 梯度和时序

你负责扩大碱侧证据覆盖。当前 105 个碱侧条件组涉及 69 个研究内材料，只有 1 个有多个碱侧 pH。pH ≥ 10 的 14 组在本轮筛选下均只有物理数值。先核实哪些非抗体材料能补出可比的多点读数，再报告新增覆盖和空白。

[读取文件](#read) · [执行步骤](#do) · [交付物](#give) · [验收标准](#check) · [交接与来源](#end)

**负责人**　碱侧及非抗体文献复核 · P0　｜　**建议节点**　第 1 周梳理缺口，第 2 周交净增与候选表

**工作区**　`项目根目录`

**本窗口只写**　`evaluations/2026-12-29/ph_window_runs/C/`

直接执行到验收。目录不存在就创建，脚本、缓存和结果均放在本窗口目录。原库、输入快照和其他窗口的目录只读。日期标识基准批次，实际执行日另记。已有成果先按版本归档，保留可回退的入口。

<a id="read"></a>
## 01　先读哪些文件？

1. 先看 [materials.csv](../../../evaluations/2026-12-29/ph_window/materials.csv)、[groups.csv](../../../evaluations/2026-12-29/ph_window/groups.csv) 和 [groups.json](../../../evaluations/2026-12-29/ph_window/groups.json)，复现 `partition=base`。再读 [C01 六条与 C02 两条](inputs/C_sources.csv)、[local_sources.csv](../../../evaluations/2026-12-29/ph_window/local_sources.csv)、[papers.csv](../../../evaluations/2026-12-29/ph_window/primary/papers.csv) 和 [cells.csv](../../../evaluations/2026-12-29/ph_window/primary/cells.csv)。C01 有一项无 DOI，保留 PMCID。
2. 必查六份历史说明。人血清白蛋白（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/ogasawara-hsa/README.md`）、牛与猪乳球蛋白（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/bovine-porcine-lactoglobulin/README.md`）、乳球蛋白混合变体（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/taulier-chalikian-lactoglobulin/README.md`）、卵清蛋白（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/ovalbumin-fold-and-chain/README.md`）、decorin（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/decorin-s34a-sec-ph10/README.md`）、HFBI（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/vereman-hfbi/README.md`）。逐项追到对应表格和原文，记录条件不足的原因。
3. 用 Okuda 补表（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/okuda-fcgriia-p12/soluble_protein.tsv`） 和 [audit_groups.py](../../../evaluations/2026-12-29/ph_window/audit_groups.py) 复核 C02 重合项。

<a id="do"></a>
## 02　具体怎么做？

1. **画出已有覆盖。** 沿用本批次 pH ≥ 8 和其中 ≥ 10 两档，按研究、材料、测量阶段、配方、温度、时长及检测法拆表。区分同亲本的不同构型和同一材料的重复测量。
2. **筛查第一批。** 分别记录 C01 六条、C02 两条和六份历史资料的准入结论。优先补读原文表格、图注和附件中的数值、区间、未检出与失败记录。原液 pH、暴露 pH、复测 pH 各自登记。不能用碱浓度、仪器温度或处理计划上限填充缺失工况。
3. **补核非抗体。** 在 `primary` 里对照 `in_situ`、`ageing`、`no_ph`。牛白蛋白酸侧和碱侧时间单位不同。缺实测最终 pH 的白蛋白记录单列。区分纯蛋白、血样、变体混合物和食品体系。只观察到条带减弱、片段质量或结合信号时写清证据上限。
4. **做两个方向的可比性审查。** 相同指标、阶段、温度、时长及其他背景下有两个以上不同 pH，列为梯度候选。相同条件下有多个正时长，列为时序候选。共处理随 pH 一起变化的记录保留为流程差异。某一方向只有通过或只有失败，只能给单侧证据。
5. **逐源去重。** 以原文标识、材料、处理组、读数与表格位置匹配旧库。区分补录原有记录的缺失字段、新读数、新条件、新亲本。未确认身份的材料不计入确认亲本。

<a id="give"></a>
## 03　交付哪些文件？

文件名均相对于本窗口目录。CSV 使用 UTF-8 和表头。原始缺失留空并标原因，保留原单位与来源定位。涉及不同研究时，先核对 DOI、PMCID 或其他来源标识，再核对研究内材料、处理组和读数，不能只按名称合并。

| 文件 | 内容与粒度 |
|---|---|
| `alkaline_gaps.csv` | 每一研究内材料和指标一行。列已有及新增 pH、时间、同法性、共应力、最紧缺字段与可用边界 |
| `alkaline_readouts.csv` | 每项证据一行。含 `study, material, parent_id, matrix, arm, ph, temperature_c, hours, stage, endpoint, method, denominator, relation, value, unit, source_locator, match_status` |
| `source_review.csv` | 各来源处置、原文件或原文链接、身份依据、旧库命中和增量理由 |

在本目录附 `README.md`，写清运行命令、输入版本、实际处理范围、未解决项和验收结果。保存可复算脚本或逐项复核记录。

<a id="check"></a>
## 04　怎样判定完成？

- [ ] 快照可复算 105 组、69 个研究内材料，≥ 10 的 14 组中 8 组卵清蛋白、6 组 Okuda。分开报告“多个标称 pH”和“可比梯度”。
- [ ] 8 条队列和 6 份历史资料都有处置。C02 的 PMC13112020 在两档合计已有 12 组，PMC6343770 已有 48 组、57 个数值。不能用论文标题中的抗体数当作新增材料。
- [ ] 逐条解释缺 pH、仅定性、方法不一致和材料混合的限制。可比梯度及时间序列均能回查原始读数。净增为零时明确最值得追补的来源和字段。

以上数量用于核对 **2026-12-29 快照**。发现原始证据有误时并列旧值、新值、原因与出处，不为凑数修改原始读数。确实无法核对的项目单列，完成其他可独立验收的部分。

<a id="end"></a>
## 05　如何独立启动并交接？

直接以快照比对，A 发布后可对照其 `registry.csv` 修订净增。混合食品转 F，回调轨迹转 B，C 只保留指向原记录的标识。向 G、H 提供可比条件组与亲本不确定项。无 A 时写明净增仅相对当前快照。

交付前核对所有可独立完成的项目。最后写 `handoff.json`，列出 `task`（C）、`status`（`ready` 或 `partial`）、`as_of`、`files`（相对路径列表）、`checks` 和 `open_items`。只发布已核查文件，缺项写明影响。回到对话报告交付路径、实测结果、未决项及接收方。

**依据**　[总计划](../ph_window_plan.md) · [原始分工](../../../evaluations/2026-12-29/ph_window/workstreams.csv) · [覆盖计数](../../../evaluations/2026-12-29/ph_window/inventory.json) · [原分组队列](../../../evaluations/2026-12-29/ph_window/screening.csv) · [八个窗口入口](README.md)
