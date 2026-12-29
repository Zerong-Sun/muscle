# A　重建非酶蛋白损伤读数主表，核清重复和可用条件

你负责数据主表。项目要判断蛋白在给定环境下的物理或化学损伤。旧库大量记录来自酶活和结合实验，旧训练资格也不能直接沿用。把当前 167 个酸碱条件组追溯到原始读数，交出可由其他窗口独立复算的逐项数据、去重记录和条件覆盖表。

[读取文件](#read) · [执行步骤](#do) · [交付物](#give) · [验收标准](#check) · [交接与来源](#end)

**负责人**　数据工程与证据复核 · P0　｜　**建议节点**　启动后第 2 个工作日给字段样例，第 1 周冻结首版

**工作区**　`项目根目录`

**本窗口只写**　`evaluations/2026-12-29/ph_window_runs/A/`

直接执行到验收。目录不存在就创建，脚本、缓存和结果均放在本窗口目录。原库、输入快照和其他窗口的目录只读。日期标识基准批次，实际执行日另记。已有成果先按版本归档，保留可回退的入口。

<a id="read"></a>
## 01　先读哪些文件？

1. 读 [快照说明](../../../evaluations/2026-12-29/ph_window/README.md)、[groups.csv](../../../evaluations/2026-12-29/ph_window/groups.csv)、[materials.csv](../../../evaluations/2026-12-29/ph_window/materials.csv)、[local_sources.csv](../../../evaluations/2026-12-29/ph_window/local_sources.csv)。`physical`、`chemical` 表示读数个数，不能充当测量值。105 个来源目录是索引，首轮按下列脚本选定范围回查。
2. 对照 [audit_groups.py](../../../evaluations/2026-12-29/ph_window/audit_groups.py)、[audit_legacy.py](../../../evaluations/2026-12-29/ph_window/audit_legacy.py)、[audit_panels.py](../../../evaluations/2026-12-29/ph_window/audit_panels.py) 与 [endpoint_registry.py](../../../datasets/alkaliprotein/endpoint_registry.py)。先读查询和字段语义，再从 training.sqlite（本地路径 `outputs/alkali-mac-training/ephod-training/data/training.sqlite`）、properties.duckdb（本地路径 `outputs/properties/v10/local/properties.duckdb`） 只读取数。
3. 核对 Yan 时序（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/yan-igg1-ph85-sites/alkaline_deamidation_time_series.tsv`）、Okuda 浓度（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/okuda-fcgriia-p12/soluble_protein.tsv`）、B-Body 处理组（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/bbody-paired-panel/sample_arms.tsv`）和读数（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/bbody-paired-panel/assay_readouts.tsv`）。[return.csv](../../../evaluations/2026-12-29/ph_window/return.csv)仅用于映射其他窗口的材料与参照。

<a id="do"></a>
## 02　具体怎么做？

1. **锁定原始范围。** 记录两个库和补表的版本或哈希。按 [复算说明](../../../evaluations/2026-12-29/ph_window/README.md#run)重跑本地审计，输出到 A 的空子目录。先重现含中间档的 207 组。以 pH ≤ 6 和 ≥ 8 为首版两档，要求数值温度与正暴露时长。保留其他条件及排除理由，室温不自行换成摄氏度。
2. **恢复逐项读数。** 从 SQLite 的 `evidence_views`、`frozen_observations` 和 V10 源表保留原始行键、方法、位点、分母、误差、样品阶段、来源定位和对照关系。`variant_confirmation` 两个来源列分别记为原来的 N28、N30，不能展开成无位点的两个数字。局部化学、构象、整链、装配分别计量，功能单列。
3. **建立可连接的编号。** 保留原字符串和标准化映射。条件组键由 `study, material, arm, ph, temperature_c, hours` 组成。另记参照、批次、处理背景和复测时长。亲本、制剂或是否同一分装不明确时标待核。不同位点、不同指标和不同重复不得被误删。
4. **去重并报告偏倚。** 同一原文数值的多次转录只留一个主记录，保留全部来源路径。重算 Yan 和历史补表重叠，比较含与不含 Kronsbein 单项研究的分布。用“全量、酸碱两档、同法可比、可评测”四列报告读数、条件、材料和来源数。
5. **先交样例。** 从原始记录选一条物理量、一个位点读数和一个共享参照，配上缺测或排除示例。用它们验证下游能从编号找回原表，再冻结全量。

<a id="give"></a>
## 03　交付哪些文件？

文件名均相对于本窗口目录。CSV 使用 UTF-8 和表头。原始缺失留空并标原因，保留原单位与来源定位。涉及不同研究时，先核对 DOI、PMCID 或其他来源标识，再核对研究内材料、处理组和读数，不能只按名称合并。

| 文件 | 内容与粒度 |
|---|---|
| `registry.csv` | 每个原始读数一行。至少有 `record_id, study, material, parent_id, arm, ph, temperature_c, hours, stage, post_delay_h, reference_id, endpoint, method, denominator, value, unit, source_locator, eligibility`。补充原始行键、位点、材料类型与缺失原因 |
| `exclusions.csv` | 每次排除或重复归并一行。含源行、规则、去向、保留的记录编号 |
| `coverage.csv` | 每个研究内材料一行。列出 pH 集合、同温度下的时序覆盖、阶段与指标、单 pH 标志、可比性缺口 |
| `schema.md` | 字段字典、映射规则、三类实测样例、统计口径与变更记录 |

在本目录附 `README.md`，写清运行命令、输入版本、实际处理范围、未解决项和验收结果。保存可复算脚本或逐项复核记录。

<a id="check"></a>
## 04　怎样判定完成？

- [ ] [冻结库](../../../evaluations/2026-12-29/ph_window/legacy.json)可复算出 3,942 条观测、257 条物理化学证据、231 条非酶候选和 157 条有数值条件的点。说明这些集合与后续跨库候选的包含和排除关系。
- [ ] [跨库口径](../../../evaluations/2026-12-29/ph_window/groups.json)复现 62 酸、105 碱、40 中间组。两端 15 个来源、85 个研究内材料、194 个物理与 3,743 个化学数值，64 组同时有两类。逐组与快照核数，差异可定位。
- [ ] 80 个单 pH 材料、13 个同 pH 同温多时长候选均可导出。Yan 的 60 个暴露值及 14 个对照净增为 0。剔除 Kronsbein 后剩 119 组、385 个读数。
- [ ] 主键唯一，源行能追溯，丢失单位、分母或身份信息的行不能静默升级为可比数据。复跑不增加重复。

以上数量用于核对 **2026-12-29 快照**。发现原始证据有误时并列旧值、新值、原因与出处，不为凑数修改原始读数。确实无法核对的项目单列，完成其他可独立验收的部分。

<a id="end"></a>
## 05　如何独立启动并交接？

不等其他窗口。A 负责冻结本地基准，D 负责回调后 40 组，B、C、E、F 的新增记录另表保留。首版不把这些增量直接累加入库。向 G、H 提供 `registry.csv` 和 `coverage.csv`。若原库不可读，仍可交字段、覆盖和缺口核对，标为部分完成，不从计数反推原始值。

交付前核对所有可独立完成的项目。最后写 `handoff.json`，列出 `task`（A）、`status`（`ready` 或 `partial`）、`as_of`、`files`（相对路径列表）、`checks` 和 `open_items`。只发布已核查文件，缺项写明影响。回到对话报告交付路径、实测结果、未决项及接收方。

**依据**　[总计划](../ph_window_plan.md) · [原始分工](../../../evaluations/2026-12-29/ph_window/workstreams.csv) · [表级复核](../../../evaluations/2026-12-29/ph_window/inventory.json) · [补表统计](../../../evaluations/2026-12-29/ph_window/panels.json) · [八个窗口入口](README.md)
