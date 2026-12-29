# Muscle 研究进展与历次复验

[2026-12-30 非酶蛋白耐受窗口第二批复核](2026-12-29/ph_window_followup/README.md) · [新增证据](2026-12-29/ph_window_followup/results/counts.csv) · [身份复核](2026-12-29/ph_window_followup/identity/README.md) · [任务验收](2026-12-29/ph_window_followup/checks.csv) · [共享查询库](2026-12-29/ph_window_followup/archive/ph_window.sqlite)

[2026-12-29 非酶蛋白酸碱耐受窗口验收](2026-12-29/ph_window_runs/README.md) · [八项任务记录](2026-12-29/ph_window_runs/task_results.csv) · [逐条验收](2026-12-29/ph_window_runs/acceptance.csv) · [共享 SQLite 查询库](2026-12-29/ph_window_runs/archive/ph_window.sqlite)

[2026-12-26 第三阶段四组独立评价](2026-12-26/phase3_execution/README.md) · [六项审查与修复清单](2026-12-26/phase3_execution/REVIEW.md) · [入选原因](2026-12-26/phase3_execution/diagnosis.csv) · [预算凭证](2026-12-26/phase3_execution/budget_check.csv)

[2026-12-26 第三阶段设计响应核查](2026-12-26/phase3/README.md) · [四臂回放](2026-12-26/phase3/contrasts.csv) · [验收缺口](2026-12-26/phase3/eligibility.csv)

[2026-12-26 第二阶段验证方案](2026-12-26/phase2/README.md) · [独立性核查](2026-12-26/phase2/README.md#identity) · [设计验收规则](2026-12-26/phase2/README.md#acceptance)

[2026-12-26 第一阶段扩检与独立机器复核](2026-12-26/phase1/README.md) · [跨温度和 pH 覆盖](2026-12-26/phase1/coverage.csv) · [预留分组](2026-12-26/phase1/README.md#reserve)

[2026-12-26 配对证据、来源与失败案例](2026-12-26/paired_evidence/README.md) · [逐对缺口](2026-12-26/paired_evidence/gaps.csv) · [项目阶段计划与最终设计验收](../prd/project_review.md#plan)

[蛋白质评分方法与复算 · 2026-12-21](retention/README.md) · 按实测差距复核已有排序，含方法与指标字典、跨库示例及 SQLite 和 DuckDB 查询库。

[v0.10 跨温度复验](2026-12-19/v10/README.md) · [项目首页](../README.md) · [数据库与训练指南](../properties/README.md)

以下按版本倒序列出各轮结论和原始报告。各版样本有重叠，不能累加。

[v0.9 · 温差公式未超过固定中位数](2026-12-19/v9/README.md) · [检索 263 篇论文及附件](2026-12-19/v9/library.html) · [4 篇旧文冲突](2026-12-19/v9/followup.csv)

v0.9 新增 11 篇的 54 个比较中，温差公式认出 8 项缩短中的 7 项，判对的 7 项都来自同一篇。按论文等权计算，半衰期对数比的平均绝对误差为 1.039，训练集固定中位数为 0.822。现阶段继续做独立复验，暂缓按分数选序列。

[v0.8 · 热失活与抗体功能外部复验](2026-12-18/v8/README.md) · [检索 214 篇论文及附件](2026-12-18/v8/library.html) · [17 篇待补证](2026-12-18/v8/followup.csv)

v0.8 新增 9 篇热稳定性研究中的 27 个比较均为半衰期延长。温差有助于估计幅度，仍缺下降和无变化的检验。跨抗体固定减量没有复现优势，继续暂缓用模型选序列。

[v0.7 · 158 篇文献复核与跨研究回测](2026-12-18/v7/README.md) · [检索 171 篇论文及附件](2026-12-18/v7/library.html) · [67 篇待补证清单](2026-12-18/v7/review_queue.csv)

v0.7 从 59 篇提取读数。实测热转变温度对失活时间有一定预测价值，跨抗体的化学辅助预测仍未超过均值，暂缓用模型选序列。

[多环境数据室 v0.6 与复验结果](2026-12-18/v6/README.md) · [检索 171 篇论文和附件](2026-12-18/v6/library.html) · [查库与更新](../properties/sources/v6_literature/README.md)

v0.6 已核实 7 篇论文的 75 组化学与功能配对。跨 pH 对照及两材料结合预测均未超过简单基线，继续保留独立验证集。

[v0.5 回测复盘与下一步决策](2026-12-18/README.md)

跨 pH 热稳定性模型仍未超过“差距不变”的基线。耐碱模型低估变体间的残活差距。该版本提出在另一种材料上复验化学监督。

[跨环境评分和序列偏好研究计划](../prd/multienvironment_dry_plan_2026-12-17.md) · [竞争方法与文献](../prd/multienvironment_literature_2026-12-17.md) · [四格比较审计与化学辅助回顾](2026-12-17/feasibility/README.md)

按已记录配方匹配且要求缓冲浓度有值后，跨 pH 的 Tm 比较候选来自 15 个亲本。严格跨 pH 7 的子集仅覆盖训练分区。单抗化学辅助回顾提供了待复验的线索，尚未证明新序列上的功能预测增益。

[数据库 v0.5.0 · 同材料多环境三联实测](2026-12-17/triplets/README.md)

本地 88 个工况、76 对变化，Hub 81 个工况、70 对变化。包含 32 对同一实验设计内的 pH 比较，分别报告化学修饰、SEC 完整性和结合功能。

[数据库 v0.4.0 · 多环境实测数据与配对审计](2026-12-17/catalog/README.md)

合并四类稳定性端点后，覆盖 352 条亲本序列、6,497 对亲本与变体，另提供 522 组多 pH 检索记录。本地新增 25 组化学与功能配对，按材料和处理条件匹配。独立结构骨架数尚待核实。

[数据库 v0.3.0 · 同亲本变体、化学与功能配对、物化规则学习曲线](2026-12-17/README.md)

新增独立 ΔTm 任务，覆盖 218 条亲本序列、178 个上游序列簇和 3,128 对亲本与变体。全量训练加规则后测试 MAE 从 6.157 降至 6.133 °C，小样本下未观察到稳定收益。

[多环境化学分析数据库 v0.2.0 · 扩充计划与验收](../properties/sources/README.md)

新增分析表覆盖酸碱、温度、时间、氧化、葡萄糖、光照及压力展开中点。本地新增 4,983 条读数，Hub 版新增 4,837 条。其中 64 个实验可按编号联结化学修饰、SEC 和 SPR。新增数据单独计数，不改变原有酶残活训练集。
