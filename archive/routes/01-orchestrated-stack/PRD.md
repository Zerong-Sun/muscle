# Route 01 v2 PRD — Adaptive Scientific Oracle Graph

> **状态：历史归档。Route 01 不属于当前项目，不训练、不计预算；当前范围为 Route 03–10。**

版本：v2.0｜状态：历史归档

## 1. 产品目标与创新边界

把固定的 generator→sequence designer→verifier→ranker 管线改造成成本、能力与不确定性感知的科学 oracle DAG。系统针对每个 task、候选、区域和当前证据，决定调用哪个 oracle、分配多少候选、是否分支、是否升级 fidelity 以及何时停止。

创新不在“串联更多模型”，而在学习：

- `C(o|x,r)`：oracle 在任务 `x`、区域 `r` 上的校准能力；
- `ΔD(o|state)`：新 oracle 改变最终决策的概率；
- `V(o)=expected decision improvement / marginal cost`；
- disagreement 的可复用记忆，而非简单平均分。

## 2. 用户与任务

- 蛋白质设计研究员：提交 binder、motif、enzyme task specification。
- 模型研究员：获得多 teacher、失败边界、trajectory 与 preference 数据。
- 项目负责人：比较固定预算下命中质量、成本和延迟。

首版覆盖一个 binder benchmark 和一个 enzyme/motif benchmark，不承诺通用任务自治。

## 3. 系统架构

1. Proposal nodes：RFD3、BoltzGen/Complexa 类 generator、ProteinMPNN/LigandMPNN。
2. Fast oracle nodes：PLM fitness、结构 confidence、几何/clash/developability。
3. Independent verifier nodes：至少两个不同训练谱系的 folding/complex predictor。
4. Physical nodes：relaxation 与 Route 08 接口。
5. Decision nodes：Pareto filter、competence router、stop/branch/escalate policy。
6. Memory：oracle×task×region calibration、disagreement outcome、成本和实验结果。

任何单一模型不得同时担任主要 teacher、唯一筛选器和最终裁判。

## 4. 数据要求

每次调用保存 task/target、region mask、oracle/checkpoint/config、输入输出、runtime、GPU、confidence、decision before/after、最终实验或 holdout-verifier outcome。记录未被选择候选和 selection propensity，避免只学习成功路径。

最低启动数据：≥500 冻结 conditions；≥3 proposal nodes、≥2 independent verifier；每类主要 task 至少 1,000 个历史 oracle comparisons；至少一个可回写实验 campaign。

## 5. 训练方案

- P0：可解释规则、每 task calibration、Pareto ranking。
- P1：competence classifier 与 decision-change predictor。
- P2：成本约束 contextual bandit；只在离线 replay 通过后上线。
- P3：接 Route 04 的 process value 与 Route 08 的 Value of Simulation。

训练预计 <2k H100 等效 GPU-hours；3k–30k GPU-hours 主要用于生成和 oracle cache。

## 6. 关键对照与指标

对照：单默认 pipeline、固定全 oracle、confidence threshold、uniform budget、规则 router。

Primary：matched GPU-hour 下 top-k independent-verifier pass rate、prospective assay hit rate、unique success/GPU-hour、decision regret 与 calibration error。Guardrail：novelty、diversity、p95 latency、failure visibility、license coverage。

## 7. 阶段门

- Gate 1：两次运行可复现；所有节点成本与版本可追溯。
- Gate 2：相对单 pipeline，matched-cost top-k 通过率提升 ≥15% 或 unique success 提升 ≥20%。
- Gate 3：learned router 不劣于规则 router，并减少 ≥20% 无决策价值 oracle 调用。
- Gate 4：盲法实验方向一致；否则降级为数据工厂而非产品策略。

## 8. 工期与风险

团队 3–4 人；6–10 周 PoC，3–4 月稳定版。主要风险是 oracle 相关性、历史选择偏差和版本漂移；以 holdout oracle、随机探索臂、propensity correction 和 immutable snapshots 缓解。

## 9. 参考

- [RFD3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12458353/)
- [ProteinGuide](https://www.nature.com/articles/s41587-026-03207-z)
- [Proteina-Complexa](https://openreview.net/forum?id=qmCpJtFZra)
- [总规划](../../prd/07-2026创新路线总规划.md)
