# Route 06 v3 PRD — Experiment-Calibrated Self-Improving Design

版本：v3.0｜优先级：横向 P1｜至少三轮前瞻实验

## 1. 研究主张

闭环实验、active learning、DPO/RLWF 已有明确先例。新版差异是：实验反馈同时校准 generator、process verifier、search policy、compute allocator、teacher competence 和 acquisition；尤其学习计算 proxy 的 confident failures 与 surprising positives。

目标不是“找到一个最好变体”，而是证明系统跨轮次提高 hit rate、每 hit 成本、calibration 和信息获取效率。

## 2. 首题与实验设计

选择单一 task family、一个 primary endpoint 和 1–2 个 guardrails。每轮保留：

- 35–50% exploitation；
- 20–25% novelty/diversity；
- 15–25% disagreement/confident-failure；
- 10–20% 随机或固定规则对照。

每个候选保存选择概率、失败构建、检测限、batch、protocol、重复与正交 assay。禁止删除未表达或无信号样本。

## 3. 多组件更新

1. **Experimental ranker/calibrator**：censoring-aware、batch-aware、heteroscedastic。
2. **Generator update**：先 adapter/listwise/DPO，再考虑低方差 policy optimization。
3. **Process update**：把实验结果回写 Route 04 state/residue value。
4. **Teacher/judge update**：更新 Route 03 teacher competence 与 Route 04 stop/escalate policy；冻结 holdout judge 不随轮次训练。
5. **Fidelity update**：更新 Route 08 的 simulation decision value。
6. **Acquisition**：`expected utility + λ·information gain`，并保留随机臂。

## 4. 与 PRAXIS 的区别

PRAXIS 已展示 ProteinNPT+UCB、生成 PLM 和机器人实验可约 10 小时/轮、持续约一个月运行，并在 GH1 组合空间共享经验。Route 06 不重复“自主闭环存在性”，而验证多组件校准与 proxy failure learning；跨 campaign 机制迁移留给 Route 09。

## 5. 评估

- 每轮盲法 hit rate 与 effect size；
- cumulative regret、cost/hit、time/hit；
- experiment-conditioned calibration；
- random/control arm 可估计的策略增益；
- family OOD、novelty/diversity、guardrail；
- 各组件更新的增量 ablation。

成功门槛：至少 3 轮 prospective；三项核心指标中至少两项连续改善；guardrail 不恶化；相对固定 generator+UCB baseline 有显著净增益。

## 6. 资源与工期

8–64 H100，1k–20k GPU-hours/轮；96–1,000 constructs/轮；6–12 人；单轮 8–16 周，完整 3 轮通常 6–12 月。真正瓶颈是 assay turnaround、质量控制和组织协同。

## 7. 风险

selection bias、assay drift、batch confounding、reward hacking、过早 specialization、自动化故障。通过随机臂、预注册、正交 assay、reference KL/general replay、人工安全 gate 和全链路审计缓解。

## 8. 参考

- [PRAXIS（2026 预印本）](https://www.biorxiv.org/content/10.64898/2026.08.14.744985v1)
- [EVOLVEpro](https://doi.org/10.1126/science.adr6006)
- [ORI](https://doi.org/10.1038/s41467-026-69855-6)
- [ProteinDPO](https://doi.org/10.1038/s41592-026-03137-3)
- [Teacher/Baseline 注册表](../../prd/08-Teacher模型与Baseline注册表.md)
- [当前路线图](../../prd/09-Route03至10创新项目路线图.md)
