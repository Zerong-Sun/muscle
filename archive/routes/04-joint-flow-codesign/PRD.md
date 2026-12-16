# Route 04 v3 PRD — Protein Process Intelligence

版本：v3.0｜优先级：P1｜首批创新 PoC

## 1. 研究主张

联合 sequence–structure flow 与 test-time search 已有强先例。新版不以新生成 backbone 为第一目标，而是学习生成过程中的科学价值：一个中间状态成功概率多高、失败位于哪些残基、继续计算是否值得，以及应继续、停止、分支、修复还是升级 oracle。

可证伪 claim：从多条反事实 continuation 学到的 process value 能在未见 target 上迁移，并在相同推理预算下提高 unique success，而不是仅拟合最终 verifier。

## 2. 状态、动作与回报

状态 `s_t`：sequence/structure latent、中间几何、condition、timestep、generator confidence、历史 actions。  
动作 `a_t`：continue、early stop、branch K、resample region、repair residues、change guidance、call oracle。  
回报 `R`：独立 verifier、物理/开发性向量和最终实验；保留 Pareto vector，不先压成单一分数。

模型输出：global value、residue/region value、failure type、uncertainty、value-of-computation。

## 3. 数据生成

- 选一个能导出中间态的稳定 generator；
- 每个中间态采样 4–16 个 counterfactual continuations；
- easy/hard target、早/中/晚 timestep 分层；
- 同时保存成功、边缘与灾难失败；
- 终局使用 holdout verifier，避免 value 只学会作弊。

首个数据集建议 50k–500k states，而非先做十亿级轨迹。

## 4. 训练阶段

1. P0：Monte-Carlo terminal return 的 state-value regression。
2. P1：distributional value + calibration + residue failure labels。
3. P2：stop/branch contextual bandit，离线评估。
4. P3：search amortization，把昂贵 beam/MCTS teacher 蒸馏为单步 policy。
5. P4：只在离线 safety gate 后做 conservative policy improvement。

## 5. 基线与实验

基线：fixed steps、best-of-N、random branch、beam、MCTS、confidence early stop、Proteina-Complexa 类 inference scaling。

Primary：unique success/GPU-hour、matched-budget top-k pass、value calibration、stop/branch regret、OOD transfer。  
Guardrail：novelty/diversity、reward-model disagreement、easy target 过算率、hard target 过早停止率。

关键 ablation：terminal-only vs counterfactual；global vs residue value；single reward vs vector；in-domain vs family-held-out；无 verifier escalation vs Protenix-v2/Chai-1 escalation。

## 6. 阶段门

- Gate A：中间 value 对最终 outcome 的 rank correlation 显著高于 generator confidence。
- Gate B：matched compute 下 unique success 提升 ≥20% 或计算减少 ≥25% 且质量不降。
- Gate C：在 family-held-out target 上仍有同方向收益。
- Gate D：若 value 仅复现终局 verifier bias，则停止 policy 优化，回到多 oracle label。

## 7. 资源与工期

8–32 H100；rollout 5k–40k、训练 2k–20k H100 等效 GPU-hours；4–6 人；8–16 周 PoC，4–6 月完整验证。相比旧“重训联合 flow”，第一篇结果更便宜、更快且创新边界更清楚。

## 8. 参考

- [Proteina-Complexa, ICLR 2026](https://openreview.net/forum?id=qmCpJtFZra)
- [MultiFlow](https://proceedings.mlr.press/v235/campbell24a.html)
- [Inference-time alignment benchmark preprint](https://openreview.net/pdf/7786a1896902526c69b5b7cd08fcf10a85c088be.pdf)
- [Teacher/Baseline 注册表](../../prd/08-Teacher模型与Baseline注册表.md)
- [当前路线图](../../prd/09-Route03至10创新项目路线图.md)
