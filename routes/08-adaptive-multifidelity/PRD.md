# Route 08 PRD — Adaptive Multi-Fidelity Protein Intelligence

版本：v1.0｜优先级：P1｜首批创新 PoC

## 1. 核心假设

物理模拟的价值不等于其精度：只有当某个 fidelity 能以可接受成本改变候选选择、降低不确定性或解释实验失败时才值得运行。系统应学习“对哪个候选、哪个区域、运行哪种物理方法、多久、是否继续”，而不是把 MD 当固定后处理。

## 2. Fidelity ladder

F0 sequence/PLM/property predictor；F1 folding/complex predictor；F2 local geometry/relaxation；F3 short MD；F4 long/adaptive/enhanced MD；F5 FEP or alchemical；F6 ML/MM or QM/MM active-site；F7 wet-lab experiment。

每层记录 cost、wall time、failure、coverage、uncertainty、decision before/after 和实验相关性。不同体系的 fidelity 排序不必单调。

## 3. Value of Simulation

策略估计：

- `P(fidelity changes selection | candidate, region, history)`；
- `expected uncertainty reduction / cost`；
- `expected experimental utility improvement / cost`；
- 继续、停止、升级、换区域或直接实验的 regret。

输出应是 fidelity policy 与 calibrated multifidelity surrogate，不只是单一综合打分。

## 4. 推荐首题与数据

首题：有明确 active-site chemistry、可测 activity 的 enzyme。binder 可作为第二任务。

最小数据：500–5,000 candidates 具有 F0–F2；100–500 具有 short MD；20–100 具有 long/enhanced 或 FEP/QM；≥100 experimental outcomes。使用 nested design 保证高 fidelity 子集不只包含早期高分样本。

MD 数据需保存力场、水/离子、protonation、温度、时间步、seed、equilibration、trajectory 与收敛诊断。

## 5. 模型与训练

1. 每 fidelity 单独校准的 surrogate 和 uncertainty。
2. 学习 fidelity 之间的条件残差，而非假定低保真与高保真线性相关。
3. 训练 cost-aware acquisition/contextual policy。
4. 用离线 replay 做 doubly robust policy evaluation。
5. 前瞻阶段固定总物理预算，与 uniform MD、AI-only、handcrafted cascade 对照。

BioEmu/aSAMt/transferable coarse-grained model 可作为快速 ensemble fidelity，但不能视为实验 ground truth。

## 6. 评估

- prospective assay enrichment 与 hit rate；
- experimental RMSE/rank/calibration；
- unique hit / physical GPU-hour；
- simulation decision-change rate；
- policy regret、false-stop、wasted-high-fidelity rate；
- active-site geometry、ensemble coverage、free-energy ordering（有真值时）。

## 7. 阶段门

- Gate A：至少一个 fidelity 在清晰子群上提供 AI baseline 之外的实验增益。
- Gate B：固定物理预算下，adaptive policy 相对 uniform cascade 的实验 enrichment 提升 ≥20% 或成本下降 ≥30%。
- Gate C：跨 protein family 保留可校准收益；否则定位为 task-specific protocol。
- No-Go：模拟与实验长期无相关、策略只学 selection bias、收敛/力场不确定性不可控。

## 8. 资源

AI：8–64 GPU，2k–20k H100 等效 GPU-hours。MD 可达 10^5–10^6 GPU-hours 量级并高度依赖体系；QM 更应按任务单独预算。团队 6–10 人；3–6 月离线/小前瞻，9–18 月完整验证。

## 9. 参考

- [BioEmu](https://doi.org/10.1126/science.adv9817)
- [Temperature-dependent ensembles](https://www.nature.com/articles/s42004-025-01737-2)
- [Transferable coarse-grained model](https://www.nature.com/articles/s41557-025-01874-0)
- [Ensemble prediction limitations](https://www.nature.com/articles/s41592-026-03084-z)
- [Teacher/Baseline 注册表](../../prd/08-Teacher模型与Baseline注册表.md)
- [当前路线图](../../prd/09-Route03至10创新项目路线图.md)
