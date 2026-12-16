# Route 00 v2 PRD — Scientific Data & Evaluation Substrate

> **状态：历史归档。Route 00 不属于当前项目，不训练、不计预算；当前范围为 Route 03–10。**

## 1. 目标

建立所有路线共享的、可审计的蛋白质设计数据与评估平台。它既是 Route 01 的执行引擎，也是 Route 02–10 的数据源和裁判系统。

## 2. 范围

### v0

- AtomWorks-compatible 结构 I/O；
- 统一 task specification；
- RFD3、MPNN/LigandMPNN、RF3 三个 Foundry adapter；
- 一个额外独立 folding/complex verifier；
- candidate、trajectory、score vector、failure tag 和成本记录；
- binder + motif scaffolding 两个冻结 benchmark。

### v1（Route 01–06）

- BoltzGen、Chroma/MultiFlow/APM 中至少两个 generator；
- 多 oracle preference graph；
- 数据去重、许可策略和 teacher competence calibration；
- wet-lab assay schema 与回写接口。
- simulation fidelity ladder、trajectory state/action/value、selection propensity；
- campaign/intervention/hypothesis schema，支持 Route 08/09；
- oracle competence、decision-before/after 与 value-of-computation。

### v2（Route 07–10）

- tangent perturbation pair 与 trust-region experiment schema；
- AI/relaxation/MD/FEP/QM/experiment 的 fidelity taxonomy；
- cross-campaign intervention、hypothesis、mechanism 与 evidence graph；
- hybrid sequence-jump/structure-relaxation trajectory contract。

## 3. 统一样本

ProteinDesignExample 至少包含：

- example_id、task_id、split_id、target_family；
- sequence、structure、chains、ligand/partner、condition；
- source_uri、source_date、license、commercial_use；
- teacher_id、checkpoint_hash、config_hash、seed；
- raw_output、intermediate_trajectory、runtime、GPU_type；
- refold outputs、confidence、physics/interface/property vector；
- cross_teacher_agreement、Pareto rank、failure tags；
- experimental assay、value、unit、protocol、batch、timestamp。
- intervention、selection policy、selection probability、campaign round；
- simulation method、fidelity、region、duration、physical cost；
- process state/action/continuation outcome 与 hypothesis id。

## 4. 核心流水线

1. Condition builder 产生冻结输入。
2. Generator adapters 产生候选和 trajectory。
3. Sequence designer 产生一个或多个序列。
4. 独立 verifier 复折与界面评估。
5. 物理/开发性 scoring 形成 score vector。
6. 去重、聚类、Pareto ranking。
7. Immutable dataset snapshot 写入对象存储。
8. Benchmark runner 只读消费冻结 snapshot。

## 5. 验收标准

- 同一 manifest 在干净环境可重建相同候选集合；
- 关键连续指标的数值误差在预设容差内；
- 无 provenance 或 license 的样本不能进入训练视图；
- benchmark 训练视图与测试视图在 sequence/structure/target 三层无泄漏；
- teacher generation 和 verifier 失败率可观测；
- 每个阶段有 GPU-hours 与 wall-time。

## 6. 风险

- API 漂移：固定 adapter contract 与版本锁。
- 大 trajectory 存储：原始轨迹分层保留，metadata 永久保留。
- verifier circularity：预留至少一个 holdout verifier。
- schema 过度设计：v0 只支持 binder/scaffold，但字段可扩展。
- 许可证不明确：默认拒绝进入正式训练，不以“公开可访问”代替授权。

## 7. 阶段门

Gate A 通过条件：

- 3 个 Foundry adapter + 1 个独立 verifier；
- 500 个以上 benchmark conditions；
- 全链路 provenance；
- 两次重复运行差异有统计解释；
- 至少一次泄漏审计与故障演练。
