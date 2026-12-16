# 项目总览与决策 PRD

> **历史版本提示：** 本文件保留 00–06 版本的决策逻辑。当前项目只包含 Route 03–10；路线、优先级和资源决策以 [当前路线图](09-Route03至10创新项目路线图.md) 为准，Route 00–02 不立项、不训练。

版本：v0.2  
日期：2026-08-30  
状态：用于立项与路线选择

## 1. 产品定义

本项目要训练一个可后训练、可实验对齐的蛋白质设计模型，并建立一套能够持续产出训练数据、评估候选和吸收实验反馈的研发系统。

项目不以“一个 checkpoint 替代所有 specialist”为唯一成功标准。短期产品可以是统一编排系统；中期模型可以是 shared trunk + private heads；长期才评估是否值得扩展为 all-atom hierarchical MoE generalist。

## 2. 第一阶段聚焦

首个主战场建议选择 novel-target protein binder，同时保留 motif scaffolding 作为几何能力压力测试。原因：

- 有 RFD3、BoltzGen、ProteinMPNN/LigandMPNN、RF3/Boltz/Chai 等可复用基线；
- 可以建立明确的生成—复折—界面—实验漏斗；
- 计算成功率与湿实验 hit rate 都可测；
- binder 路线的数据与系统以后可迁移到 enzyme、ligand 和 nucleic-acid interaction design。

首版不建议同时承诺 enzyme、抗体、通用结构预测、function-to-protein 和自然语言设计全部 SOTA。

## 3. “新 best” 的可判定定义

一个候选模型只有同时满足以下条件，才可宣称在既定任务上优于基线：

1. 在冻结的 temporal / family / target OOD 集上，主要质量指标优于预注册基线。
2. 在至少两个独立结构或界面 verifier 上优势一致。
3. novelty 与 diversity 不低于基线门槛，不能靠 memorization 或 mode collapse 换分。
4. 计算预算归一化后仍有优势，同时报告每个通过候选的 GPU 成本。
5. 至少一次盲法湿实验中，在相同合成与测定预算下，hit rate 或效应量优于基线。
6. 若自称 generalist，需通过 Generalist Retention Score，不允许单任务提升掩盖其他能力退化。

## 4. 共同用户故事

- 研究员能够用统一 task schema 定义 target、hotspot、motif、长度、固定残基和禁用残基。
- 平台能够调用多个 generator、inverse folder、folding critic 和物理评分器。
- 每个候选都有完整 provenance、版本、seed、trajectory、score vector 和失败标签。
- 训练负责人能够在固定 benchmark 上比较任意路线，得到置信区间、计算成本与错误切片。
- 实验团队能够从 Pareto 前沿选择候选，并将表达、稳定性、亲和力、活性等结果回写。

## 5. 共同功能需求

### 数据

- 统一 ProteinDesignExample schema。
- PDB/AFDB/UniProt/实验数据去重与时间切分。
- teacher 输出、trajectory、独立复折、物理分数、跨 teacher disagreement。
- 序列 identity、结构相似性和 target family 级泄漏审计。
- license_allow_training、license_allow_commercial_use 和 source_version 字段。

### 模型

- 支持 sequence、backbone/all-atom、chain/complex、ligand/partner、task condition。
- 支持冻结基线、可替换 head/adapter、checkpoint lineage。
- 生成时输出 calibrated uncertainty 或 ensemble disagreement proxy。

### 评估

- 一套路线无关的 benchmark runner。
- 质量、novelty、diversity、robustness、cost 五维报告。
- OOD、长序列、多链、难靶点与失败类型切片。
- 计算筛选与湿实验结果分开报告。

## 6. 非功能需求

- 可复现：config、代码 commit、容器、模型 hash、数据快照、seed 完整记录。
- 可扩展：teacher 和 task 通过 adapter 接入，不修改核心 schema。
- 可审计：任何训练样本能够回溯到来源与许可证。
- 成本可见：teacher generation、训练、推理、筛选分别计量 GPU-hours。
- 安全：在明确的研究和实验治理边界内使用，保留人工审核和访问控制。

## 7. 路线组合

| 路线 | 角色 | 最早价值 | 上限 | 主要风险 |
|---|---|---:|---:|---|
| 00 Shared Platform | 所有路线的地基 | 4–8 周 | 决定项目可信度 | 数据泄漏、schema 返工 |
| 01 Orchestrated Stack | 系统上限与数据生产器 | 2–6 周 | 系统性能高 | 推理成本、非单模型 |
| 02 RFD3 Domain FT | 最快的窄任务新模型 | 6–12 周 | 单域高 | 过拟合、泛化窄 |
| 03 Teacher Distillation | 能力整合与统一 student | 3–6 月 | 中高 | teacher bias、generalist tax |
| 04 Joint Flow Co-design | 真正联合序列—结构模型 | 4–8 月 | 高 | 优化难、细粒度化学不足 |
| 05 Hierarchical MoE | 长期 generalist 主线 | 9–18 月 | 最高 | 算力和组织复杂度 |
| 06 Experimental Alignment | 超越计算 teacher 的关键 | 3–9 月/轮 | 高 | assay 噪声、reward hacking |

## 8. 推荐决策

当前推荐投资组合是 00 + 01 + 02 立即启动，03 + 04 在共享数据稳定后并行，06 作为横向后训练轨道接入，05 延后到有 scaling evidence 再立项。

这比直接从零训练 10B+ generalist 更容易在 90 天内得到可信结论，也能让昂贵的后续训练复用同一套数据和评估资产。

## 9. 里程碑

- M0（第 2 周）：任务定义、基线、数据许可表、冻结测试集。
- M1（第 6 周）：Route 01 可复现实验与 Teacher Factory v0。
- M2（第 10–12 周）：Route 02 首个定向 checkpoint；完成独立 verifier 对比。
- M3（第 16–20 周）：Route 03/04 小规模对照；决定是否扩大。
- M4（第 24–32 周）：首轮盲法湿实验；更新 reward/preference 数据。
- M5：只有在 M3/M4 通过后，批准 MoE scaling 或第二轮实验。

## 10. 立项成功标准

- benchmark、schema、baseline 和成本计量可复现；
- 至少一条训练路线在冻结计算集上通过预注册门槛；
- 至少一轮湿实验可把结果无损回写训练系统；
- 能够用证据决定扩大、合并或终止路线，而不是依赖主观模型观感。
