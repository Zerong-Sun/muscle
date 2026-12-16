# 技术路线目录（Route 03–10）

当前项目只包含 Route 03–10。每条路线都有 README 和 canonical `PRD.md`；总论见 [Route 03–10 创新项目路线图](../prd/09-Route03至10创新项目路线图.md)，执行排期见 [研发时间、资源与里程碑规划](../prd/10-Route03至10研发时间资源与里程碑规划.md)，模型选择见 [Teacher/Baseline 注册表](../prd/08-Teacher模型与Baseline注册表.md)。

| ID | 路线 | 定位 |
|---|---|---|
| 03 | [Competence-Routed Scientific Distillation](03-teacher-distillation/README.md) | task×region×time 的异构教师蒸馏 |
| 04 | [Protein Process Intelligence](04-joint-flow-codesign/README.md) | 状态价值、失败定位、搜索与算力决策 |
| 05 | [Foveated Adaptive Multiresolution Generation](05-hierarchical-moe/README.md) | 按区域/时间步动态选择分辨率和深度 |
| 06 | [Experiment-Calibrated Self-Improving Design](06-experimental-alignment/README.md) | 实验同时校准生成、验证、搜索和 acquisition |
| 07 | [Geometric Black-Box Protein Optimization](07-geometric-black-box-optimization/README.md) | 实验可执行的 Riemannian zeroth-order 优化 |
| 08 | [Adaptive Multi-Fidelity Protein Intelligence](08-adaptive-multifidelity/README.md) | 学习何时调用 relaxation、MD、FEP/QM 与实验 |
| 09 | [Interventional Protein World Model](09-interventional-world-model/README.md) | 跨 campaign 机制记忆与假设区分实验 |
| 10 | [Stratified Hybrid Sequence–Structure Dynamics](10-stratified-hybrid-dynamics/README.md) | 离散突变 jump + 层内连续结构松弛 |

路线并非互斥：03→04→05 是一条 competence→process→adaptive-resolution 模型栈；07/08 是互补的实验级优化与物理级决策；06 吸收单项目实验；09 在多个项目上形成可迁移知识；10 独立孵化，不阻塞主线。

## 历史归档（不属于当前项目）

- [Route 00](00-shared-platform/README.md)
- [Route 01](01-orchestrated-stack/README.md)
- [Route 02](02-rfd3-domain-finetune/README.md)

三者不训练、不纳入预算和阶段门；仅保留文档供追溯。
