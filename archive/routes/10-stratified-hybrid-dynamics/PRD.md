# Route 10 PRD — Stratified Hybrid Sequence–Structure Dynamics

版本：v1.0｜优先级：独立 P3｜高风险理论路线

## 1. 数学主张

蛋白质 joint sequence–structure space 不是单一光滑流形：每个离散序列索引一个结构构象层，mutation/recombination 在层之间跳跃，给定序列下的几何则在 SE(3)-equivariant 层内连续演化。一个统一 Markov process 应同时描述：

- sequence jump intensity/kernel；
- structure drift/diffusion/flow；
- jump 前后结构的快速/慢速 relaxation；
- condition、functional constraint 与 detailed-balance/非平衡设计目标。

一般 mixed discrete–continuous jump diffusion 已存在；蛋白质特异贡献必须是 stratification、jump–relax coupling 和可训练生成机制。

## 2. 最小 PoC

- 单链、固定长度 50–200 aa；
- 20 aa categorical sequence；
- residue frame/backbone SE(3) geometry；
- unconditional co-design + local mutation-conditioned relaxation；
- 不含 indel、ligand、多链、全原子。

## 3. 模型

- sequence CTMC/jump kernel `q(a→b | local geometry, condition, t)`；
- equivariant structure vector field/noise；
- jump transport map 将突变前 geometry state 映射到新层初态；
- compatibility potential 约束 sequence–structure；
- 可选 timescale separation：mutation event 稀疏，local relaxation 快。

## 4. 数据与训练

自然 sequence–structure pairs 提供静态联合分布；DMS+结构、MD、relaxation 或 teacher-generated mutation trajectories 提供动态 coupling。没有真实 kinetics 时不得把生成 time 宣传为物理时间。

训练分三步：

1. 分别验证 sequence jump 与 structure flow 基线；
2. 学 jump-conditioned relaxation/compatibility；
3. joint likelihood/flow-matching objective 与端到端采样。

## 5. 关键实验

- mutation 后结构变化与 refold consistency；
- co-design designability、novelty、diversity；
- sequence–structure mutual dependence，防止一条模态被忽略；
- jump 数、采样步数、timescale 与长度稳定性；
- 与 MultiFlow、two-stage generator+MPNN、并行独立 CTMC+flow、Sticky Jump baseline 对照。

## 6. 阶段门

- Gate 1：固定序列下结构过程、固定结构下序列过程分别不劣于小基线。
- Gate 2：coupled 模型在 mutation-conditioned relaxation 上显著优于独立/弱耦合模型。
- Gate 3：joint sampling 在 matched compute 下改善 sequence–structure consistency 且不牺牲 novelty。
- No-Go：目标不可归一/训练不稳定、time interpretation 不清、优势完全来自更大网络。

## 7. 资源

8–32 GPU，10k–60k H100 等效 GPU-hours；3–5 人；3–6 月 PoC。全原子/complex 扩展需 32–128 GPU 和额外 6–12 月，只在三个阶段门全部通过后批准。

## 8. 参考

- [Sticky Jump Diffusions](https://arxiv.org/abs/2607.10951)
- [MultiFlow](https://proceedings.mlr.press/v235/campbell24a.html)
- [FrameFlow](https://arxiv.org/abs/2310.05297)
- [Diffeomorphic Optimization](https://arxiv.org/abs/2607.00947)
- [Teacher/Baseline 注册表](../../prd/08-Teacher模型与Baseline注册表.md)
- [当前路线图](../../prd/09-Route03至10创新项目路线图.md)
