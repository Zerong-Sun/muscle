# Route 05 v3 PRD — Foveated Adaptive Multiresolution Generation

版本：v3.0｜优先级：P2｜依赖：Route 03/04

## 1. 研究主张

蛋白质设计的计算价值高度不均匀：active site、interface、motif、clash 与高不确定区域需要全原子和更深计算，稳定 scaffold 大部分区域只需 residue/frame 表示。模型应按 residue/region/timestep 动态选择分辨率与深度，而非对所有位置使用统一 all-atom 网络或仅做传统 MoE。

## 2. 分辨率与路由

候选表示层级：

- L0 sequence token；
- L1 residue frame；
- L2 backbone atoms；
- L3 local all-atom/side chain；
- L4 ligand/interface high-resolution patch。

router 条件：task、process value、uncertainty、functional importance、geometry stress、timestep 和 budget。动作包括升/降分辨率、增加/跳过 blocks、扩大局部邻域。

## 3. 前置数据

- 同一 candidate 的多分辨率对齐表示；
- active-site/interface/motif mask；
- side-chain、clash、chirality、refold failure 的 residue labels；
- dense multi-resolution teacher；
- Route 04 的 region value 与 value-of-computation。

没有可靠 region value 时只做 static multiresolution baseline，不训练自适应 router。

## 4. 模型和训练

1. 训练 dense 多分辨率 teacher 与固定 coarse/fine baselines。
2. 用 teacher error 和 Route 04 value 监督 oracle router。
3. 用 Gumbel/straight-through 或 budgeted RL 学离散选择。
4. distill 到 budget-conditioned policy，支持低/中/高预算。
5. 稳定后才考虑 shared experts；MoE 不是首要 claim。

损失：generative objective + cross-resolution consistency + local geometry + budget penalty + load/latency regularization。

## 5. 评估

必须 matched FLOPs、实际 wall time 和显存：

- active-site/interface all-atom RMSD、rotamer/chemistry validity；
- designability、independent refold、assay hit；
- quality/FLOP、quality/second、长序列 scaling；
- router overhead、分辨率占比、误升/误降率；
- OOD motif/ligand/length。

对照：uniform token/frame/backbone/all-atom、static region mask、dense same-FLOP、traditional token MoE、无 Route 04 value。

## 6. 阶段门

- 同 FLOPs 下，功能区域主指标提升 ≥15%，全局 designability 不降；或同质量减少 ≥30% 实际计算。
- router 在未见 target 上仍把高分辨率富集到真实失败/功能区域。
- 实际 wall-time 优势不能被动态 batching/通信开销吞没。
- 若仅增加 total parameters 而不改善 matched-active-compute，则停止扩规模。

## 7. 资源

PoC 32–128 H100；数据 10k–60k、训练 30k–150k H100 等效 GPU-hours；7–12 人；4–8 月。通用大规模版本可能需要 128–512 H100，但不在初始批准范围。

## 8. 参考

- [ESM All-Atom](https://arxiv.org/abs/2403.12995)
- [Sparse denoising protein generation](https://www.nature.com/articles/s42256-025-01100-z)
- [Atom-level representation learning](https://arxiv.org/abs/2605.22133)
- [Teacher/Baseline 注册表](../../prd/08-Teacher模型与Baseline注册表.md)
- [当前路线图](../../prd/09-Route03至10创新项目路线图.md)
