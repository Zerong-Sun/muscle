# Route 03 v3 PRD — Competence-Routed Scientific Distillation

版本：v3.1｜优先级：P1/P2｜依赖：通过 Gate T 的 teacher pool 与冻结独立裁判

## 1. 可证伪主张

异构 scientific teachers 的能力不是全局常数，而随 task、residue/region 和 generative timestep 变化。student 若显式学习局部 competence、abstention 和 disagreement，可在 OOD、组合约束或 teacher 冲突子集超过任何单 teacher，而不只是压缩模型。

## 2. v0 范围

- 任务：structure-conditioned sequence、motif/backbone generation、sequence–structure consistency、candidate value/uncertainty。
- teacher：首选 Complexa + RFD3 两个不同归纳偏置的 geometry generator，DPLM-2 + LigandMPNN 做联合模态/序列监督；Protenix-v2 + Chai-1 作为冻结独立裁判，不进入 student loss。
- 模型：100–300M smoke；0.6–1.5B research。只有 scaling 与数据充分才进入 3B。

## 3. 架构

- sequence/residue trunk + SE(3)-aware geometry trunk；
- task、region、time-conditioned competence router；
- shared latent + small private blocks/heads；
- geometry/generation/value/uncertainty/abstention heads；
- router 输出 teacher mixture 与“当前无可信 teacher”。

首版不做大规模 token MoE；Route 05 才处理动态计算。

## 4. 监督层级

Endpoint、relational geometry、trajectory、cycle consistency、preference 和 epistemic uncertainty。必须保留 teacher failed/catastrophic 样本；失败边界本身是监督。

## 5. 训练

P0 natural replay；P1 表示与几何 KD；P2 trajectory KD；P3 competence routing；P4 preference 与 calibration。每阶段冻结 checkpoint 并运行 retention suite。

核心 ablation：single-best、uniform、global competence、task-only、task×region、task×region×time；endpoint-only vs relational/trajectory；shared vs shared+private。

## 6. 评估与阶段门

Primary：disagreement/OOD/compositional slice 相对 best teacher 的净增益、Generalist Retention Score、calibrated uncertainty/abstention、matched FLOPs 下与 teacher ensemble upper bound 的差距。

Go：四个任务至少三个达到 specialist 90%，至少一个关键 OOD slice 显著超过所有单 teacher，GRS ≥0.90，holdout oracle 同方向。  
No-Go：仅在蒸馏 teacher 自评分提升、router 退化为单 teacher、novelty collapse 或许可不允许训练。

## 7. 资源

16–64 H100；teacher generation 20k–100k、训练 15k–80k H100 等效 GPU-hours；3–6 月；6–9 人。V100 可做 smoke，不建议承担正式 1B 多模态训练。

## 8. 参考

- [ProteinDPO](https://doi.org/10.1038/s41592-026-03137-3)
- [MultiFlow](https://proceedings.mlr.press/v235/campbell24a.html)
- [RFD3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12458353/)
- [Teacher/Baseline 注册表](../../prd/08-Teacher模型与Baseline注册表.md)
- [当前路线图](../../prd/09-Route03至10创新项目路线图.md)
