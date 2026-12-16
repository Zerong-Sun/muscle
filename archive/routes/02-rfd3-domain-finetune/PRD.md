# Route 02 v2 PRD — Experience-Conditioned Target Adaptation

> **状态：历史归档。Route 02 不属于当前项目，不训练、不计预算；当前范围为 Route 03–10。**

版本：v2.0｜优先级：P2（有历史 campaign 后）

## 1. 研究主张

学习跨 campaign 的 adaptation operator：给定基础生成模型、新靶点条件和 10–100 个初始实验，快速产生 target-specific adapter、guidance 或 search policy。它不再是“对 RFD3 做一次领域微调”；RFD3 只是可替换的 base generator。

由于 [ProteinGuide](https://www.nature.com/articles/s41587-026-03207-z) 已覆盖无需重训的通用属性 guidance，本路线的可发表 claim 必须是从多个历史项目学会如何适配一个完整未见 protein family。

## 2. 输入与输出

输入：base checkpoint、target/assay context、初始 sequence–structure–assay set、历史 adaptation episodes。输出三选一或组合：LoRA/adapter 参数、guidance/energy/reward head、mutation/search/acquisition policy。

## 3. 数据前置

- 最低 5–10 个，理想 20+ 个可比 campaign；
- 每个 campaign 含轮次、选择策略、成功与失败、batch、检测限、重复；
- assay endpoint 有统一 ontology，但保留 protocol/context 差异；
- leave-one-protein 与 leave-one-family-out，不能随机拆 variant；
- synthetic 与真实实验严格分层。

如果只有一个项目，退回旧版 domain adapter baseline，不宣称 meta-adaptation。

## 4. 模型与训练

P0 基线：frozen base + ranker、per-target LoRA、ProteinGuide-style guidance、从零 active-learning surrogate。  
P1：campaign encoder + hypernetwork，生成 LoRA 或 guidance parameters；episodic 模拟 8/16/32/64-shot adaptation；加入 uncertainty objective 与 capability anchor。  
P2：同时预测搜索半径、explore/exploit 比例和 Route 01/08 oracle 调用。

## 5. 评估

Primary：未见 family 的 assay regret、top-k hit rate、达到目标性能需要的实验数。Secondary：calibration、novelty/diversity、通用能力保留、adapter 生成时间。

成功门槛：至少 3 个 held-out campaigns 上，16/32-shot 稳定超过 per-target baseline；达到同等 hit rate 所需实验减少 ≥25%；通用能力下降 <5%。

## 6. 资源与计划

8–32 H100；数据/teacher 5k–30k、训练 2k–15k H100 等效 GPU-hours；4–6 人；8–12 周离线 PoC，3–6 月含新靶点前瞻验证。最大瓶颈是 campaign 数和 assay 语义一致性，而非显卡。

## 7. 风险

- 伪 meta-learning：同一 family 泄漏；以 family-held-out 防止。
- assay 不同量纲被错误共享；使用层级 likelihood/context encoder。
- adapter 只记住 target identity；做低同源与结构拓扑留出。
- base 权重不可训练；保留 inference guidance 输出形式。

## 8. 参考

- [ProteinGuide](https://www.nature.com/articles/s41587-026-03207-z)
- [EVOLVEpro](https://doi.org/10.1126/science.adr6006)
- [RFD3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12458353/)
- [总规划](../../prd/07-2026创新路线总规划.md)
