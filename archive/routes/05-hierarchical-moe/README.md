# Route 05 v3 — Foveated Adaptive Multiresolution Generation

定位：模型栈的动态算力层；用“哪里值得算”取代笼统的超大 all-atom MoE 愿景。

每个 residue/region/timestep 在 token、frame、backbone、all-atom 间选择分辨率和网络深度。创新性 4.5/5，可行性 3.5/5；PoC 32–128 H100，4–8 月。

只有 Route 04 的 region/process value 已可靠且 matched-FLOP 小模型有增益，才批准扩展。成功必须体现在功能位点精度/实际计算，而不是 total parameters。

见 [执行 PRD](PRD.md)、[当前路线图](../../prd/09-Route03至10创新项目路线图.md) 与 [Teacher 注册表](../../prd/08-Teacher模型与Baseline注册表.md)。
