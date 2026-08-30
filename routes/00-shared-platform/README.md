# Route 00 — Scientific Data & Evaluation Substrate

> **历史归档：不属于当前 Route 03–10 项目。本路线不立项、不训练、不占用预算。** 当前实验所需的 I/O、benchmark 和日志由各 Route 的最小工程支持承担。

原历史定位：所有路线的共享地基。

## 一句话结论

本文只保留旧方案供追溯，不代表当前执行顺序。当前入口见 [Route 03–10 路线图](../../prd/09-Route03至10创新项目路线图.md)。

## 关键指标

- 3–6 个 teacher adapter 端到端可用；
- 100% 样本具备 provenance、license、version、seed；
- temporal/family/target OOD split 泄漏审计通过；
- 基线重复运行的指标与成本稳定；
- 一次候选生成、复折、评分、排序可以完全复现。

## 资源与时间

- 团队：2–3 名 ML/数据工程 + 1 名计算生物学；
- 集群：8 张 H100 等效即可起步；
- 工期：4–8 周；
- 计算：2k–10k H100 等效 GPU-hours，主要用于基线和 teacher cache。

执行细节见 [PRD](PRD.md)。
