# E1 首轮验收范围｜GPU 单步和短任务

本页摘录 2026-12-29 工作区的任务范围，便于独立分支复核。原计划为 `prd/dynamic_protein_generation.md` 第 10 节 E1 与第 11 节，分工表为 `prd/dynamic_protein_tracks.csv` 的 E1 行。完整总计划及其他方向由主工作区维护。

**第一目标是降低合格标签的总设备时。** 对照必须同输入、同物理目标、同输出频率，包含准备、独立热化、读回、保存、失败和退出。单 GPU 正式性能测试独占，记录并发的共享设备试验只评估调度。第一轮可分步验证各项设想。完整流程没有可靠收益就不替换基线。

| 交付项 | 本轮证据 |
|---|---|
| 单体系和真实批量成本，检查是否污染其他副本 | [逐进程 profile.csv](../results/2026-12-29/E1/profile.csv) · [分体系与范围](../results/2026-12-29/E1/systems.csv) · [独立性核对](../results/2026-12-29/E1/isolation.csv) |
| 不同规模、溶剂比例、原生和实验实现的分项计时 | [内核 profile.csv](../kernel/results/2026-12-29/E1/K01/profile.csv) · [力与能量](../kernel/results/2026-12-29/E1/K01/accuracy.csv) · [暴力近邻检查](../neighbor/README.md) |
| 漂移、温度与集合误差 | [50 ps](../results/2026-12-29/E1/drift.csv) · [1 ns](../kernel/results/2026-12-29/E1/K01/drift_summary.csv) · [温度](../results/2026-12-29/E1/replicas.csv) · [集合](../results/2026-12-29/E1/quality.csv) |
| 结论、失败记录、代码版本和复算 | [首轮结论](../../README.md) · [过程](../LOG.md) · [复算](../METHODS.md) |
