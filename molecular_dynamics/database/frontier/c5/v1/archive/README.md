# C5 历史配对｜短窗柔性误差随起点、赋权和观察窗口改变

2026-12-29。回读六个体系的 15 组短轨迹与生成校正配对。五个结构域使用相同长度的四副本，校正帧等权时，逐残基均方根波动（RMSF）的平均绝对误差比对照低 0.01033 nm。保持这些帧不变，恢复原权重后，误差回升 0.00736 nm。**权重选择会影响对生成校正的评价。** 本次只查已有帧，不能据此判断溶剂或力场的单独作用。

[起点与赋权](#starts) · [窗口](#window) · [来源与复算](#files)

<a id="starts"></a>
## 哪些比较固定了短轨迹窗口

每次有四个副本，每副本取五帧。表中时长按单副本计。等权与归档权重两列复用同一批生成校正帧。差值为归档权重误差减去未形变对照误差。五域先按域内种子平均，再按域等权平均，区间为域均值范围。Villin 给种子间范围。样本少，范围仅作描述。[逐次设计与历史成本](results/2026-12-29/C5-archive-001/runs.csv) · [逐体系范围](results/2026-12-29/C5-archive-001/summary.csv) · [汇总](results/2026-12-29/C5-archive-001/cohorts.csv)

| 体系、归档与配对数 | 每副本实际采样时刻，ps | 对照 RMSF 误差，nm | 校正等权，nm | 校正原权重，nm | 配对差范围，nm |
|---|---|---:|---:|---:|---:|
| Villin，generation，3 | 1.2 至 2.0，每 0.2 | 0.04560 | 0.04040 | 0.04124 | −0.00530 至 −0.00346 |
| Villin，internal，2 | 0.144 至 0.400，每 0.064 | 0.05610 | 0.05062 | 0.05588 | −0.00043 至 −0.0000045 |
| 五域，internal，10 | 0.144 至 0.400，每 0.064 | 0.03557 | 0.02525 | 0.03261 | −0.00942 至 +0.00498 |

- 同一行内核对了母坐标、引擎配置、初速种子、每副本步数与存帧时刻。Villin 的 generation 用 [prepare.csv](../../../generation/results/prepare.csv) 和 [states.csv](../../../generation/results/states.csv) 核验。internal 的存帧过程和初速种子按[归档源码](../../../internal/correct.py)及[每段步数](../../../internal/results/runs.json.gz)复核。约束后的速度向量未归档，同种子不能证明实际速度逐项相同。
- 两套 Villin 的起点生成方式、试跑方式和存帧时刻不同，不能用两行差值估计窗口效应。五域采用 ff14SB、OBC2、320 K 朗之万积分，Villin 为 Amber99SB、TIP3P、300 K 初速的 Verlet。跨体系还改变了协议，不作溶剂对照。
- [paired.csv](results/2026-12-29/C5-archive-001/paired.csv) 的 archived 比原始两组，equal_weights 固定帧权后比两组起点方案，weight_only 在同一校正坐标上从等权改回原权重。delta 均为 variant 减 control，负数表示误差下降。初始接触和近邻新接触按百分点（pp）计，RMSF 和回转半径按 nm 计。五域等权校正时，初始接触误差反而从 7.54 增至 7.99 个百分点。四个指标均与同协议的两条完整参考分别比较，再平均绝对误差。原权重结果与[原评分](../../../internal/results/scores.csv)及 [Villin 评分](../../../generation/results/scores.csv)逐项核对。

<a id="window"></a>
## 同一条轨迹只看前半段会怎样

固定时间起点与保存间隔，只缩短终点，保留该窗口内全部帧。两条参考轮流充当候选和评价目标，每次都对**另一条完整参考**评分。两个方向共用两条轨迹，不能按独立重复计算显著性。该对照包含缩窗带来的帧数下降。[逐次 half_minus_full](results/2026-12-29/C5-archive-001/paired.csv) · [参考运行成本](results/2026-12-29/C5-archive-001/controls.csv)

- 五域从 10 ps 缩至 5 ps，每 0.2 ps 一帧。RMSF 误差从 0.01390 升至 0.01553 nm，五域差值范围为 −0.00350 至 +0.00391 nm。
- Villin 从 1,000 ps 缩至 500 ps，每 50 ps 一帧。误差从 0.01301 升至 0.01739 nm，两个方向分别增加 0.00392 和 0.00484 nm。

<a id="files"></a>
## 怎样复核归档

从仓库根目录运行。第一条只读核验，追加 `--out 新目录` 可另存。第二条覆盖窗口错配、初速种子不一致、参考复用和加权分解。

```sh
.venv/bin/python -B -m molecular_dynamics.database.frontier.c5.v1.archive.review
.venv/bin/python -B -m pytest -q molecular_dynamics/database/frontier/c5/v1/archive
```

- [review.py](review.py) 与 [test_review.py](test_review.py)。[meta.json](results/2026-12-29/C5-archive-001/meta.json) 记录来源和代码 SHA-256、软件版本及本次复算成本。历史耗时来自 [costs.csv](../../../internal/results/costs.csv)、[controls.csv](../../../internal/results/controls.csv)、[measurements.json](../../../generation/results/measurements.json) 和 Villin 的 [101 日志](../../../../../gpu/results/v1/ns_stock_101.log)、[202 日志](../../../../../gpu/results/v1/ns_stock_202.log)。历史运行共用设备，冷启动耗时不能当成加速证据。
- [internal 坐标与参考](../../../internal/results/conformations.npz) · [generation 坐标](../../../generation/results/conformations.npz) · [四项指标](../../../internal/assess.py) · [原始协议和时间单位](../../../internal/METHODS.md#data) · [Villin 协议](../../../generation/README.md#generate)。
