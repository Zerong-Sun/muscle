# D1 短时位移回放｜保留帧序有用，超过复制末帧的收益较小

2026-12-29，运行 2026-12-29-D1-L01。在五个结构域、四个留出组上，保留训练帧序使 0.064 和 0.128 ps 后的 Cα 位移误差比复制末帧低 3.70% 和 2.22%。**第二档有两个域与种子的组合未改善。** 此处输入包含三帧历史，检验的是同一模拟段内的短时响应。该结果不能回答单一起点能否找到第二态、状态能维持多久或不同状态如何转移。

[结果](#results) · [方法](#design) · [复算与来源](#replay)

<a id="results"></a>
## 原顺序能否超过两个对照

表内为每支逐残基三维位移的均方根误差（RMSE），单位 nm。先在域内平均四个分支、两个初速批次，再在每个拓扑内平均所属域，最后四组等权。乱序取三次重排的平均误差。[分组结果](runs/2026-12-29-D1-L01/by_group.csv) · [逐域逐种子及分支范围](runs/2026-12-29-D1-L01/scores.csv)

| 预测间隔 | 按原顺序训练 | 复制最后观测帧 | 段内乱序训练 | 对复制改善的域与种子组合 |
|---|---:|---:|---:|---:|
| 0.064 ps | 0.018212 | 0.018912 | 0.023098 | 10/10 |
| 0.128 ps | 0.029130 | 0.029792 | 0.033113 | 8/10 |

两个间隔的正序模型都在 10/10 个组合上优于乱序均值。预测 0.128 ps 时，种子 22002 的 1kloA01 和 1kwgA03 相对复制分别增加 0.000139 和 0.000602 nm。后者与 1gcyA02 同组，组均值会掩盖这次失败。各折共享训练来源，两个批次也共享准备起点，不能把十组或两百帧当作独立家族。仅凭优于乱序不能判定可学到跨态规律。

<a id="design"></a>
## 如何隔离同源体系与短轨迹

- 按 [CATH 分类](../classification.md)同时留出同一拓扑的所有域。训练只取其他组且使用另一运行种子，22001 和 22002 交换一次。测试仅限已有开发档案，不是全新盲测。
- 只选 320 K、ff14SB、OBC2 的 plain 和 plain_b。用 [A2 来源与掩码](../../../a2/v1/sources.py)逐支核对序列、几何、连续性、步序和用时单位。[40 个合格片段](runs/2026-12-29-D1-L01/segments.csv)每支保留第 72、104、136、168、200 步，每步 0.002 ps。禁用平衡权重与力，不拼接分支，不读取 10 ps 参考。
- 每帧独立去平移并旋转对齐本支第一帧。用上一步的位移乘一个系数，直接预测从当前帧到指定间隔后的位移。每个间隔等拓扑权重最小二乘拟合一次，每支分别有三个、两个训练窗口。复制的系数固定为零。乱序仅将训练集已对齐的五帧在支内重排，保留其集合，重排种子为 17、29、43。
- 预测函数只接收前三帧，分别预测第四、第五帧相对第三帧的位移。输入核验与各折共享同一份原始档案。评分阶段读回已冻结的预测和原始片段，不调用训练函数。

<a id="replay"></a>
## 如何复核与重跑

从仓库根目录执行。核验版本和片段摘要后复评分，重训使用新目录，已有目录会被拒绝。

```sh
m=molecular_dynamics.database.frontier.d1.v1.lag.response
d=molecular_dynamics/database/frontier/d1/v1/lag
.venv/bin/python -B -m "$m" verify "$d/runs/2026-12-29-D1-L01"
.venv/bin/python -B -m "$m" run "$(mktemp -d)/L01"
.venv/bin/python -B -m pytest -q tests/test_d1_lag.py
```

[计时](runs/2026-12-29-D1-L01/costs.csv)含读取、训练、冻结和复评分，墙钟 0.249 秒、CPU 0.243 核秒。未计解释器启动、末次写表和已归档的模拟。各次[拟合与推理成本](runs/2026-12-29-D1-L01/fits.csv)包含在冻结阶段，不重复相加。

- 设计与代码见 [protocol.md](../protocol.md)、[response.py](response.py)、[test_d1_lag.py](../../../../../../tests/test_d1_lag.py) 及 [classification.csv](../classification.csv)。
- 模拟输入见 [METHODS.md](../../../internal/METHODS.md)、[allocation.csv](../../../internal/results/allocation.csv)、[conformations.npz](../../../internal/results/conformations.npz) 和原始费用 [costs.csv](../../../internal/results/costs.csv)。
- 回放归档见 [manifest.json](runs/2026-12-29-D1-L01/manifest.json)、[segments.csv](runs/2026-12-29-D1-L01/segments.csv)、[predictions.npz](runs/2026-12-29-D1-L01/predictions.npz)、[scores.csv](runs/2026-12-29-D1-L01/scores.csv) 及 [by_group.csv](runs/2026-12-29-D1-L01/by_group.csv)。
