# C4 研究记录｜怎样分开检验网格误差、短片段拟合和独立发射

2026-12-29，数值实验 C4-001 至 C4-004。要估计的是先到 B 的概率和到 B 的平均时间。三个误差来源分开记录。网格与连续积分比较，短片段预测与同一有限链的精确解比较，独立发射再检验从各位置出发的表现。结论见[一页报告](README.md)。

[网格](#grid) · [短片段](#fit) · [留出与反例](#check) · [补样与失败记录](#log) · [B1 交接](#handoff) · [复算与来源](#sources)

<a id="grid"></a>
## 怎样确认网格求解正确

在反射区间 [−1.5, 1.5] 令扩散常数为 1，生成算子为 Lf = f″ − V′f′。A 为 x ≤ −0.75，B 为 x ≥ 0.75。q 表示从 x 出发，在首次碰到 A 或 B 时碰到 B 的概率。m 是到 B 的平均时间，途中可以经过 A。二者均把起始时刻算作一次观测。

[grid.py](v1/grid.py) 对平势、双阱 V = 2(x²−1)² 和三阱 V = 1.25(1−cos(2πx)) + 0.4x，取 24、48、96、192 个等长区间。相邻点的跃迁率为 exp((Vᵢ−Vⱼ)/2)/Δx²，外墙处向内的速率加倍，对角取各行其余项之和的负数。A 内起点按 exp(−V) 的梯形积分权重归一。q 取边值 0、1 并在内部解 Lq = 0。m 仅在 B 取零，其余位置解 Lm = −1。起始均值是各点 m 按起始权重加总。

令 ℓ 为左端，a、b 为 A 右端和 B 左端。由 (exp(−V)f′)′ = exp(−V)Lf 积分，在内部得到

$$
q(x)=\frac{\int_a^x e^{V(y)}\,dy}{\int_a^b e^{V(y)}\,dy},
\qquad m(x)=\int_x^b e^{V(y)}\int_{\ell}^y e^{-V(z)}\,dz\,dy.
$$

连续参照用 80 点高斯求积，起始均值交换积分次序单独计算。平势下 m = ((b−ℓ)²−(x−ℓ)²)/2，A 内均值 2.4375。网格加密一倍，双阱、三阱的三项误差都约降至原来的四分之一。[解析单测](v1/test_grid.py) · [逐网格结果](v1/results/2026-12-29/C4-001/grid.csv)

| 势能面 | 连续起始均值 | 24 区间均值 | 192 区间均值 | 192 区间最坏 q 误差 |
|---|---:|---:|---:|---:|
| 双阱 | 4.814285 | 4.764712 | 4.813501 | 0.00000647 |
| 三阱 | 8.130851 | 7.704581 | 8.123800 | 0.00005574 |

时间均为无量纲模型单位。24 区间的三阱起始均值相对连续值仍偏低 5.24%，因此后续使用同网格的 7.704581 判定拟合误差，不能将其当成连续真值。

<a id="fit"></a>
## 怎样用短片段估计两个函数

[过程和随机流](v1/model.py)由 24 区间网格得到 P = I + ΔtL。将 P 代回有限链的首步方程，消去 Δt，正好得到上述网格方程。第三个过程用位置和上一步方向共同定义状态，时间单位为步。32 批独立训练均固定起点、滞后和方法，共用同一批片段。首轮不从第 3、9、15 格启动训练，片段仍可经过这些位置。这检验了起点间的插值，不能证明对全新区域有效。[预案](v1/PROTOCOL.md) · [输入和代码摘要](v1/results/2026-12-29/C4-001/inputs.json)

- **粗分箱**将相邻三格归为一组，同一组取相同值。边界单列。
- **伽辽金近似**用少数分段线性函数加权表示待求函数。用 7 个系数拟合 q，11 个系数拟合 m。历史版再按上一时刻的位移方向分别设系数。使用的是显式历史，未实现记忆核递推。
- **条件转移**只用每段第一步估计向左、不动和向右的概率。在没有训练起点的三格插值这三种位移概率，再解首步方程。没有为这组另省片段生成成本。

记 H 为 8 步与首次命中边界步数的较小值。q 在 A、B 都停止，m 仅在 B 停止。C 是起点到停止点的次数矩阵，D 是各行总数构成的对角阵，g 满足边值，Φ 是在相应边界为零的基函数矩阵。解

$$
\Phi^\mathsf{T}(D-C)\Phi w = \Phi^\mathsf{T}(t-(D-C)g).
$$

q 的 t 为零，m 的 t 为每个起点累计的 HΔt。短段到期未命中时仍保留停止点的预测。推导依据见 [Lorpaiboon 等，式 5–11](https://arxiv.org/pdf/2311.07881#page=2)，本项目实现见 [fit.py](v1/fit.py)。

<a id="check"></a>
## 为什么方程解得准仍会失败

1. [训练程序](v1/predict.py)先写入[算子](v1/results/2026-12-29/C4-001/operator.npz)与[冻结摘要](v1/results/2026-12-29/C4-001/frozen.json)。每个体系按 `体系_方法_字段` 取数组。`q`、`m` 的第一维为训练种子，第二维为状态。`*_op`、`*_rhs`、`*_coef`、`*_basis` 分别保存方程矩阵、右端、解和基函数，`conditional_transition` 保存一步转移。未放行的拟合也留存，必须联读[判定表](v1/results/2026-12-29/C4-001/validation.csv)。
2. [校准和验收](v1/evaluate.py)使用互不相交的随机流。校准每个起点完整发射 512 次。优先分等于 q 绝对偏差、m 绝对偏差除以校准起始均值、两种最大绝对停止残差之和，其中时间残差同样归一。每组取前三处，先写[补样名单](v1/results/2026-12-29/C4-001/navigation.csv)，再生成[验收数据](v1/results/2026-12-29/C4-001/validation.npz)。独立发射每个起点 8,192 次，用[另一套抽样程序](v1/shoots.py)按几何分布跳过自环，保留步数。超过 200,000 步整批报错，未发生截尾。
3. [评分程序](v1/score.py)读取冻结文件。每种方法取 32 次预测的均值，用独立短段在各起点、各滞后分别计算平均 q(停止点)−q(起点) 与 m(停止点)+HΔt−m(起点)。[逐点残差](v1/results/2026-12-29/C4-001/residuals.csv)的时间项除以精确起始均值。4、8、16 步共用短段前缀，不能算三次独立重复。另用完整发射比较[逐点预测](v1/results/2026-12-29/C4-001/starts.csv)。
4. 训练方程的代数残差都小于 4.08×10⁻¹⁰，三阱伽辽金在第 15 格的 16 步 q 和归一时间残差绝对值却达 0.04173 和 0.05058，均超过 0.04。失配发生在留出起点，按预案降级。[逐种子误差](v1/results/2026-12-29/C4-001/seeds.csv) · [区间及判据](v1/results/2026-12-29/C4-001/intervals.csv)
5. 拟合前从观测到的有向边检查所有非 B 状态到 B 的路径，并检查每个中间状态在先碰另一边界前分别能否到达 A、B。这个双向要求适用于本组已知应有双向通路的反例。删除含 11→12 的完整片段后，[32 批均拒绝](v1/results/2026-12-29/C4-001/gaps.csv)。再固定起点，混排全部后续帧，三组的[最坏独立发射概率误差](v1/results/2026-12-29/C4-001/shuffle.csv)均超过 0.74。混排也可能造出非局部跳步，因此只说明评分识别了这组破坏。

<a id="log"></a>
## 哪些尝试失败了，如何复核

- **C4-001** 完成网格、三体系训练和留出检验。三阱伽辽金只保留补样建议。下一轮仅比较新增片段的起点分配，训练与验收换用新随机流。[补样预案](v2/PROTOCOL.md)
- **C4-002** 评分读取起始分布时抛出 `KeyError: 'mu'`。[原脚本](v2/results/2026-12-29/C4-002/supplement.py.txt)遗漏了验证包的该字段。[原始预测](v2/results/2026-12-29/C4-002/operator.npz)和[失败成本](v2/results/2026-12-29/C4-002/costs.csv)保留，无有效评分。
- **C4-003** 补存既定起始分布后重跑。与失败批次比较，30 个预测数组和 13 个共有验证数组逐项一致，仅验证包新增 `mu`。[自动核对](v2/test_supplement.py) · [重跑评分](v2/results/2026-12-29/C4-003/validation.csv)。第 17 格独立发射的时间对数误差 0.1270 超过 0.08，按原规则保留降级决定。
- **C4-004** 维持 C4-003 的所有预测和判据，每个起点独立发射 65,536 次，不与上批合并。另用新短段复核残差。两批验证分别留档，重复使用同一拟合的区间不算增添了训练证据。[复核预案](v2/RECHECK.md) · [逐点参考](v2/results/2026-12-29/C4-004/references.csv) · [复核评分](v2/results/2026-12-29/C4-004/validation.csv)

完整复跑时，[最初的复核脚本](v2/history/recheck_C4-004.py.txt)将临时目录名写入运行编号，导致表格比对失败。[修正后的入口](v2/recheck.py)沿用归档目录名，并检查旧脚本摘要和抽样代码。重新从种子生成的全部验证数组、参考表和评分均与 C4-004 一致。复算没有增加新的独立样本。

<a id="handoff"></a>
## 哪些 B1 输入能用于真实时间

[C4-B1-001](b1_review/results/2026-12-29/C4-B1-001/meta.json)核对 B1 冻结的 26 项。B1 的 `_q` 是投影坐标，取值不受 0–1 约束。仅按其 ±0.60 阈值逐副本数三段各有多少帧，不用这些帧推断稳态或拼接路径。75 条留出副本中 54 条覆盖三段，25 个条件中 14 个的三条副本都覆盖。仍无可放行边界。Villin 只有两条短记录，未计算覆盖。[逐副本计数](b1_review/results/2026-12-29/C4-B1-001/replicas.csv) · [逐条件决定](b1_review/results/2026-12-29/C4-B1-001/cases.csv)

`reasons` 记录主配置失败项。1kwgA03_320K 主配置未报错，但在滞后改为 8 和接触特征复核时失败，见 [B1 汇总](../b1/v1/results/2026-12-29/03-md/summary.csv)。本轮全部 26 项均不输出蛋白到达概率、首达时间或训练标签。

<a id="sources"></a>
## 复算命令与原始资料

从仓库根目录执行。[读取程序](readout.py)只对通过的合成组合返回 32 个算子的均值。位置编号为 0–24，方向仅在有记忆的游走中取 −1 或 1。以下三条依次读取向右的游走结果、被拒绝的三阱初版及补样后的三阱结果。被拒绝时概率和时间均为空，另给原因。读取时校验算子、判定表和复核所引用的上游清单。

```sh
.venv/bin/python -B -m molecular_dynamics.database.frontier.c4.readout persistent history 12 --direction 1
.venv/bin/python -B -m molecular_dynamics.database.frontier.c4.readout triple galerkin 15
.venv/bin/python -B -m molecular_dynamics.database.frontier.c4.readout triple targeted 15
```

正式运行使用 Python 3.11.5 和 NumPy 2.4.6。默认在临时目录复算表格并核对摘要。将三个 `-m` 命令分别追加 `--replay` 可从随机种子重建发射和训练，再逐项对照数组。用 `--out` 加一个不存在的路径可另存，避免覆盖历史记录。图表由 `MPLBACKEND=Agg /usr/bin/python3 -B molecular_dynamics/database/frontier/c4/figure.py` 生成，另需 Matplotlib、宋体和思源黑体或同类字体。

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -B -m molecular_dynamics.database.frontier.c4.v1.run
.venv/bin/python -B -m molecular_dynamics.database.frontier.c4.v2.supplement
.venv/bin/python -B -m molecular_dynamics.database.frontier.c4.v2.recheck
.venv/bin/python -B molecular_dynamics/database/frontier/c4/b1_review/audit.py
.venv/bin/python -B -m pytest -q molecular_dynamics/database/frontier/c4
```

- 任务来自[总计划 C4](../../../../prd/dynamic_protein_generation.md#c4)与[分工表](../../../../prd/dynamic_protein_tracks.csv)。停止方程依据 [Accurate estimates of dynamical statistics using memory](https://arxiv.org/abs/2311.07881) 第 II 节。
- 首轮[参数](v1/protocol.json)、[复算入口](v1/run.py)和[校准样本](v1/results/2026-12-29/C4-001/calibration.npz)。二轮[补样程序](v2/supplement.py)、[冻结预测](v2/results/2026-12-29/C4-003/operator.npz)及[独立复核程序](v2/recheck.py)。
- B1 原件为 [freeze.json](../b1/v1/results/2026-12-29/03-md/freeze.json)、[states.json](../b1/v1/results/2026-12-29/03-md/states.json)、[projections.npz](../b1/v1/results/2026-12-29/03-md/projections.npz) 与 [summary.csv](../b1/v1/results/2026-12-29/03-md/summary.csv)。[audit.py](b1_review/audit.py) 复核哈希和标志位。
