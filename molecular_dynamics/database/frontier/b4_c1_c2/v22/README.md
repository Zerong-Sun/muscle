# V22｜考虑氢原子排斥降低了 1gcyA02 的构象能量，开放侧链转动未带来额外收益

2026 年 12 月 31 日，在同一蛋白的 16 个匹配提案中，加入含氢排斥后，固定侧链的端点势能全部下降，配对差中位数为 −911.5 kJ/mol。这项结果来自**事后对照**。预设主比较中，进一步开放侧链与末端旋转，只有 3 个端点的势能下降。联合生成的 16 条路径全部通过离散几何检查，用时 8.803 秒。此处测的是短程动力学校正前的输入质量，尚无等精度加速证据。[配对结果](results/analysis/paired.csv) · [交接记录](results/pool.json)

[主要比较](#results) · [物理诊断](#physical) · [生成方法](#methods) · [耗时与交接](#cost) · [复算](#replay) · [原始文件](#sources)

<a id="results"></a>
## 比较相同起点与先验时，哪一项改动带来收益

前三项比较条件见[主试验预案](PROTOCOL.md)。每行 16 条，几何通过要求一条路径的 5 个节点全部满足相应门槛。能量列为各路径端点相对起点 A 的势能增量中位数，单位 kJ/mol。力列为每个端点受力最大原子的力模长中位数，单位 kJ/(mol·nm)。几何失败也纳入统计。[汇总](results/analysis/summary.csv) · [逐条记录](results/analysis/cases.csv)

| 生成条件 | V18 几何通过 | 加查氢和键长后通过 | 端点增能 | 最大原子力 |
| --- | ---: | ---: | ---: | ---: |
| 联合旋转 joint | 16 | 16 | 694.94 | 4,640 |
| 固定侧链和末端 locked | 16 | 16 | 672.29 | 4,640 |
| 沿用 V18 损失 control | 15 | 3 | 43,396.61 | 1,229,509 |
| 固定并移除含氢排斥 heavy_only，事后对照 | 16 | 16 | 1,607.68 | 43,726 |

![上图用对数横轴显示四组端点增能，下图中联合旋转相对固定侧链有十三项升高、三项降低](energy.svg)

图中每个点代表一条提案，同一行的四个高度区分四组先验。[制图数据](results/analysis/cases.csv) · [制图程序](chart22.py)

- **预设主比较**。固定 140 轮上限和含氢排斥，joint 减 locked 的同编号势能差中位数为 +14.77 kJ/mol，按先验整组重抽的分位区间为 +12.63 至 +21.87。实际侧链 χ 和末端角的逐条均方根变化分别为 1.24° 至 7.49° 和 1.04° 至 5.38°。
- **原方法对照**。用本次新先验重跑原损失，80 个节点合计出现 64 次氢与重原子过近、33 次氢与氢过近及 1 次重原子碰撞。原方案还采用不同排斥形式、较少约束节点和 110 轮上限，无法独立归因。
- **[补充对照](ABLATION.md)**。只关闭 locked 中的含氢排斥，仍有 16 条几何合格，但每条端点势能及最大原子力都更高。locked 减 heavy_only 的势能差中位数为 −911.49 kJ/mol，分位区间为 −949.66 至 −850.39。硬距离门槛漏过了这些异常。

同组四档强度连续热启动，不能按 16 个独立样本处理。[重抽程序](report22.py)枚举有放回抽取 4 组的全部 256 种有序结果，取每次 16 个配对差的中位数，再报第 2.5 和 97.5 百分位。仅四组先验、一个起点和一种蛋白，区间只描述本池的敏感性。

<a id="physical"></a>
## 离散几何合格后仍有什么问题

[320 个节点](results/analysis/nodes.csv)使用相同的无引导力场计算瞬时势能和力。其中预设三组 240 个节点，补充组 80 个节点。沿用 [V8](../v8/trial.py) 和 [V18](../v18/physical18.py) 的 Amber ff14SB 与 OBC2 隐式溶剂参数，使用 GBSAOBCForce 实现，OpenMM 8.6.1 单线程 CPU。未做最小化、约束投影或 MD，受力未扣除约束反力。表内各力场分项均为相对 A 的变化。近接触标签用原 PDB 残基序号，力标签用 OpenMM 从零起算的残基索引，两者按首段原子索引对应。

- A 的势能为 −4,194.39 kJ/mol。联合生成每条端点仍高出 489.28 至 817.43 kJ/mol。A 的最大原子力为 4,626.39 kJ/(mol·nm)，与 joint 和 locked 全部端点的最大原子力落在同一原子 131.SER9.C。
- 比较 joint 与 locked 的同编号端点，周期扭转项差值中位数为 +18.28 kJ/mol，非键项为 −4.29，隐式溶剂项为 −5.10。各项中位数不能直接相加。下一轮可单独测试把扭转势加入目标函数，先量化它能否抵消侧链偏转开销。
- 64 条路径均达到各自迭代上限，优化器没有报告收敛。五个节点的目标最小距离均单调不减，所有端点均达到原三对 Cα 距离 ≥0.83 nm 的局部打开条件。该条件参与生成，只能检验是否完成指定变形。离散节点也不能保证连续无碰撞。驻留、跨稳态转移、平衡概率及动力学精度须另行检验。

<a id="methods"></a>
## 怎样在共价图上同时生成骨架和含氢侧链

从同一 [A 结构](../../b2/v1/inputs/1gcyA02.npz)出发，含 56 个氨基酸残基和两端帽基，共 797 个原子。只解压[开发轨迹](../../internal/data/1gcyA02.npz)的副本 0、1，各 400 帧，重拟合并核对 [V11 的 33 对距离](../v11/results/1gcyA02/edges.json)。其他保形项由 A 提供。未使用留出评分和后续 MD 标签。

[内坐标程序](branched22.py)只绕删除后可将共价图一分为二的键旋转。111 条骨架轴、73 条侧链 χ 轴和 49 条末端轴组成一棵分支树。对子树按祖先关系批量合成刚体变换，反向累加子树力和力矩，得到全部 233 个角的导数。主组 80 个节点的共价键长度变化最大为 3.22×10⁻¹⁵ nm。[轴定义](results/axes.json) · [节点检查](results/geometry.json)

[生成程序](generate22.py)用四组新随机先验，每组从弱到强依次优化四个目标。三处加入平滑排斥，五处复核键长、手性和碰撞。完整参数见[预案](PROTOCOL.md)及[运行快照](results/freeze.json)。

<a id="cost"></a>
## 哪部分耗时计入后续端到端比较

[交接记录](results/pool.json)中，准备及拟合 0.409 秒，生成 8.257 秒，几何筛选 0.057 秒，存档和其他开销 0.079 秒。合计 8.803 秒，按未舍入数相加，无丢弃，无物理校正。后续消费该池应一次计入这笔成本，另计抽样、校正、直接对照和验收。

[研究成本明细](results/analysis/accounting.json)另列两个预设对照 11.127 秒、三组物理诊断 6.382 秒、补充对照含物理诊断 11.474 秒、统计 0.495 秒。全部阶段累计 38.281 秒。各段采用程序内墙钟，未计解释器启动前开销、最后计时回执写入、历史轨迹获取、绘图及下游检验。未将诊断用时当作速度收益。

[pool.npz](results/pool.npz) 内的 starts 是 16 × 797 × 3 的未校正纳米坐标，顺序与 A 相同。ids 为 4 × source + strength，两个索引均从零开始，scale 为实际强度。valid 为五节点几何标记，ca 为 Cα 原子索引。四组共享同一物理起点，source 只标识角先验。下游应先核对 [pool.json](results/pool.json) 中的摘要，再载入全部编号。该接口不提供热力学权重。

<a id="replay"></a>
## 如何离线复核和重新生成

从仓库根目录执行。离线检查需要 NumPy 和 SciPy，无需 OpenMM。10 项检查覆盖开发集、键图、变换、梯度、所有存档节点的重建、交接、配对统计和图表。

```sh
Z="$PWD"
cd molecular_dynamics/database/frontier/b4_c1_c2/v22
shasum -a 256 -c SHA256SUMS
"$Z/.venv/bin/python" -B verify22.py -q
```

在同一终端按以下顺序从头再跑，数据另存新目录。原测环境为 Python 3.11.5、NumPy 2.4.6、SciPy 1.17.1，物理单点另用 OpenMM 8.6.1。不同平台的优化路径和墙钟可能不同。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OPENMM_CPU_THREADS=1
unset OPENMM_PLUGIN_DIR
PY="$Z/.venv/bin/python"
MM="$Z/outputs/dynamic/c5/env/bin/python"
out="$PWD/replay-$(date +%Y%m%d-%H%M%S)"
"$PY" -B generate22.py "$out" pool
"$PY" -B generate22.py "$out" controls
"$MM" -B energy22.py "$out"
"$PY" -B ablation22.py "$out" "$MM"
"$PY" -B report22.py "$out" "$out/analysis"
```

<a id="sources"></a>
## 原始文件与来源

- 输入和方法包括[原子定义](../../internal/data/1gcyA02.pdb)、[共价键](../../internal/data/1gcyA02.bonds)、[距离拟合](../v11/collective.py)、[原骨架实现](../v18/backbone18.py)和[V20 异常诊断](../v20/README.md)。
- 逐路径角度和五节点坐标见[联合旋转](results/paths.npz)、[固定侧链](results/locked_paths.npz)、[原损失](results/control_paths.npz)和[补充对照](results/ablation/locked_paths.npz)。
- [物理计算](energy22.py)与[补充对照程序](ablation22.py)分别生成[主试验](results/physical.npz)与[补充试验](results/ablation/physical.npz)原始数据。[配对明细](results/analysis/pairs.csv)、[离线验证](verify22.py)和[文件校验表](SHA256SUMS)用于复查。
