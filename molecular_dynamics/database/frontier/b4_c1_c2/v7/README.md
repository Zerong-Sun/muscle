# V7｜1kwgA03 的 8 对端点中有 7 对短时保持，桥中点出现手性错误

2026 年 12 月 30 日，在 320 K 下生成同一蛋白的双向几何桥，8 对中有 7 对在独立校正后保持预期两侧。仅 1 条桥在两次校正后都保持投影单调，这条桥的中点出现 Cα 手性翻转。因此没有一条同时满足这两项。全实验 100.527 秒，无法给出等质量加速比。[预案](PROTOCOL.md) · [逐桥结果](results/2026-12-30/V7/analysis/summary.csv)

[生成](#generate) · [独立复核](#checks) · [物理缺陷](#limits) · [计时](#time) · [复算](#replay) · [来源](#sources)

<a id="generate"></a>
## 如何生成跨候选核心的全原子坐标

只用 mdCATH 的 1kwgA03 在 320 K 下的 0、1 号副本各前 400 帧。复用 [B1 模型](../../b1/v1/results/2026-12-29/03-md/states.json)将 96 维几何特征投影为 q，随后独立重建开发特征并重拟合比对。q 的两个方向代表候选核心。B1 未确认两个亚稳态。

以 q≤−0.8、q≥0.8 为两个开发池。各取 4 个不同起点，每个起点提出 8 对对侧帧。对齐后将起点到主锚点的 Cα 均方距离、主锚点到另一帧的重原子均方距离相加，选最低者。两帧坐标按 85% 与 15% 合成一个目标。用直线连接起点和目标，另取 1/4、1/2、3/4 处的 799 原子坐标。[64 个候选与 56 个舍弃项](results/2026-12-30/V7/analysis/candidates.csv)的帧号按副本号 ×400 加帧下标编码。

校正前，8 个合成目标均在对侧核心。与最接近的开发帧的 Cα 对齐均方根偏差中位数只有 0.0146 nm，说明生成依赖已见过的对侧构象。每条桥五个节点均用独立双初速运行，以真实起点的 16 次直接发射作基线。原厂 OpenMM 8.6.1、M2 Pro OpenCL 单精度、Amber ff14SB 全原子、OBC2 隐式溶剂。最小化后无方向外力，320 K Langevin，步长 2 fs，预跑 0.2 ps，随后 1 ps 每隔 0.25 ps 取样。原 mdCATH 采用另一套显式水协议。

<a id="checks"></a>
## 端点能否保持，留出轨迹能否复现方向

五个观察时点均留在预期侧且末帧进入核心才算成功，带方向的 q 须始终大于 0.10、末帧至少 0.60。每对起点、终点各两次初速均合格才计入。方向与起点等权，同一节点类别的每次发射权重为 1/16，仅用于设计平均。没有可供恢复平衡分布的路径权重。

| 方向 | 起点保持 | 目标保持 | 两端均保持 | 两次均单调 |
|---|---:|---:|---:|---:|
| 负向正 | 4/4 | 4/4 | 4/4 | 0/4 |
| 正向负 | 4/4 | 3/4 | 3/4 | 1/4 |

直接起点 0/16 在观察期内连续三帧进入对侧，观察终止时按右删失处理。5 号桥一次初速的目标末帧有向投影 0.59762，刚好低于阈值。生成终点不代表从原点出发实际命中。[逐节点记录](results/2026-12-30/V7/analysis/nodes.csv)

2、3、4 号副本各取 400 帧，未参与本次生成，曾用于 B1 复核。校正目标的 16 个末帧各与 3 个副本分别比较，48 次均更接近对应侧。最近同侧与对侧的 Cα 对齐偏差中位数为 0.0744、0.1570 nm。这些比较共享起点和轨迹，不能视作 48 次独立实验。[逐副本距离](results/2026-12-30/V7/analysis/nearest.csv)

连续三帧确认时，三副本分别出现 1、1、2 次负到正和 2、2、2 次正到负。负、正侧的删失校正驻留中位数为 45、25 ns，单帧确认降到 12、8 ns。这些变化支持候选核心再访，不能标定物理寿命。[换侧](results/2026-12-30/V7/analysis/switches.csv) · [访问与删失](results/2026-12-30/V7/analysis/visits.csv) · [整副本重抽区间](results/2026-12-30/V7/analysis/dwell.csv)

<a id="limits"></a>
## 为什么不能把这些桥作为物理跃迁路径

事后逐原子检查发现，直线插值使中点的最短重原子键压缩到 0.0060–0.0461 nm。2、6、7 号桥的中点各有一个 Cα 的 N、C、Cβ 相对有向体积在最小化后变号，两个初速下均持续至末帧，涉及 GLU596、ASN611。唯一单调的 6 号也在其中。节点分别短跑，没有贯穿五点的物理时钟。[键长](results/2026-12-30/V7/stress/bonds.csv) · [逐帧翻转](results/2026-12-30/V7/stress/flips.csv)

另用 B1 的 8 个固定刚体旋转重算投影，双端保持变为 6–7 对，5、6 号判定随朝向变化。几何特征含数值计算的溶剂可及面积。保留原朝向结果，不按有利角度更新主结论。[朝向敏感性](results/2026-12-30/V7/stress/orientations.csv)

<a id="time"></a>
## 全实验 100.527 秒花在哪里

从现有 HDF5 和 B1 模型开始。读取、选择与生成冷进程 0.306 秒。GPU 阶段 93.865 秒，其中直接起点 14.352 秒、内部三节点 66.389 秒、目标 12.517 秒、归档重读 0.195 秒，余下为进程等开销。仅内部节点最小化便用了 50.324 秒。验收 6.356 秒，含从 800 帧重算开发特征 3.257 秒及重拟合与核对 0.012 秒。该模型在生成时直接读取，重算已计入总成本。事后朝向敏感性投影另计 5.165 秒。未计历史长轨迹生产或下载，不把完整验证成本当作单个端点成本。[原始耗时](results/2026-12-30/V7/wall.json) · [发射账本](results/2026-12-30/V7/md.json) · [审核](results/2026-12-30/V7/analysis/decision.json) · [附加诊断](results/2026-12-30/V7/stress/cost.json)

<a id="replay"></a>
## 如何复算

在仓库根目录执行。仅需 NumPy 即可离线重建候选、驻留、手性与所有表格。6 项测试包括三帧确认、镜像、删失和档案一致性。

~~~sh
Z="$PWD"
cd molecular_dynamics/database/frontier/b4_c1_c2/v7
shasum -a 256 -c SHA256SUMS
"$Z/.venv/bin/python" -B -m unittest -q test_v7.py
~~~

如有[原始公开文件](https://huggingface.co/datasets/compsciencelab/mdCATH/blob/5e3ed8aec62b689e01751db16275fdcdbc39e47f/data/mdcath_dataset_1kwgA03.h5)，设置 H5 为实际路径。程序校验文件 SHA-256。接上段命令，实测 Python 3.11.5、NumPy 1.24.3、h5py 3.9.0、MDTraj 1.11.1.post2，GPU 独立环境为 Python 3.13、NumPy 2.5.5。重新积分允许浮点差异。

~~~sh
export P="$Z/outputs/dynamic/c5/env/bin/python"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
unset OPENMM_PLUGIN_DIR
export OUT="$PWD/results/replay-$(date +%Y%m%d-%H%M%S)"
python -B run.py
PYTHONPATH="$Z/outputs/properties/v35/xtc-env" python -B score.py "$OUT" "$OUT/analysis"
PYTHONPATH="$Z/outputs/properties/v35/xtc-env" python -B stress.py "$OUT" "$OUT/stress"
~~~

<a id="sources"></a>
## 原件与来源

[原始清单](../../sampling/source.csv) · [B1 研究记录](../../b1/README.md) · [原子及力场](../../internal/system_md.py) · [开发特征](../../b1/v1/inputs/1kwgA03.npz) · [冻结摘要](protocol.sha256) · [生成](generate.py) · [实测](gpu.py) · [计时](run.py) · [重投影](score.py) · [逐表复核](evaluate.py) · [物理检查](stress.py) · [测试](test_v7.py) · [初次生成核对](results/2026-12-30/pregpu/proposal.json) · [正式档案](results/2026-12-30/V7/) · [校验清单](SHA256SUMS)
