# B4 几何桥 V14｜肽键与碰撞检查全部通过，短程校正后仅 1 条桥满足全部条件

2026 年 12 月 31 日。在 1kwgA03 同一批 8 对已知端点上，内坐标重建和几何投影使 40 个节点全部通过预设的初始几何检查。经过无附加约束的最小化和短 MD，V14 仅 4 号桥通过，补做的 V14b 没有一条全部通过。**补充 Hα 方向约束减少了手性翻转，却没有解决短 MD 后的投影回折。** 两轮从已知端点到复验分别用时 122.624、121.885 秒。没有可据以判定等质量百倍加速的连续跃迁基线。[V14 预案](PROTOCOL.md) · [V14b 补充预案](PROTOCOL_B.md)

[主要结果](#results) · [生成和校正](#method) · [剩余问题](#fail) · [计时](#time) · [坐标接口](#api) · [复算](#run) · [依据](#refs)

<a id="results"></a>
## 哪些桥通过了相同的检查

每条桥两端、三个内部节点各用两套初速。以下分母均为 8 条桥。首先检查两端的局部保持、两套初速校正后的投影各自是否单调、全帧 Cα 手性。V14 另要求所有送入模拟的坐标和全部保存帧都通过肽键、重原子共价键与重原子碰撞检查。[V14 逐桥表](results/2026-12-31/V14/analysis/paths.csv) · [V14b 逐桥表](results/2026-12-31/V14b/analysis/paths.csv) · [统一复核 V9 与 V12](results/2026-12-31/V14b/analysis/same_criteria.csv)

| 方法 | 两端保持 | 两次均单调 | 全帧 Cα 手性 | 全帧几何 | 旧三项交集 | 加入几何检查后的交集 |
|---|---:|---:|---:|---:|---:|---:|
| V9 局部基 | 8 | 5 | 5 | 0 | 3 | 0 |
| V12 最小化时保护手性 | 8 | 4 | 4 | 0 | 2 | 0 |
| V14 跨残基内坐标 | 8 | 2 | 3 | 3 | 1 | 1 |
| V14b 补充 Hα 方向 | 8 | 2 | 6 | 6 | 0 | 0 |

V9、V12 的全帧几何是追加回查，旧判定原样保留。四种方法都使用同一批开发病例，不能当作四批独立样本。V14b 根据 V14 已观察到的失效现象设计，属于开发复验。各轮直接起点的 16 次短发射均未连续三帧确认进入对侧，保留右删失。

<a id="method"></a>
## 如何从全原子条件生成桥

- **给定条件。** 保持 [V9 端点](../v9/results/2026-12-30/V9/bridges.npz)的起点和目标信息。负到正、正到负各四条。只使用 0、1 号开发副本产生的条件，原始起点不变。目标也投影修复，故其最终坐标略变。两轮送入模拟的目标相对 V9 条件的 Cα 对齐均方根偏差中位数分别为 0.00639、0.00634 nm。
- **内坐标。** 以 49 对相邻 Cα 为局部基插值跨残基肽单元。以 N、Cα、C 为已知主链锚点，按键树用键长、键角、二面角重建其余 649 个原子。含氢共 799 个原子。然后用全链 L-BFGS-B 最小化几何残差，同时处理共价键、键角、跨三键距离、手性和非键排斥。[实现](coordinates.py) · [参数](PROTOCOL.md#build)
- **物理校正。** 所有几何投影力在进入 OpenMM 前移除。原厂 OpenMM 8.6.1、Apple M2 Pro OpenCL 单精度、Amber ff14SB、OBC2 隐式溶剂。最小化后进行 320 K、2 fs 步长的 Langevin 动力学，预跑 0.2 ps，随后观察 1 ps，每 0.25 ps 保存一次。两版分别重跑全部 80 次，速度和恒温器种子与 V9 配对。没有按分数补抽。[V14 发射](results/2026-12-31/V14/md.json) · [V14b 发射](results/2026-12-31/V14b/md.json)

端点按 B1 几何投影 q 在五个观察时点带方向值都大于 0.10、末帧至少 0.60 判定。要求 49 个相邻 C–N 键在 0.115–0.155 nm，重原子键在 0.095–0.190 nm，至少隔三键的重原子距离不小于 0.18 nm，44 个 Cα 手性无翻转。V14 与 V14b 在内坐标种子阶段均有 28/40 未通过，共有 264 对重原子碰撞。几何投影后均为 40/40 通过。32 个投影解中分别有 11、8 个达到 180 轮上限，保留最后一步并照常复验，不能称全部优化收敛。[V14 优化账本](results/2026-12-31/V14/proposal.json) · [V14b 优化账本](results/2026-12-31/V14b/proposal.json)

<a id="fail"></a>
## 为什么模拟前合格仍会失败

**氢原子揭示了遗漏的局部错误。** V14 在 GLU596 有 6 个节点的 Hα 与 Cβ 位于 N–Cα–C 平面同侧，6 个节点均在最小化后出现手性翻转，另有一处 TYR637 翻转。V14b 让 Hα 和 Cβ 采用同一参考系，并在投影时为 Hα 加入相反的有向体积约束。GLU596 的这六处错误全部消失。最小化后翻转节点从 7 个降到 2 个，两初速均持续至末帧。[主版诊断](results/2026-12-31/V14/diagnosis.csv) · [改版诊断](results/2026-12-31/V14b/diagnosis.csv)

**剩下的翻转位于两条单调桥的中点。** V14b 的 4、7 号在 TYR637 翻转。两者投影后 PHE610 的 HE2 与 TYR637 的 HA 相距 0.1202 和 0.1197 nm。重原子检查不覆盖这对氢。这是事后定位出的共同特点，尚不能据此断定翻转原因。下一轮需单独检验芳环几何、氢接触与最小化过程。

**肽键长正常不保证肽平面正常。** 用 ω 到 0° 或 180° 的最近角距大于 30° 作补充诊断。两轮各有 26/40 个输入至少一处超出，595–596 处有 22 个，596–597 处有 14 个。V14、V14b 观察末帧分别还有 11/80、10/80 个超出。初始与目标均保留 613–614 的顺式肽键，顺式本身未计作偏离。本项没有被追加为主验收阈值。[V14 分阶段统计](results/2026-12-31/V14/analysis/summary.csv) · [V14b 分阶段统计](results/2026-12-31/V14b/analysis/summary.csv)

**回折主要出现在松弛后。** 两版均从投影后 8/8 单调、最小化后 16/16 单调，降到末帧 8/16 单调。两次初速都满足的仅 4、7 号。每版四个相邻段各出现 3、1、1、4 次负向增量。各节点分别跑 MD，并没有一条连续运动轨迹从起点走到终点。单调性只评价几何顺序，不断言真实转移必须单调。[V14 投影增量](results/2026-12-31/V14/increments.csv) · [V14b 投影增量](results/2026-12-31/V14b/increments.csv)

V14b 的 16 个目标末帧各与 2–4 号留出副本比较，48 次均更接近预期侧。最近同侧和另一侧的 Cα 对齐偏差中位数为 0.0779、0.1546 nm。比较共用起点与副本。这能检验目标附近的几何一致性，不能确认两个亚稳态，也不能测出等待时间。[V14 距离](results/2026-12-31/V14/analysis/nearest.csv) · [V14b 距离](results/2026-12-31/V14b/analysis/nearest.csv)

<a id="time"></a>
## 两轮成本分别是多少

单位为秒。计时从已存在的 V9 端点文件开始，包含条件读取、重建、投影、存盘、所有物理发射和复查。未计入历史长轨迹、V9 端点生产及事后定位。GPU 进程含 CPU 侧构建、最小化与归档。两轮条件不同于原 mdCATH 显式水动力学。不能凭本表估计同精度采样速度。[V14 计时](results/2026-12-31/V14/analysis/decision.json) · [V14b 计时](results/2026-12-31/V14b/analysis/decision.json)

| 版本 | 全部生成 | 其中几何投影 | GPU 进程 | 其中内部节点最小化 | 验收与归档复查 | 条件总成本 |
|---|---:|---:|---:|---:|---:|---:|
| V14 | 3.867 | 3.348 | 113.741 | 57.469 | 5.014 | 122.624 |
| V14b | 3.720 | 3.184 | 113.466 | 54.618 | 4.697 | 121.885 |

<a id="api"></a>
## 怎样读取全部坐标和失败标记

两个目录 [V14](results/2026-12-31/V14/) 和 [V14b](results/2026-12-31/V14b/) 的接口相同。坐标单位 nm，最后两维为 799 个原子的 xyz，顺序见 [1kwgA03.pdb](../../internal/data/1kwgA03.pdb)。所有下标从 0 开始。

| 文件与字段 | 读取方法 |
|---|---|
| bridges.npz | conditions[路径, 端点] 是输入条件。seed[路径, 节点] 为投影前种子，raw[路径, 节点] 为经过几何优化、尚未最小化或积分的结构。direction 为 +1 负转正，−1 正转负。 |
| path0.npz 至 path7.npz | xyz[节点, 初速, 帧] 和 energy[节点, 初速, 帧]，后者单位 kJ/mol。节点 0–4，初速 0–1。帧 0 为最小化后，帧 1 为预跑后，帧 2–5 为随后 0.25–1 ps。 |
| analysis/interface.csv | 每版 520 行。40 行 raw 的 repeat、frame 均为 −1，另有 480 行保存帧。geometry_ok 是帧级判据，reasons 为失败项。MD 行权重 1/16 只对同一节点类别、同一帧的 8 路径 ×2 初速有效。 |
| analysis/seeds.csv | 含 16 行条件和 40 行未投影种子，用相同几何检查，未进行 MD。 |
| analysis/paths.csv | accepted 表示全桥通过。old_rule 为仅按 V9 三项检查的结果。with_ha 额外核对 Hα。 |

从本目录执行以下示例，无需重新积分。选择 geometry_ok 不能代替全路径验收。[V14 帧表](results/2026-12-31/V14/analysis/interface.csv) · [V14b 帧表](results/2026-12-31/V14b/analysis/interface.csv) · [读取和评分代码](quality.py)

~~~python
import csv
from pathlib import Path
import quality
root = Path("results/2026-12-31/V14b")
with (root / "analysis/interface.csv").open() as f:
    rows = list(csv.DictReader(f))
unminimized = quality.get(root, next(r for r in rows if r["stage"] == "raw"))
failed = quality.get(root, next(r for r in rows if r["geometry_ok"] == "0"))
~~~

<a id="run"></a>
## 如何离线复算及重跑

从仓库根目录执行。离线七项测试使用 Python 3.11、NumPy、SciPy，重建键树、检验梯度、检查档案与手性，对保存的几何特征重投影并比对所有评分表。无需原始 HDF5、OpenMM、MDTraj 或 GPU。

~~~sh
Z="$PWD"
cd molecular_dynamics/database/frontier/b4_c1_c2/v14
shasum -a 256 -c SHA256SUMS
"$Z/.venv/bin/python" -B checks.py -q
~~~

如要重做全流程，接上段命令。生成使用 NumPy 2.4.6、SciPy 1.17.1，GPU 使用独立 OpenMM 环境，重算特征使用 Python 3.11、MDTraj 1.11.1.post2。两轮写入独立新目录，重新积分时允许浮点差异。V14b 程序会校验同一父目录下 V14 已冻结的源码摘要。

~~~sh
export P="$Z/outputs/dynamic/c5/env/bin/python"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
unset OPENMM_PLUGIN_DIR
base="$PWD/results/replay-$(date +%Y%m%d-%H%M%S)"
"$Z/.venv/bin/python" -B run.py "$base/V14"
"$Z/.venv/bin/python" -B variant.py "$base/V14b"
for dir in "$base/V14" "$base/V14b"; do
  PYTHONPATH="$Z/outputs/properties/v35/xtc-env" python -B assess.py "$dir" "$dir/analysis"
  "$Z/.venv/bin/python" -B diagnose.py "$dir"
done
~~~

<a id="refs"></a>
## 原件和代码

[主预案摘要](protocol.sha256) · [补充预案摘要](protocol_b.sha256) · [V14 生成及物理执行](run.py) · [V14b 改动](variant.py) · [物理模拟](../v7/gpu.py) · [档案与计分](assess.py) · [事后定位](diagnose.py) · [测试](checks.py) · [文件清单](SHA256SUMS)
