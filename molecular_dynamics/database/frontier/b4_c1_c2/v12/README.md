# V12｜最小化时的手性保护未能持续到自由动力学阶段

2026 年 12 月 30 日，针对 [V9 已有的手性错误](../v9/README.md)，对同一蛋白的 8 条几何桥、40 个节点、80 次独立发射逐项配对。只在能量最小化时加入手性惩罚，随后撤除。**最小化结束时的通过不能代替撤除后的复核。** [预案](PROTOCOL.md) · [路径对照表](results/2026-12-30/V12/paired/paired.csv)

[处理](#design) · [结果](#result) · [成本](#time) · [复算](#verify) · [来源](#refs)

<a id="design"></a>
## 如何只改动最小化阶段

沿用 1kwgA03、320 K、Amber ff14SB 与 OBC2 隐式溶剂。重新生成所有节点，逐元素核对 V9 坐标和方向，复用每条发射的速度种子和恒温器种子。每个节点有两个初速。所有路径使用同一组参数。

对 44 个具有 Cβ 的残基检查有向体积。以从 Cα 指向 N、C、Cβ 的三个向量的行列式乘以模板符号，记为 v，单位 nm³。仅当 v 低于 0.0015 时，加入 0.5 K (0.0015−v)² 的能量，K 取 5×10⁹ kJ mol⁻¹ nm⁻⁶。最小化结束立即将 K 设为零。80 次均记录了开启值和关闭值，积分时没有手性约束。[实现](guard.py) · [逐次开关记录](results/2026-12-30/V12/guard.json)

每次先预跑 0.2 ps，再观察 1 ps，每隔 0.25 ps 保存一次。沿用 V9 两端保持、两个初速下各节点末帧的投影均单调、全部保存帧手性正确三项要求。节点各自启动，仍然没有沿桥连续推进的 MD 轨迹，不能从中推断平衡权重、真实跨态速度或百倍加速。

<a id="result"></a>
## 约束关闭后为何仍判失败

以任一初速出现翻转为一个节点失败。V12 在最小化结束时的 80 个快照均正确，0.2 ps 预跑结束时已有 5 个节点翻转，持续到观察结束。这只定位了首次观测到错误的时间段，不能说明具体触发机制。

| 检查项 | V9 | V12 |
|---|---:|---:|
| 最小化后翻转节点 | 5/40 | 0/40 |
| 预跑后翻转节点 | 5/40 | 5/40 |
| 最后一次观察翻转节点 | 5/40 | 5/40 |
| 两端保持 | 8/8 | 8/8 |
| 两次投影均单调 | 5/8 | 4/8 |
| 全部保存帧保持手性 | 5/8 | 4/8 |
| 三项同时满足 | 3/8 | 2/8 |

V12 只有 1、7 号同时通过。0、2、5、6 号在预跑后出现翻转，涉及 PRO595 或 GLU596。6 号仍有两个节点翻转，且失去单调性。5 号在原方案中通过，本次未通过。8 种旋转朝向的双端检查均通过，无法揭示内部节点的缺陷。起点直接发射仍为 0/16 三帧确认进入对侧。[逐帧手性](results/2026-12-30/V12/analysis/flips.csv) · [朝向](results/2026-12-30/V12/analysis/orientations.csv) · [留出几何](results/2026-12-30/V12/analysis/nearest.csv)

V12 原坐标沿用 V9，残基间的键长异常仍存在。下一轮可比较先修复肽键闭合再松弛、逐步撤力两种策略，要求撤除后持续无翻转，再讨论路径用途。

<a id="time"></a>
## 付出了多少新增成本

相同统计范围内，V9 用时 96.220 秒，V12 为 99.856 秒，增加 3.636 秒。V12 构建和生成用 0.497 秒、GPU 进程用 91.542 秒、重新验收用 7.816 秒。GPU 进程含原始起点、所有内部节点、目标和存盘。最小化总用时增加 2.107 秒。另生成配对表用时 0.125 秒，连同配对共 99.981 秒。各跑一批，时间差包含设备波动。未计历史长轨迹生产和调试。第一次启动因 OpenMM 参数签名校验失败，未执行 MD，修复后保持原方案重跑。[启动失败记录](results/2026-12-30/V12-build-error/error.txt) · [总计](results/2026-12-30/V12/analysis/decision.json) · [增量](results/2026-12-30/V12/paired/difference.json) · [逐项耗时](results/2026-12-30/V12/paired/timing.csv)

<a id="verify"></a>
## 一键复核三次实验

仓库根目录运行下面的命令即可。离线重放使用 Python 3.11、NumPy、SciPy、pytest，不需要 H5、MDTraj 或 GPU。V12 通过独立进程复核位置、权重、种子、手性开关、逐帧特征及表格，避免同名模块互相影响。

~~~sh
d=molecular_dynamics/database/frontier/b4_c1_c2
.venv/bin/python -B -m pytest -q -p no:cacheprovider "$d/v7/test_v7.py" "$d/v9/test_v9.py" "$d/v12/test_v12.py"
~~~

完整重算沿用 [V9 的环境](../v9/README.md#replay)，H5 指向原始 1kwgA03.h5。接上段命令，写入新目录。主表的 old 列沿用 V9 评分程序中的 V7 参照。要直接比较 V9 与 V12，请查看 paired/paired.csv。

~~~sh
Z="$PWD"
export P="$Z/outputs/dynamic/c5/env/bin/python"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
unset OPENMM_PLUGIN_DIR
cd "$d/v12"
shasum -a 256 -c SHA256SUMS
out="$PWD/results/replay-$(date +%Y%m%d-%H%M%S)"
python -B guard.py "$out"
PYTHONPATH="$Z/outputs/properties/v35/xtc-env" python -B ../v9/review.py "$out" "$out/analysis"
python -B compare.py "$out"
~~~

<a id="refs"></a>
## 原始来源

[预案摘要](protocol.sha256) · [坐标生成](../v9/local_frames.py) · [全原子发射](../v7/gpu.py) · [配对程序](compare.py) · [检查](checks.py) · [测试入口](test_v12.py) · [原始存档](results/2026-12-30/V12/) · [文件校验](SHA256SUMS)
