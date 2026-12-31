# 腺苷酸激酶 V6｜只从开放态生成，跨域移动后仍缺少闭合接触

2026-12-30。在公开的 4AKE 到 1AKE 几何挑战中，用开放态提出 12 条路径，抽取 3 条做全原子校正。**原始端点 0/12 通过，双初速与路径验收 0/3 通过，直接法三次也均未命中。** 生成总用时 64.074 秒，直接法 23.332 秒，等质量速度无法估计。[预案](PROTOCOL.md) · [验收结果](results/2026-12-30/Analysis/decision.json)

[差距](#gap) · [方法](#method) · [成本](#cost) · [复算](#replay) · [来源](#sources)

<a id="gap"></a>
## 为什么域移动了，闭合仍未通过

按核心对齐后，两晶体 A 链 214 个 Cα 的均方根偏差为 0.797 nm。闭合检查要求 LID 和 NMP 两域沿目标方向的进度各至少为 0.65，剩余偏差各不超过原距离的 55%。27 对跨域新接触中，每帧至少恢复 11 对。新接触的初距至少 1.05 nm、目标距离至多 0.80 nm，预测不超过 0.85 nm 记作恢复。[评分定义](PROTOCOL.md#test)

[12 个原始端点](results/2026-12-30/Analysis/raw.csv)最多只恢复 6 对。下表按[发射汇总](results/2026-12-30/Analysis/jump-shots.csv)与[逐帧结果](results/2026-12-30/Analysis/jump-frames.csv)列出每条末端两次模拟的结果。进度是各自末三帧平均，验收则要求两次的末三帧逐帧合格。路径编号从 0 开始。

| 路径与运动顺序 | LID 进度，两次 | NMP 进度，两次 | 第一次末三帧恢复对数 | 第二次末三帧恢复对数 |
|---|---:|---:|---|---|
| 2，同步 | 0.864 / 0.866 | 0.666 / 0.614 | 6、6、6 | 6、6、5 |
| 4，LID 先行 | 0.567 / 0.557 | 0.440 / 0.457 | 0、0、0 | 0、0、0 |
| 9，NMP 先行 | 0.718 / 0.733 | 0.567 / 0.574 | 0、0、0 | 2、2、2 |

三条都通过节点结构和次序检查，端点均失败。直接法[三条轨迹](results/2026-12-30/Analysis/direct-shots.csv)末三帧的新接触恢复率均为零，整个观察窗内也未连续三帧命中。上述结果提示，仅靠两个域各自靠近环区，难以保证域间接触关系正确。[V10 后续复验](../v10/README.md)增加了域间几何信息。

<a id="method"></a>
## 生成器知道什么，短模拟验证什么

从 [4AKE 开放态](input/4AKE.pdb) 出发，生成器只用开放坐标和已知功能域划分。NMP 为第 30–59 位，LID 为第 122–159 位，其余为核心。每个域分别向 10–17 位环区靠拢，利用弹性网络和距离约束推进 16 个增量。三种运动顺序各设四档收缩。每组抽一条，抽签概率由均匀分布与紧凑度评分分布等量混合，最小为 1/8。校正系数 1/(4p) 只用于估计这组提案在等权目标下的表现，不赋予物理占比。[生成脚本](generate.py)

运行结束后才用 [1AKE 闭合态](input/1AKE.pdb) 坐标评分。案例和功能域已知，开发时已检查开放态的提案分数。两种晶体配体条件不同，模拟未加入配体。这里验证跨条件几何接近程度，无法据此确认同一环境中的两个稳态或转移速率。

- 由同一份 4AKE 在 pH 7 条件下加氢，得到 3,341 个原子。使用 Amber ff14SB、OBC2 隐式水、无截断、含氢键长约束和 300 K LangevinMiddle，步长 2 fs，摩擦系数 1 ps⁻¹。硬件为 Apple M2 Pro，OpenMM 8.6.1 OpenCL 单精度。[体系记录](results/2026-12-30/AdK-006/setup.json)
- 直接法从共用最小化起点独立赋速三次，各跑 2 ps。生成组对三条入选路径的第 5、11、16 个增量恢复全原子坐标。各起点无引导最小化至多 250 次迭代。两个中间点各跑一次，末端跑两次，每次 0.5 ps。两法各 3,000 步，每 0.1 ps 采样。节点之间没有连续传播。
- [验收程序](evaluate.py)检查末三帧核心偏差、链间距、近碰及能量，核对最小化后与末帧手性。中间点到两次末端的平均进度均不得回退超过 0.10。[路径判定](results/2026-12-30/Analysis/paths.csv)要求顺序、结构及两次闭合全部通过。

<a id="cost"></a>
## 时间主要花在哪里

[进程时钟](results/2026-12-30/AdK-006/wall.json)、[直接法记录](results/2026-12-30/AdK-006/direct.json)、[生成法记录](results/2026-12-30/AdK-006/jump.json)和[验收时钟](results/2026-12-30/Analysis/decision.json)按秒列示。前四行中，生成、最小化及传播是独立进程小计的组成部分。

| 项目 | 直接 | 生成 |
|---|---:|---:|
| 共同准备，每法全额计入 | 7.181 | 7.181 |
| 生成、筛选与原子恢复 | <0.001 | 1.113 |
| 最小化 | 5.465 | 45.124 |
| 传播与记录 | 9.450 | 8.943 |
| 独立进程小计，含导入、建模和退出 | 15.983 | 55.724 |
| 读取、复算和验收 | 0.169 | 1.169 |
| **总计** | **23.332** | **64.074** |

生成法需要最小化九个起点，直接法只需一个。这解释了大部分用时差。单次总时长之比为 0.364，仅描述实际费用。两法均无命中，没有百倍结论。

首次预检从 PDB 重建体系后，系统指纹与准备阶段不同，校验在传播前中止。保留[失败预检及旧程序](results/2026-12-30/preflight-topology/)。正式运行改为保存准备阶段的 OpenMM 系统 XML，两个进程均从同一 XML 恢复并核对指纹。预检、开发试跑及公开坐标获取不在表内，未核实这些额外时间。

<a id="replay"></a>
## 如何复算与另行实测

从仓库根目录执行。请检出实际数据数组，包括 Git LFS 对象。离线测试只需 Python 和 NumPy，保留断言。以下命令用原计时复算到临时目录，不启动 GPU。

```sh
cpu="$PWD/.venv/bin/python"
md="$PWD/outputs/dynamic/c5/env/bin/python"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cd molecular_dynamics/database/frontier/b4_c1_c2/v6
"$cpu" -B test_adk.py
tmp="$(mktemp -d)"
"$cpu" -B evaluate.py --dest "$tmp/scores" --replay-times results/2026-12-30/Analysis
```

另做 GPU 实测需 OpenMM 8.6.1 和可用的 OpenCL 设备。接续同一工作目录，使用未创建的新目录，重新记录计时。

```sh
"$md" -B run.py --out results/new-run
"$md" -B evaluate.py --src results/new-run --dest results/new-analysis
```

<a id="sources"></a>
## 来源与原始文件

- RCSB PDB 的 [4AKE](https://www.rcsb.org/structure/4AKE) 与 [1AKE](https://www.rcsb.org/structure/1AKE)，本地使用 A 链蛋白坐标。[B3 既有条件说明](../../b3/v1/replication/README.md)未随本轮 main 分发，可访问[历史提交中的备用入口](https://github.com/Zerong-Sun/muscle/tree/f30e52c57de2d7e183c1aa388b97748c01fa4143/molecular_dynamics/database/frontier/b3/v1/replication)。
- [PROTOCOL.md](PROTOCOL.md) · [protocol.sha256](protocol.sha256) · [run.py](run.py) · [test_adk.py](test_adk.py) · [原始轨迹](results/2026-12-30/AdK-006/) · [分析表](results/2026-12-30/Analysis/)
