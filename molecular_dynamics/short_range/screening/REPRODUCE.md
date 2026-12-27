# 如何复查筛选实验与重新构建插件

项目依赖上一级短程非键研究和分子动力学主项目的固定输入。所有新增代码在 OpenMM CPU 插件的临时副本中构建。脚本不修改已安装的 OpenMM 或 Rosetta。

[离线验算](#offline) · [重新执行](#run) · [各程序的作用](#map) · [返回结论](README.md)

<a id="offline"></a>
## 如何只用现有归档复算

在 molecular_dynamics 目录、使用 [requirements.txt](../../requirements.txt) 中的 NumPy 版本执行下列命令。

```sh
python3 short_range/screening/src/check.py
python3 short_range/src/verify.py
python3 tests/check.py
```

[check.py](src/check.py) 核对 41 个计时进程、6 条稳定性轨迹、6 个版本各 100 帧的对照和 7 份重建表格。原始 CSV 保持不变。

<a id="run"></a>
## 如何从源码重新执行整套实验

环境为 Apple M2 Pro、macOS 26.5.2、Apple Clang 17、Python 3.13.5、OpenMM 8.6.1、NumPy 2.5.5。使用 GROMACS 2025.1 配套的 Amber99SB 力场目录。需要 macOS ARM64、命令行编译工具、可访问 GitHub 的网络和约 2 GiB 临时空间。运行位置为 molecular_dynamics。

```sh
envdir=$(mktemp -d)
python3 -m venv "$envdir/env"
. "$envdir/env/bin/activate"
python3 -m pip install -r requirements.txt
export GMX_INC=/opt/homebrew/share/gromacs/top
sh short_range/screening/src/reproduce.sh
```

[总脚本](src/reproduce.sh) 在新建的临时目录生成 results。输出可用于复核，时间与能量不保证逐位重现。实测时复用了上一轮同一提交的插件构建树。完整脚本从头生成该树，再顺序运行各实验。稳定性测试的部分进程曾并发或暂停，拓扑和模拟时间步未改变，所以只保留这些任务的能量序列。性能表使用单独的串行短测进程。脚本各组成环节已分别运行，未将整套长任务从头重复第二遍。

实验仅验证这份 8,867 原子输入的固定正交盒、一个主要非键力对象、PME、1 nm 截断、四路 NEON 和固定拓扑。本实现没有为盒形变化或多个共享邻居表的力对象提供失效处理。逐对审计使用固定原子数的位图和单线程写入，禁止加载为通用插件。

<a id="map"></a>
## 结果如何对应到源代码

| 检查项 | 软件与原件 |
|---|---|
| 构建与实验条件 | 复用 [上轮构建脚本](../src/build_plugins.sh) 及 [输入清单](../../data/v1/SHA256SUMS)。[build.sh](src/build.sh) 应用 [patch.py](src/patch.py)，[build_shells.sh](src/build_shells.sh) 应用 [shells.py](src/shells.py)。各自再编译只用于计数的版本 |
| 掩码与跳转 | [probe.py](src/probe.py) 修改上轮临时头文件，原始结果见 [stages.csv](results/v1/stages.csv)。[replay.cpp](src/replay.cpp) 固定通过次数，分别测四种顺序，原始结果见 [replay.csv](results/v1/replay.csv) |
| 调用级裁剪统计 | [trace.csv](results/v1/trace.csv) 含 300 步积分和 7 次能量查询。outer_refresh、inner_refresh 标记重建调用。shells 的 stored_groups 是全部存储组数，visited 表示这一步实际访问的组数 |
| 真实进程 | [md.py](src/md.py) 查询含势能和动能的状态。[bench.py](src/bench.py) 每进程 500 步，[ablate.py](src/ablate.py) 每进程 250 步。short 和 part 前缀的文件保存各自的能量记录 |
| 集合级验证 | [audit_build.sh](src/audit_build.sh) 和 [audit.cpp](src/audit.cpp) 在单线程向量模板中记录每个通过通道的无序原子编号对。[audit.py](src/audit.py) 将前 96 个连续快照和 4 个平移快照逐帧比较。第 0、8、…、88、95、96、97、98、99 帧另调用 [truth.cpp](src/truth.cpp) 双精度全对枚举。位图、插件与临时源码不进归档 |
| 长时间误差 | 初始坐标均为 [warm.gro](../../data/v1/warm.gro)。短测读取其速度，长测重新生成配对初速度。基线原始记录为 [101](results/v1/long_indexed_101.csv)、[202](results/v1/long_indexed_202.csv)、[303](results/v1/long_indexed_303.csv)。分桶记录为 [101](results/v1/long_shells_101.csv)、[202](results/v1/long_shells_202.csv)、[303](results/v1/long_shells_303.csv) |
| 统计与图形 | [collect.py](src/collect.py) 提取 CSV。[report.py](src/report.py) 按轮配对计算百分数，以三对速度种子的斜率差做 t 区间，使用自由度 2 的临界值 4.30265。[plot.py](src/plot.py) 只对显示曲线做 1 ps 分组 |

[研究论文、上游源码和图表索引](README.md#sources)
