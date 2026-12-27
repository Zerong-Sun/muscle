# 如何复核 OpenMM 保序算术优化的耗时和轨迹

先用离线脚本从归档复算，再按需重建 CPU 插件。所有构建都在临时目录中进行。脚本依赖[上一轮保序实现](../ordered/src/ordered.py)和[上次 1 ns 记录](../ordered/results/v1/ns_ordered_101.csv)，不更换已安装的插件。

[离线复核](#verify) · [构建运行](#run) · [实验文件](#files) · [返回报告](README.md)

<a id="verify"></a>
## 离线复核要检查哪些结果

在 molecular_dynamics 目录使用 [requirements.txt](../../../requirements.txt) 指定的 NumPy。

```sh
python3 short_range/screening/arithmetic/src/check.py
python3 tests/check.py
```

[check.py](src/check.py) 在临时目录重算十张表和两张图，逐字节比较。它还检查输入版本、线程数、轨迹间隔、118 次进程的能量、1,100 条同帧测试记录、1 ns 文件与保序基线的一致性。第二条命令核实原始体系校验值和项目内部链接。归档保留原始能量与状态摘要值，没有保存全部坐标、速度和力数组，不能用摘要还原轨迹。

<a id="run"></a>
## 如何从空目录重新构建及运行

实测环境为 Apple M2 Pro、macOS 26.5.2 ARM64、Apple Clang 17.0.0、Python 3.13.5、OpenMM 8.6.1 和 GROMACS 2025.1 Amber99SB 力场目录。需要命令行开发工具和网络。在 molecular_dynamics 目录运行以下命令。

```sh
envdir=$(mktemp -d)
python3 -m venv "$envdir/env"
. "$envdir/env/bin/activate"
python3 -m pip install -r requirements.txt
export GMX_INC=/opt/homebrew/share/gromacs/top
sh short_range/screening/arithmetic/src/reproduce.sh
```

[reproduce.sh](src/reproduce.sh) 从[输入清单](../../../data/v1/SHA256SUMS)开始，在临时目录下载指定提交的 OpenMM 源码，创建保序基线和十个变体，再执行构象测试、长跑和计时。组合版与单轮牛顿版各跑 1 ns，另有单轮版 50 ps 和三条 10 ps 密集采样。新结果目录随运行日志打印。长跑和批量计时应接电执行，计时期间避免其他计算负载。

本轮复用同一提交的保序构建树副本，逐项执行脚本。另用同一源码压缩包从空目录重建，逐字节比较了生成的内核头文件、汇编摘录、每版 1,000 步核验、通道计数和 100 帧审计文件，结果均一致。见[重建校验清单](results/v1/rebuild.csv)。这项额外构建未再次运行长轨迹和整套计时。实测两条长轨迹有部分时间并发，总脚本顺次执行。独立进程计时全部串行。归档校验会严格要求和本机既有基线逐位一致，若换处理器、编译器或库后失败，应先重测当地保序基线，逐项核对差异。汇编提取依赖当前编译器的标签和寄存器寻址方式，换版本后应重新审阅。

插件仅限本实验的四路 NEON、正交定容盒、常规非键力和 1 nm PME 截断。组合版拒绝启用 LJ 开关函数和 LJ-PME。脚本不会把插件安装到系统。每个进程检查实际加载路径。

<a id="files"></a>
## 每项结论从哪些文件复算

| 实验 | 源码和记录 |
|---|---|
| 输入与构建 | [build_plugins.sh](../../src/build_plugins.sh)、[保序构建](../ordered/src/build.sh)、[kernel.py](src/kernel.py)、[build.sh](src/build.sh)、[链接](../ordered/src/link.sh) |
| 固定构象 | [prepare.py](../../src/prepare.py) 读取 [warm.gro](../../../data/v1/warm.gro) 和 [topol.top](../../../data/v1/topol.top)。[stage.sh](src/stage.sh) 从 [kernel.cpp](../../src/kernel.cpp) 生成独立可执行程序，按 [stage.py](src/stage.py) 的位置截断或删项。[stage_blocks.csv](results/v1/stage_blocks.csv) 和 [stage_accuracy.csv](results/v1/stage_accuracy.csv) 来自单线程，计时用四线程 |
| 通道审计 | [lane.py](src/lane.py) 生成独立的单线程程序，不进入计时。输出 [lookup.csv](results/v1/lookup.csv)、[lane_errors.csv](results/v1/lane_errors.csv) 和 [lj_transitions.csv](results/v1/lj_transitions.csv)。[asm.sh](src/asm.sh) 与 [isa.py](src/isa.py) 按插件编译参数生成并核查 [isa.csv](results/v1/isa.csv) |
| 倒距离单独重放 | [inverse.py](src/inverse.py) 抽取四路距离平方向量，执行 [inverse.sh](src/inverse.sh)。[inverse_times.csv](results/v1/inverse_times.csv) 每轮随机排列四种截断版本，各预热一次后取连续 12 遍均值，预热轮不计，单线程执行 |
| 分段与完整直接力 | [stage_times.csv](results/v1/stage_times.csv) 每项计 12 次调用的均值。[direct.py](src/direct.py) 在同一进程实例化各版本未插桩的向量内核，[direct_times.csv](results/v1/direct_times.csv) 每项计 24 次调用的均值。[direct_accuracy.csv](results/v1/direct_accuracy.csv) 校验初始快照力。两组试验各预热一轮，另在每个批次前清零力并预热一次，批内重复累加。邻居表构建、清零和校验不计时 |
| 完整模拟 | [bench.py](src/bench.py) 依次启动独立进程，调用 [md.py](../ordered/src/md.py)。[bench.csv](results/v1/bench.csv) 每版轮换十个位置，[confirm.csv](results/v1/confirm.csv) 覆盖三版全部排列。进程耗时由父进程测量，积分时间含定期能量查询，初始状态查询在积分计时前。内存、进程指令数和周期取自 macOS 的 /usr/bin/time -l。每次运行的能量文件按测试名、版本、轮次命名 |
| 同帧与长跑 | [audit.py](src/audit.py) 生成 96 帧和 4 个平移构象，固定坐标分别比较直接空间力和势能。[long.sh](src/long.sh) 运行长轨迹。ns 和 verify 文件每 250 步记录 x、v、f 数组及势能和动能二元组 ek 的 SHA-256 摘要。能量列单位为 kJ/mol。长跑日志只用于核对完成情况 |
| 短时轨迹分离 | [separation.py](src/separation.py) 复用相同初始化，重新计算三条 10 ps 轨迹。在 30 个时刻采集状态，计算相对保序版的最小镜像位移、速度、力和能量差。与长轨迹重合的 21 个时刻额外核对摘要 |
| 汇总与绘图 | [collect.py](src/collect.py) 只写入空目录。[report.py](src/report.py) 取同轮差值或比值的中位数和四分位数。[plot.py](src/plot.py) 生成 [performance.svg](results/v1/performance.svg) 和 [stability.svg](results/v1/stability.svg)。[原始文件与统计表](results/v1/) |
