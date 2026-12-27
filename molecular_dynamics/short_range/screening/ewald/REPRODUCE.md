# 如何复测 OpenMM 无查表 Ewald 向量内核

本目录保存构建脚本、每个变体的向量函数、计时和精度记录。依赖[上一轮保序组合版](../arithmetic/README.md)和[固定调度的保序内核](../ordered/README.md)。所有构建在临时目录中进行，既有输入、历史结果与系统插件保持原状。

[离线复核](#check) · [重建运行](#run) · [文件说明](#files) · [返回报告](README.md)

<a id="check"></a>
## 如何从归档复算

在 molecular_dynamics 目录使用 [requirements.txt](../../../requirements.txt) 中的 NumPy。核验不需要启动 OpenMM。

```sh
python3 short_range/screening/ewald/src/check.py
python3 tests/check.py
```

[check.py](src/check.py) 新建临时目录重新拟合系数、生成向量函数和统计表，逐字节复核数据表与两张 SVG 图。它还校验 19 种配置、100 个共享构象、212 个独立进程、五条新轨迹与既有基线的采样，并检查组合版和查表拆循环版的一致性。第二条命令核对项目输入与 Markdown 目录、链接。

精确重算要求与归档相同的线性代数库和数学函数实现。尤其是有理式的最小二乘拟合，跨平台重算可能有末位差异。每个向量函数都以十六进制浮点常量归档，可以直接检查 [joint_math.h](results/v1/joint_math.h) 和 [tight_math.h](results/v1/tight_math.h)。

<a id="run"></a>
## 怎样重新构建并跑全套实验

实验使用 Apple M2 Pro、macOS 26.5.2 ARM64、Apple Clang 17、Python 3.13.5、OpenMM 8.6.1、NumPy 2.5.5 与 GROMACS 2025.1 的 Amber99SB 拓扑文件。需要网络下载固定版本的 OpenMM 源码，命令行开发工具需可用。在 molecular_dynamics 目录运行。

```sh
envdir=$(mktemp -d)
python3 -m venv "$envdir/env"
. "$envdir/env/bin/activate"
python3 -m pip install -r requirements.txt
export GMX_INC=/opt/homebrew/share/gromacs/top
sh short_range/screening/ewald/src/reproduce.sh
```

[reproduce.sh](src/reproduce.sh) 核对 [SHA256SUMS](../../../data/v1/SHA256SUMS)，从上游重建旧组合版和新插件，打印工作区与结果路径。脚本在新目录运行，并依赖上一轮基线同一台设备上的确定性记录。更换 CPU、编译器、向量宽度或依赖库后，应另建本机保序基线，再解释逐位校验失败。汇编识别规则也依赖当前编译器的标签和指令格式。

本次实测复用上一轮同一提交的私有构建树副本，重新编译并链接组合版和各变体。新旧组合版 1,000 步验证文件逐字节相同。随后用相同提交的源码压缩包从空目录重新构建，复核了 83 个文件的字节摘要，包括系数、向量函数、汇编摘录、逐对精度、1,000 步核验和同坐标测试，均与首次构建一致。[重新构建校验清单](results/v1/rebuild.csv)

各步骤分别执行，第一批三条长轨迹、第二批两条长轨迹分别有部分时间并发运行。总脚本从空目录开始，默认顺序执行长轨迹，未再次整套重复。所有正式计时均串行进行，与长跑错开，计时时应接电并避免其他计算负载。

新内核针对固定 β 和截断拟合，保留普通四路 NEON、正交周期盒、固定 PME、单一常规非键力、无 LJ 切换函数、无 LJ-PME 的限制。每个进程断言实际加载私有 CPU 插件。这些实验插件仅在独立目录中运行，不安装为全局插件。

<a id="files"></a>
## 源文件和数据如何对应

| 用途 | 代码和归档 |
|---|---|
| 保序组合版 | [build_plugins.sh](../../src/build_plugins.sh)、[上一轮构建](../ordered/src/build.sh)、[组合版 kernel.py](../arithmetic/src/kernel.py)、[固定调度](../ordered/src/fixed.py)、[链接](../ordered/src/link.sh)。原始坐标为 [warm.gro](../../../data/v1/warm.gro)，体系为 [topol.top](../../../data/v1/topol.top) |
| 数学近似 | [fit.py](src/fit.py) 生成各变体，[tuning.py](src/tuning.py) 实现系数打包，[rational.py](src/rational.py) 拟合有理式。[coefficients.csv](results/v1/coefficients.csv) 按次数升序列出转成单精度后的系数。S 和 U 分别对应力与势能，平方版记录开方后函数的多项式，p 和 q 表示有理式分子和分母 |
| 代码生成和汇编核验 | [build.sh](src/build.sh) 编译各插件。[asm.sh](src/asm.sh) 以相同优化参数生成汇编，[isa.py](src/isa.py) 提取仅求力时的热循环。[isa.csv](results/v1/isa.csv) 分三类周期路径，[traffic.csv](results/v1/traffic.csv) 使用 [stage_blocks.csv](../arithmetic/results/v1/stage_blocks.csv) 的快照组数加权。loop 文件保存最常见的第 2 类路径 |
| 完整直接力与单段重放 | [direct.sh](src/direct.sh) 复用 [prepare.py](../../src/prepare.py) 和 [stage.py](../arithmetic/src/stage.py)。[direct.py](src/direct.py) 生成四线程同进程测试，[replay.py](src/replay.py) 和 [replay.sh](src/replay.sh) 生成只读距离与距离平方的单线程测试。两者均丢弃预热轮，31 轮随机轮换，每项先预热一次再分别计 24 和 8 次均值。[direct_times.csv](results/v1/direct_times.csv) · [replay_times.csv](results/v1/replay_times.csv) |
| 精度 | [accuracy.py](src/accuracy.py) 和 [accuracy.sh](src/accuracy.sh) 在真实向量函数中测试固定构象和均匀网格，输出 [accuracy.csv](results/v1/accuracy.csv)。[consistency.py](src/consistency.py) 对连续近似求导，输出 [consistency.csv](results/v1/consistency.csv)。两类误差范围不同 |
| 同坐标比较 | [reference.py](src/reference.py) 生成高精度因子对照。[audit.py](src/audit.py) 用相同坐标分别运行 19 种配置和对照。audit_版本.csv 记录每帧差异与摘要，[audit.csv](results/v1/audit.csv) 汇总最大误差、均方根和偏差 |
| 完整进程 | [bench.py](src/bench.py) 调用 [md.py](../ordered/src/md.py)，记录 [bench.csv](results/v1/bench.csv) 与 [confirm.csv](results/v1/confirm.csv)。进程耗时包括启动到退出，积分耗时含每 250 步查询能量。峰值常驻内存 RSS 和 footprint、指令及周期来自 macOS 的 /usr/bin/time -l。各进程能量表以测试名、变体和轮次命名，逐点比较自身的验证记录 |
| 稳定性 | [separation.py](src/separation.py) 加密采样前 2 ps。[long.sh](../arithmetic/src/long.sh) 和 [md.py](../ordered/src/md.py) 运行 1 ns。每 250 步记录位置、速度、力和两种能量的字节摘要与能量数值。归档不含全部坐标数组，不能从摘要还原轨迹。[原始基线](../arithmetic/results/v1/ns_combo_101.csv) · [dual](results/v1/ns_dual_101.csv) · [compact](results/v1/ns_compact_101.csv) · [joint](results/v1/ns_joint_101.csv) |
| 有理式追加验证 | [hybrid.py](src/hybrid.py) 复用两种已核验函数。[extra.sh](src/extra.sh) 生成和测试混合版，[compare.py](src/compare.py) 比较同帧摘要。[extra_bench.py](src/extra_bench.py) 记录 [follow.csv](results/v1/follow.csv)，独立直接力对照见 [follow_direct_times.csv](results/v1/follow_direct_times.csv)。[ratio 长轨迹](results/v1/ns_ratio_101.csv) · [hybrid 长轨迹](results/v1/ns_hybrid_101.csv) |
| 汇总与展示 | [collect.py](src/collect.py) 只写空目录。[report.py](src/report.py) 计算同轮配对、误差和漂移。[plot.py](src/plot.py) 生成 [tradeoffs.svg](results/v1/tradeoffs.svg) 与 [stability.svg](results/v1/stability.svg)。[全部记录](results/v1/) |
