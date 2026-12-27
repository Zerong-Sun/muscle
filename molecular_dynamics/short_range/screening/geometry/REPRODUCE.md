# 复现 OpenMM 几何预裁剪、SIMD 压缩与纳秒级对照

本目录依赖[上轮保序版](../ordered/README.md)的固定源码、输入与已归档基线。所有动态库只在临时构建目录加载。复核旧数据只需 Python 和 NumPy。

[离线验算](#check) · [重新执行](#run) · [程序和原件](#files) · [返回结论](README.md)

<a id="check"></a>
## 怎样离线复算

在 molecular_dynamics 目录中运行下列命令。使用[固定依赖版本](../../../requirements.txt)，保留上轮的 [1 ns 基线](../ordered/results/v1/ns_ordered_101.csv) 和 [100 帧基线](../ordered/results/v1/order_ordered.csv)。

```sh
python3 short_range/screening/geometry/src/check.py
python3 short_range/screening/ordered/src/check.py
python3 tests/check.py
```

[check.py](src/check.py) 在临时目录重建统计表和图，核对能量记录、状态散列、各轮出场位置、组序列和插桩计数。归档保留能量与状态散列，不包含可用于训练的全原子坐标轨迹。校验脚本对任何散列差异报错，需检查原始记录后再解释差异。

<a id="run"></a>
## 怎样从头构建和运行

原环境为 Apple M2 Pro、macOS ARM64、Apple Clang、Python 3.13、OpenMM 8.6.1 及 GROMACS 2025.1 的 Amber99SB 力场目录。需要命令行开发工具和网络。仍在 molecular_dynamics 下执行。

```sh
envdir=$(mktemp -d)
python3 -m venv "$envdir/env"
. "$envdir/env/bin/activate"
python3 -m pip install -r requirements.txt
export GMX_INC=/opt/homebrew/share/gromacs/top
sh short_range/screening/geometry/src/reproduce.sh
```

[总脚本](src/reproduce.sh) 校验[原始输入](../../../data/v1/SHA256SUMS)，构建基线和变体，在新建临时工作区的 results 输出数据。完整执行需要两条 500,000 步模拟，两进程各四线程。正式性能对照均单进程依次执行。跨硬件或不同编译器不保证逐位相同。若要更换平台，需要重新生成一致环境下的基线及对应向量实现。

实测复用上轮私有构建树、快照和已完成的 1 ns 基线。新方案的计时、顺序审计、插桩和长测均实际执行。插桩任务与部分长测同时运行，只使用插桩的工作量计数。又从干净的保序版构建树重建全部变体，前 1,000 步的记录逐字节相同。整套脚本支持从空目录重建，未将全部长测再跑一次。不要将这些测试插件安装为通用 OpenMM 插件。

<a id="files"></a>
## 文件如何对应实验

| 环节 | 源码与原件 |
|---|---|
| 构建 | [上游固定提交](../../src/build_plugins.sh)、[保序基线构建](../ordered/src/build.sh)、[本轮插件](src/build.sh)、[单独编译变体](src/variants.sh)。[geometry.py](src/geometry.py) 插入距离码与位移统计，[reuse.py](src/reuse.py) 改用已有几何下界，[kernel.py](src/kernel.py) 生成压紧内核 |
| 运行 | [统一 OpenMM 入口](../ordered/src/md.py) 设定力场、步长、PME、约束和采样。每个插件独立启动进程。verify_版本.csv 为 1,000 步初核，verify_trace_版本.csv 验证插桩前后的一致性 |
| 掩码测试 | [mask_test.py](src/mask_test.py) 从实际生成的 C++ 头文件提取 NEON 片段并编译测试，检查所有 16 个掩码、0–64 长度、阈值两侧、末尾不足四项及输出边界哨兵。见 [masks.csv](results/v1/masks.csv) |
| 顺序审计 | [构建](src/audit.sh)、[插桩](src/audit_build.py)、[单线程回放](src/audit.py)。order_版本.csv 的前八列与[上轮原件](../ordered/results/v1/order_ordered.csv)比较。后续列记录实际计算距离的组数、扫描数、缓存容量、重建组数和向量掩码频次。最后四帧专门测试周期平移，不参与平均 |
| 真实工作量 | [基线计数](src/trace_base.sh)、[四线程插桩](src/trace.py)、[运行命令](src/trace.sh)。trace_版本.csv 每行是一次直接力调用。外表、通过组数和有效通道逐行核对。基线没有新增的缓存状态，重建组数字段未计，汇总中留空 |
| 计时 | [1 ps 计时](src/bench.py)的 [bench.csv](results/v1/bench.csv) 按版本和轮次对应 time_版本_轮次.csv。[5 ps 复测](src/confirm.py)的 [confirm.csv](results/v1/confirm.csv) 对应 longer_版本_轮次.csv。wall_s 包括启动和退出，loop_s 包括积分及定期能量查询。RSS 与 footprint 原始单位为字节，来自 macOS 的 /usr/bin/time -l |
| 长轨迹 | [运行脚本](src/long.sh)。ns_版本_101.csv 每 0.5 ps 记录位置、速度、力与双精度势能和动能组合的 SHA-256，前三项是 OpenMM 返回的 NumPy 数组字节。能量单位 kJ/mol。并发任务的 [simd.log](results/v1/simd.log) 和 [scratch.log](results/v1/scratch.log) 只用于留档 |
| 归档与统计 | [收集记录](src/collect.py)、[重算指标](src/report.py)、[绘图](src/plot.py)、[全部 v1 数据](results/v1/)。paired 表的正值表示节省，负值表示增加。每轮单独计算比例，再取中位数和四分位数 |
