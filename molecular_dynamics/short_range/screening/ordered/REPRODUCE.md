# 如何重现 OpenMM 保序裁剪与 1 ns 轨迹核验

本目录只保存针对固定测试体系的补丁、运行脚本和数据。所有构建在临时目录中完成。已安装的 OpenMM、分子动力学原始输入和 Rosetta 均保持原状。

[离线复核](#verify) · [重新执行](#run) · [文件说明](#map) · [返回研究报告](README.md)

<a id="verify"></a>
## 怎样从已有记录复算结论

在 molecular_dynamics 目录使用 [requirements.txt](../../../requirements.txt) 中的 NumPy 运行以下命令。

```sh
python3 short_range/screening/ordered/src/check.py
python3 tests/check.py
```

[check.py](src/check.py) 会在临时目录核对两条 1 ns 记录的全部采样点、额外四组逐步验证、100 帧顺序审计和 50 个进程计时，并重新生成四张统计表和图。若两个版本存在差异，脚本会直接报告校验失败，不会绘制重叠曲线。归档保存校验值与能量，未保存完整原子轨迹，不能从校验值反推出训练所需坐标。

<a id="run"></a>
## 怎样重新构建并运行

测试使用 Apple M2 Pro、macOS ARM64、Apple Clang、Python 3.13、OpenMM 8.6.1 与 GROMACS 2025.1 的 Amber99SB 力场目录。构建脚本依赖命令行开发工具，下载固定版本的 OpenMM 需要网络。仍从 molecular_dynamics 目录运行。

```sh
envdir=$(mktemp -d)
python3 -m venv "$envdir/env"
. "$envdir/env/bin/activate"
python3 -m pip install -r requirements.txt
export GMX_INC=/opt/homebrew/share/gromacs/top
sh short_range/screening/ordered/src/reproduce.sh
```

[总脚本](src/reproduce.sh) 创建临时工作区，核对[输入校验清单](../../../data/v1/SHA256SUMS)，生成五个独立插件，最后打印新结果目录。性能测试每次只启动一个进程。实测的两条长轨迹并发运行，独立计时时暂停后恢复。复现脚本默认串行运行长轨迹，耗时较长。应比较同次运行的配对差异，不要求不同机器的状态散列相同。

本机复用了前一轮同一提交的 indexed 构建树与 shells 动态库，先后执行各组成步骤。另从未修改的 indexed 副本重建了新插件，生成的内核源码和 500 步复测校验值均相同。总脚本从空目录重建，未将两条完整轨迹再运行一遍。CPU 插件只供这一固定正交盒、四路 NEON、单一常规非键力、1 nm 截断的 PME 体系使用。打包版禁止其他力通过旧接口读取紧凑邻居表。请勿安装为全局插件。

<a id="map"></a>
## 怎样追溯源码和数据

| 实验 | 入口与原件 |
|---|---|
| 准备 | [上游源码与直接索引版构建](../../src/build_plugins.sh)、[上一轮双层表](../src/patch.py)、[上一轮分桶](../src/shells.py) |
| 新内核 | [编译顺序](src/build.sh)、[编译和链接](src/link.sh)、[固定线程分工](src/fixed.py)、[邻居表打包和稳定压紧](src/ordered.py) |
| 逐组审计 | [插桩](src/instrument.py)、[独立构建](src/audit.sh)、[连续帧及平移帧](src/audit.py)。order 文件记录组序列、直接力和直接能量的 SHA-256 值，capacity_bytes 只计算持久向量元素容量 |
| 进程计时 | [轮换顺序](src/bench.py)、[原始进程表](results/v1/bench.csv)。time_版本_轮次.csv 为初始、250 和 500 步的能量。wall_s 从启动子进程到退出，loop_s 包括积分与两次能量查询。峰值 RSS 和内存占用指标 footprint 均来自 macOS 的 /usr/bin/time -l，单位为字节 |
| 动力学 | [积分与状态记录](src/md.py)、[短时逐步核验](src/verify_short.sh)。ns 文件为种子 101 的每 250 步采样，verify 文件按种子和线程数区分。x、v、f 使用 OpenMM 返回的 NumPy 数组原始字节，ek 同时记录两个双精度能量值的散列。能量列以 kJ/mol 为单位 |
| 汇总 | [归档](src/collect.py)、[计算](src/report.py)、[作图](src/plot.py) 和 [结果目录](results/v1/)。百分比以每轮同一指标的相对节省量取中位数，负数代表增加。长程进程的 real_s 仅留作运行记录 |
