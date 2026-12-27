# 如何复查短程内核数据与重跑两套引擎

本目录只保存测量程序、去标识化计数和汇总结果。依赖、拓扑及坐标复用分子动力学主项目的 v1 版本。插件在临时目录构建，测试进程通过 OPENMM_PLUGIN_DIR 指向对应版本。

[离线核验](#check) · [完整复现](#rerun) · [原件和边界](#inputs) · [返回报告](README.md)

<a id="check"></a>
## 如何离线复算

在 molecular_dynamics 目录，用装有 NumPy 的 Python 运行下列命令。

```sh
python3 short_range/src/verify.py
python3 tests/check.py
```

[verify.py](src/verify.py) 在临时副本中从原始 CSV 重建分位数、分段差值、访存表与采样占比，检查轮数、插件对照的能量文件和力误差。主项目脚本另检查输入哈希和所有本地链接。

<a id="rerun"></a>
## 如何在相同硬件环境下复现

2026-12-27 本机为 Apple M2 Pro、macOS 26.5.2、Python 3.13.5、Apple Clang 17、Homebrew GROMACS 2025.1、OpenMM 8.6.1。GROMACS 为 1 个 MPI 秩、2 个 OpenMP 线程。OpenMM CPU 设置 Threads=2，系统可另开 PME 和运行时线程。未锁频、未固定核心。各轮重复测性能，使用同一初态。

需要相同的 macOS ARM64 工具链、gmx、Amber99SB 力场和进程采样权限。首次构建需要访问 GitHub 的 OpenMM 固定版本源码。以下命令以 molecular_dynamics 为工作目录。

```sh
envdir=$(mktemp -d)
python3 -m venv "$envdir/env"
. "$envdir/env/bin/activate"
python3 -m pip install -r requirements.txt
export GMX_INC=/opt/homebrew/share/gromacs/top
sh short_range/src/reproduce.sh
```

[reproduce.sh](src/reproduce.sh) 输出临时目录，全部数据保存到其 results 子目录。结果归档前需确认环境和实际命中的内核，避免覆盖 results/v1。若硬件不同，计时和样本总数会变化。

- [gmx.py](src/gmx.py) 随机交替官方纯水微基准与蛋白生产段各自的配置，记录实际命中的解析、查表、纯 C 路径。独立采样只在另一次 1,500 步的模拟上运行。[gmx_sample.py](src/gmx_sample.py) 用父帧减直接子帧得到互斥计数。报告中的样本比例仅指两个线程合计。
- [prepare.py](src/prepare.py) 从相同的 GRO 与拓扑导出 XYZ、q、σ、ε 和例外索引。脚本验证安装包 SIMD 头文件的 SHA-256，只在临时目录生成代码。[kernel.cpp](src/kernel.cpp) 调用原 CPU 插件的构表、线程调度和排除对修正。临时模板用空汇编约束保留阶段输出，计数插桩独立运行。每组测量前清空力缓冲并预热，计时只含连续 8 次向力缓冲累加的直接力调用。
- [extra.py](src/extra.py) 在另一份临时模板上测窄表读取与取消空组跳过。若要复核读取宽度，可在临时 base 目录运行 `otool -tvV probe | c++filt`，检查 StageKernel 的 7 号版本中 Ewald 表附近的四条向量加载。逻辑字节模型只描述指定数组。
- [build_plugins.sh](src/build_plugins.sh) 使用同一提交的 CPU 和 Hilbert 源码、相同的 OpenMM 核心库与 PME 插件。两版均用相同优化参数编译。稠密列表仍走原迭代器。本轮只验证常规稀疏列表。
- [compare.py](src/compare.py) 使用主项目的 [openmm_run.py](../src/openmm_run.py) 运行每段 1 ps、每 0.1 ps 查询能量的进程。计时包括插件加载、建系、积分、记录能量和退出。进程间不写坐标轨迹。[validate.py](src/validate.py) 单独用同一组坐标测直接空间组的能量和力。力单位为 kJ·mol⁻¹·nm⁻¹，能量单位为 kJ/mol。

<a id="inputs"></a>
## 原始输入与来源

[输入清单](../data/v1/SHA256SUMS) · [依赖版本](../requirements.txt) · [直接力计数](results/v1/blocks.csv) · [插件进程计时](results/v1/ab/runs.csv) · [GROMACS 计时](results/v1/md.csv) · [参考论文与源代码](README.md#sources)
