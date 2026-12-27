# 在 Apple M2 Pro 上复核 OpenMM GPU 优化实验

报告只使用原始 OpenMM OpenCL 作为性能基线。可先离线复算数据，再在同一硬件上从固定源码构建独立的插件。计算在临时目录执行，不修改系统插件、CPU 实验和已归档的结果。

[离线核验](#offline) · [重新运行](#rerun) · [实现与原件](#files) · [返回结论](README.md)

<a id="offline"></a>
## 如何复算已归档的测量结果

在 molecular_dynamics 目录，用 [requirements.txt](../requirements.txt) 给出的 NumPy 版本运行。核验脚本不加载 OpenMM 或 GPU。

```sh
python3 gpu/src/check.py
python3 tests/check.py
```

[check.py](src/check.py) 核对 164 次独立计时与归档日志、设备事件的时基、坐标摘要和列表覆盖。在临时副本中重新生成统计表及 SVG，逐字节比较。不同 NumPy 或线性代数库的回归、奇异值分解结果末位可能不同。

<a id="rerun"></a>
## 如何重新编译并运行真实模拟

实测 macOS 26.5.2、Apple Clang 17、Python 3.13.5、OpenMM 8.6.1、NumPy 2.5.5。[记录设备和驱动](results/v1/host.txt)。还使用 Homebrew GROMACS 2025.1 中的 amber99sb.ff 文件。`GMX_INC` 指向含该目录的路径。请使用与上游提交一致的 OpenMM 安装包。

```sh
export GMX_INC=/opt/homebrew/share/gromacs/top
sh gpu/src/reproduce.sh
```

[reproduce.sh](src/reproduce.sh) 打印新的临时目录。默认下载[固定提交源码包](https://codeload.github.com/openmm/openmm/tar.gz/b399af4725573963b46d6c1083fdcf7a37615857)。已有源码包可将其绝对路径作为第一个参数。校验包与[输入校验表](../data/v1/SHA256SUMS)后，先完整构建，再执行全部实验，包括六条 1 ns 和九条 50 ps 轨迹。为便于复现，脚本默认串行。归档实验中的部分长轨迹并发运行，未将它们的耗时纳入性能比较。

若只需日常开发验证，可在 molecular_dynamics 目录单独跑下面的短测试。

```sh
export GMX_INC=/opt/homebrew/share/gromacs/top
src="$PWD/gpu/src"
work=$(mktemp -d)
cd "$work"
sh "$src/prepare.sh"
python3 "$src/bench.py" smoke 1000 2 stock rebuild wg128-narrow-dual-wide wg128-narrow-dual-wide-center
python3 "$src/verify_tiles.py"
```

这是针对单精度、正交盒、1 nm 截断、固定 PME 参数、8,867 原子和本机 32 线程执行宽度的原型。16 位列表含填充哨兵，推广前要核对所有生产和消费该列表的内核、编号范围、分区方式和容量扩展。调整 Ewald 参数或截断半径时需重新拟合和审计。不要将该实验插件安装成通用 OpenMM 默认平台。

<a id="files"></a>
## 代码和测量原件如何对应

- [prepare.sh](src/prepare.sh)、[build.sh](src/build.sh)、[generate.py](src/generate.py) 从固定上游生成实验源文件。生成器读取本地[系数](src/coefficients.json)，数值来自上一轮 [dual_math.h](../short_range/screening/ewald/results/v1/dual_math.h) 和 [hybrid_math.h](../short_range/screening/ewald/results/v1/hybrid_math.h)。编译产物仅在临时目录。OpenMM 的代码许可见[原仓库](https://github.com/openmm/openmm/tree/b399af4725573963b46d6c1083fdcf7a37615857)。
- [run.py](src/run.py) 读取 [warm.gro](../data/v1/warm.gro) 与 [topol.top](../data/v1/topol.top)。[bench.py](src/bench.py) 为每个进程独立选插件及开关。stock 用原安装包，rebuild 用同源重编版且关闭全部优化。进程计时使用父进程单调时钟，RSS 使用 macOS /usr/bin/time -l。每阶段的预热和正式日志保存在 [screen.txt.gz](results/v1/screen.txt.gz)、[combine.txt.gz](results/v1/combine.txt.gz)、[confirm.txt.gz](results/v1/confirm.txt.gz) 与 [follow.txt.gz](results/v1/follow.txt.gz)。
- [events.h](src/events.h) 经 [probe.sh](src/probe.sh) 只编入事件诊断插件，记录 OpenCL 事件和工作组大小。[profile.py](src/profile.py) 从首次质心计算开始计数，舍弃初始化。事件诊断与重建标志读回分开测。原算法[命令记录](results/v1/events_rebuild.log.gz)和[重建标志](results/v1/flags_rebuild.log.gz)按同一规则命名。E 行给出内核、起止计数、全局与局部工作项、状态和队列。B 行给出数组分配、上传与下载。T 行记录块数、容量、排除块和距上次重排步数。R 行记录重建标志。
- [list.sh](src/list.sh)、[check_list.inc](src/check_list.inc) 和 [verify_tiles.py](src/verify_tiles.py) 构建单独的检查插件与[覆盖表](results/v1/tiles.csv)。[audit.py](src/audit.py) 将原版种子 101 的 21 帧交给 Reference 和各 OpenCL 版本，[逐帧结果](results/v1/audit.csv)中 dE 为带符号差。
- [matched.py](src/matched.py) 以[统一初态](results/v1/shared.npz)另跑三条 50 ps 对照。[short_drift.py](src/short_drift.py) 保存[短程数值对照](results/v1/sensitivity.csv)。[system.py](src/system.py) 导出[约束目标](results/v1/constraints.csv)。[follow.sh](src/follow.sh) 在长轨迹结束后做独立复测。[report.py](src/report.py)、[geometry.py](src/geometry.py) 和 [plot.py](src/plot.py) 分别计算配对收益和漂移、几何误差、生成图表。[summary.py](src/summary.py) 汇总同种子状态及跨版本配对，[archive.py](src/archive.py) 保存结果。每条长轨迹的同名 CSV 含能量、位置、速度、力的摘要及峰值力，frames.npz 含 21 帧完整坐标，例如[原始 GPU 种子 101](results/v1/ns_stock_101.frames.npz)。
