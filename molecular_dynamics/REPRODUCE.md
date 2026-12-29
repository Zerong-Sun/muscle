# 复现实测与核对计时分母

保留 [v1 输入](data/v1/) 和 [v1 结果](results/v1/) 作为对照，在独立临时目录生成新结果。macOS 上可重放全流程。只核对现有数据时，Python 和 NumPy 就够了。

[V16 网格电荷合并与十二种子长测](gpu/diagnosis/V16.md#files) · [V15 样条复用与十种子长测](gpu/diagnosis/V15.md#files) · [离线验证](#offline) · [完整运行](#rerun) · [如何复核](#audit) · [返回主报告](README.md)

<a id="offline"></a>
## 怎样离线验证现有表格

在本项目根目录执行 `python3 tests/check.py`。脚本核验输入哈希、时间轴、能量有限性、模块时间合计、占比、归档表格重算结果和 Markdown 本地链接。它在临时副本上运行，保留原始数据。

<a id="rerun"></a>
## 怎样复现生产段和采样

实测环境为 Apple M2 Pro、macOS 26.5.2、arm64、Python 3.13.5、Homebrew GROMACS 2025.1 和 [requirements.txt](requirements.txt) 中的版本。需要可用的 `gmx`、配套 Amber99SB 力场、macOS 的 `/usr/bin/time -l`、`sample`、`malloc_history` 与本机进程采样权限。若安装位置不同，将 GMX_INC 指向含 amber99sb.ff 的 top 目录。

```sh
project="$PWD"
scratch=$(mktemp -d)
python3 -m venv "$scratch/env"
. "$scratch/env/bin/activate"
python3 -m pip install -r "$project/requirements.txt"
export GMX_INC=/opt/homebrew/share/gromacs/top
export OPENMM_CPU_THREADS=2
cd "$scratch"
sh "$project/src/replay.sh"
sh "$project/src/run.sh"
sh "$project/src/profile.sh"
python3 "$project/src/collect.py" archive
python3 "$project/src/profile_summary.py" archive
python3 "$project/src/summarize.py" archive
printf '%s\n' "$scratch/archive"
```

[replay.sh](src/replay.sh) 从存档坐标和速度生成 TPR。若要从 OpenMM 示例重新制备，在新的临时目录用 [prepare.sh](src/prepare.sh) 替换 replay.sh。制备包含加氢、最陡下降最小化和 5 ps 的 300 K 速度重标度预热。预热仅用于程序测试。短暂预热不能证明生物体系已平衡。重新制备受软件版本和浮点归约影响，比较参数时应固定同一份 warm.gro。

[run.sh](src/run.sh) 在前台依次运行两种步长、OpenMM 分组探针和 [GROMACS 参数对照](src/variants.sh)。[profile.sh](src/profile.sh) 在独立进程做堆快照和栈采样。不同机器上，进程可能在取样前结束，须核对采样窗口及有效符号。原始采样文件带有本机路径，项目只归档去标识后的统计。

<a id="audit"></a>
## 怎样核对时间和内存

- [collect.py](src/collect.py) 提取资源统计和 GROMACS 日志片段。gmx1、gmx2 对应 1、2 fs，run1、run2 为 OpenMM，fine、list、buffer 为 GROMACS 变体。`.time` 保留 real 秒和最大 RSS 字节数，`.txt` 保留生效参数及内部计时。`.xvg` 依次为 ps 和 kJ/mol。
- [openmm_run.py](src/openmm_run.py) 记录进程阶段、力组探针与总能量。[profile_summary.py](src/profile_summary.py) 按优先级匹配调用栈，一个堆分配只计一次。主线程调用树的父节点扣除直接子节点后再按完整路径分类，保留等待时间。符号缺失、内联、共享缓存都可能影响归因。
- [summarize.py](src/summarize.py) 计算占比与能量斜率。每段用 101 个时刻做普通最小二乘，残差 RMS 为去掉直线后的均方根。runs.csv 的每粒子列将全体系斜率除以 8,867，再乘 10⁶。吞吐量按 0.01 ns × 86,400 秒/天 ÷ 进程秒数换算。
- 归档中的 2 fs 基线来自单独重跑，未同时挂载采样器。1 fs GROMACS 运行期间有短暂的独立内存采样作业，计时仅供参照。每种配置只取一条轨迹，重复同一起点运行不构成独立的统计样本。

原始来源见 [参考文献与软件手册](sources/README.md) 和 [输入校验清单](data/v1/SHA256SUMS)。
