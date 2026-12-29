# E1 · K02　Villin 的 17 组候选通过同帧精度筛选，待复核进程成本

2026 年 12 月 29 日，Apple M2 Pro 在相同 24 帧上测试 19 种 OpenCL 配置。短长程重分配和双交错网格的 16 种组合都通过了 V16 的五项力与势能误差上限。原生 OpenMM 的相对力误差只比 V16 高约 0.0093%，仍按事先指定的严格上限淘汰。计时与留出复核完成前保留 V16。

[同帧精度](#force) · [联合调优](#design) · [进程成本](#time) · [复算与重跑](#repeat) · [资料来源](#source)

<a id="force"></a>
## 同帧比较能排除哪些候选

[筛选帧](../../../../../gpu/diagnosis/results/v16/held.npz)来自 12 个初速，每个取 0.5 和 2.5 ps 两帧。每个配置在同一组坐标上重新求力、求势能。[双精度参考](../../../../../gpu/diagnosis/results/v16/truth.npz)只替换静电项，以 1.4 nm 截断、3.7 nm⁻¹ 分裂参数和 108×100×90 网格计算。合并相对力误差等于所有帧力差的二范数除以参考力的二范数。其余四项为单帧相对力误差的最大值、力分量绝对误差的最大值、势能差的总体标准差和绝对值最大值。[判定规则](report.py)要求五项均不高于同批 V16。

| 方案 | 合并相对力误差，×10⁻⁵ | 最差帧，×10⁻⁵ | 最大分量误差，kJ/(mol·nm) | 势能差标准差，kJ/mol | 最大势能差，kJ/mol |
|---|---:|---:|---:|---:|---:|
| 原生 OpenMM | 8.6824 | 8.9101 | 0.3395 | 0.1188 | 1.2528 |
| V16 | 8.6816 | 8.9087 | 0.3393 | 0.1186 | 1.1064 |
| 重分配 q90 | 5.5173 | 5.6614 | 0.2667 | 0.0855 | 0.8708 |
| 双网格 16 组范围 | 3.1648–3.9322 | 3.2407–4.0422 | 0.2147–0.3129 | 0.0348–0.0450 | 0.0708–0.1513 |

筛选于 23:20:04–23:21:11（UTC+8）完成。19 个子进程共用 66.99 秒。54 次采样均观测到两个其他 V17 进程，芯片最高传感器读数为 62.53–64.75 °C，GPU 利用率中位数为 97%。这批只比较误差，计时另测。

<a id="design"></a>
## 哪四个参数一起改变

固定 Villin 的 8,867 个原子和 2,761 个水分子。原生和 V16 使用 42×40×36 网格，静电截断为 1.00 nm。[q90](../../../../../gpu/diagnosis/v13/patch.py) 把静电截断缩至 0.90 nm，网格加密到 54×50×45，分裂参数为 3.2/0.9 nm⁻¹。各配置的 Lennard-Jones 截断均为 1.00 nm。

[双交错网格](../../v1/build/gpu/generate.py)把粒子电荷写到两个错开半格的网格。沿用 [K01](../../v1/kernel/README.md) 的 loop 版力插值，每个工作组 64 线程。取以下四项的完整 2×2×2×2 组合，逐个进程隔离插件与参数。

| 变量 | 低档 | 高档 |
|---|---|---|
| 网格点数 | 32×30×24 | 32×30×26 |
| 直接静电截断 | 0.675 nm | 0.700 nm |
| 邻居余量 | normal，粗表 0.20 nm | mid，粗表 0.24 nm |
| 写电荷定点小数位 | 28，单个有符号整数 | 32，高低两部分分别累加 |

邻居余量还联动调整预测时间、轻重原子的覆盖半径和位移上限，分别从 4 fs、0.060/0.019 nm、0.034 nm 改为 5 fs、0.082/0.028 nm、0.037 nm。定点小数位只影响电荷写入，OpenCL 全程使用单精度。[CPU 检查](bounds.py)按两种网格重算每个格点收到的所有舍入电荷绝对值之和，检查是否小于 8 个元电荷。这个上界覆盖所测坐标的任意累加顺序，不能外推到未保存的积分步或 GPU 每项舍入。

<a id="time"></a>
## 怎样区分进程时间和合格标签成本

[运行程序](run.py)对每个配置、每个初速新开进程。每组先从相同坐标按 300 K 赋速，执行 500 步无恒温器的 Verlet 积分，步长 2 fs。起点和每 250 步读能量和全部坐标，检查 8,576 个距离约束的最大偏差不超过 10⁻⁵ nm，三帧合并写盘并同步。全进程时间包含解释器启动、建系、计算、读写和退出。积分调用可异步返回，读取时间包含等待。单个 GPU 内核的分项另见 [K01](../../v1/kernel/README.md#profile)。

- **筛选**使用初速种子 53101–53104。19 组全部计时，奇数轮随机排序，紧接的一轮倒序。对每个种子算候选与 V16 的进程耗时之比减一，四个比值的中位数越低越好。只在同帧合格的非基线配置中选用时最少者，即使全都更慢也保留一个用于复核。每个参数的影响取其他三项相同的八组高档对低档之比减一，先在种子内取中位数。
- **复核**在选定后仅比较入选者和 V16，换用种子 53201–53204。四个种子的最小值和最大值用来展示观测范围。另取[原生轨迹 202](../../../../../gpu/results/v1/ns_stock_202.frames.npz)的 50 至 950 ps 每隔 100 ps 共十帧，以[加密静电参考](../../../../../gpu/diagnosis/results/v13/reference.npz)独立检查力和势能。这是本轮选参之外的旧数据，十帧属于同一条轨迹。
- **集合误差**沿用[四项评分](../../v1/metrics.py)。每组汇集四个初速在 0.5 和 1 ps 的八帧，比较初始接触、新增近邻接触、对齐后均方根波动和回转半径。每项误差都要不高于[两条 1 ns 原生参考](../../v1/results/2026-12-29/E1/reference.npz)之间的误差加 10⁻¹²。1 ps 与参考时长差异很大，这项检查只用来排除把短任务节时直接当作合格标签收益。

<a id="repeat"></a>
## 怎样复算并重新测量

从仓库根目录运行。离线复核仅需 Python 3.11–3.13 和 NumPy。请保留断言。第一行测试轮换、参数隔离、淘汰规则、监控和定点累加。归档完成后第二行复算。

```sh
s="$PWD/molecular_dynamics/database/frontier/e1/v2/sweep"
python3 -B "$s/test_sweep.py"
python3 -B "$s/archive.py"
```

实测使用 macOS arm64、Apple Clang 17、Python 3.13.5、OpenMM 8.6.1、NumPy 2.5.5、GROMACS 的 amber99sb.ff。构建方法见 [B01](../../v1/build/README.md)。以下命令使用全新目录，先构建再完成同帧筛选。计时前清空其他 GPU 计算任务。[监控程序](../exclusive.py)发现匹配名单的其他计算客户端即拒绝验收，短于采样间隔的任务仍可能漏检。

```sh
v1="$s/../../v1"
work=$(mktemp -d)
export GMX_INC=/opt/homebrew/share/gromacs/top
unset OPENMM_PLUGIN_DIR PYTHONOPTIMIZE PYTHONPATH
sh "$v1/build/build.sh" "$work/base"
sh "$s/build.sh" "$work/base" "$work/plugins"
clang -fobjc-arc -framework IOKit -framework Foundation "$v1/thermal.m" -o "$work/thermal"
python3 -B "$s/run.py" accuracy "$work/K02" --build "$work/plugins" --thermal "$work/thermal"
python3 -B "$s/../exclusive.py" "$work/K02.jsonl" python3 -B "$s/run.py" timed "$work/K02" --build "$work/plugins" --thermal "$work/thermal"
python3 -B "$s/archive.py" --pack "$work/K02" --guard "$work/K02.jsonl" --dest "$work/verified"
```

<a id="source"></a>
## 原件与复核范围

- 基线提交 `5801045`。输入为 [warm.gro](../../../../../data/v1/warm.gro) 和 [topol.top](../../../../../data/v1/topol.top)。第一批坐标与参考的生成过程见 [accuracy16.py](../../../../../gpu/diagnosis/v16/accuracy16.py) 和 [physics.py](../../../../../gpu/diagnosis/v14/physics.py)，原生轨迹的加密参考见 [truth.py](../../../../../gpu/diagnosis/v13/truth.py)。
- [build.sh](build.sh) 沿用 [B01 构建](../../v1/build/build.sh)，在新目录调用 [generate.py](../../v1/build/gpu/gather2/generate.py) 修改 [si4.cl](../../v1/build/gpu/si4/si4.cl) 中的单字小数位。32×30×24、0.700 nm 的生成源码和系数与 B01 一致。动态库路径会影响成品校验值。
- [run.py](run.py) 冻结测量条件，[report.py](report.py) 计算筛选结果，[archive.py](archive.py) 核对进程、配置、参考力范数、输出摘要和独占监控，导出逐帧误差与每次启动的蛋白 Cα 坐标。[test_sweep.py](test_sweep.py) 含六项离线测试。复核从逐帧范数与误差记录开始，完整力向量和全原子坐标需重跑。
