# E1 v1 复算指南｜怎样核对短任务节省和完整成本

本轮检验在相同输入、热化、生产步数和输出下，批量运行能否降低合格集合的成本。离线复核只需 Python 3.11–3.13 和 NumPy，读取本版冻结数据。原始工作区的其他研究目录不随 E1 分支发布。[返回结论](../README.md) · [过程与失败记录](LOG.md)

[一键复核](#check) · [重新实测](#rerun) · [配对与指标](#protocol) · [如何计费](#account) · [原件与版本](#source)

<a id="check"></a>
## 如何从独立分支复算

在仓库根目录执行。第一条校验文件摘要，重读原始数组、逐进程账本、初态指纹、约束和能量记录，复算精度与成本表，并核对 P01、K01、N01。第二条回归测试覆盖真实失败、起点分叉、缺行、分母和轮换。两者均不启动 GPU。请保留 Python 断言。

```sh
v=molecular_dynamics/database/frontier/e1/v1
python3 -B "$v/check.py"
python3 -B "$v/test_replay.py"
```

原工作区保留了 `frontier/internal` 与 `frontier/sampling`，可另跑 `python3 -B "$v/check.py" --full-source` 逐项核对五域来源。独立分支从[六体系参考坐标](results/2026-12-29/E1/reference.npz)和[五域成本摘录](prep/results/2026-12-29/E1/P01/processes.csv)开始复算。Villin 另核对两条原生 1 ns 轨迹的原始摘要。

<a id="rerun"></a>
## 如何重新运行 GPU 调度实验

实测使用 Apple M2 Pro、macOS arm64、Python 3.13.5、OpenMM 8.6.1、NumPy 2.5.5、Apple Clang 17 和 GROMACS 拓扑目录。安装版本见 [requirements.txt](../../../../requirements.txt)。在已装这些依赖的 Python 环境执行以下命令。若已有固定源码压缩包，可给第一条构建命令追加其绝对路径。默认按固定提交下载并核对哈希。

```sh
v="$PWD/molecular_dynamics/database/frontier/e1/v1"
work=$(mktemp -d)
export GMX_INC=/opt/homebrew/share/gromacs/top
sh "$v/build/build.sh" "$work/plugins"
sh "$v/run.sh" "$work/rerun" "$work/plugins"
```

[run.sh](run.sh) 只写新目录。S02 刻意保留失败对照，只有命中[原检查点异常](results/2026-12-29/E1/S02/failure.log)才继续。新报告在 `$work/rerun/report`。机器、编译环境和负载变化会改变耗时。最小化也未保证逐位复现，复验时应在同一轮内做配对。温度采样依赖 Apple HID 传感器，缺读会在日志标记，复算要求该记录齐全。

<a id="protocol"></a>
## 每一对比较什么

- **隐式溶剂。** 639、730、734、797、799 原子五个结构域按原子数排序，每批只合并同一拓扑的两个任务。Amber ff14SB、OBC2、氢键长约束、无截断。固定坐标位于最多 30 次最小化迭代之后、赋速之前。每副本在新 OpenCL 上下文中独立赋速，温控器种子等于赋速种子加 100,000。320 K LangevinMiddle 以 10 ps⁻¹ 摩擦系数运行 200 步，再改为 1 ps⁻¹。步长均为 2 fs。短组每 40 步读一次，共 200 步。延长组每 100 步一次，共 5,000 步。
- **显式水。** Villin 有 8,867 个原子，含 2,761 个水分子，起点为已预热结构。Amber99SB、TIP3P、300 K 赋速、Verlet 2 fs。每副本先独自推进 100 步，随后每 50 步输出一次，共 250 步。此处没有恒温器。重建组用 `reinitialize(preserveState=False)` 后重读输入并重做约束，不沿用上一条轨迹。S05 直接从封存的两个全原子坐标速度对开始，逐 250 步计能量，比较 V16 的相同前 50 ps。
- **一致性。** 冷启动每个副本一个进程。批处理在同一进程内顺序执行，单个后台线程压缩写盘并等待全部文件同步后退出。每组保留全原子生产坐标和逐帧能量。仅在往返逐值相等时以单精度存储。用起点、预跑末端各自的坐标、速度、力和全部生产坐标共七项哈希配对。单列能量差。约束最大绝对误差须不超过 10⁻⁵ nm。由动能推算温度时，自由度为 3 倍原子数减约束数再减 3，短窗均温只用于诊断。
- **集合精度。** [metrics.py](metrics.py) 沿用项目判分。合并同批两副本，不计起点，等权比较两条独立参考。序号差至少 4 的 Cα 对按起始距离分为小于 0.8 nm 和 0.8 至不足 0.95 nm 两组，分别算接触占有率平均绝对误差。另算刚体对齐后的逐残基均方根波动（RMSF）和帧均回转半径（Rg）误差。四项都不超过参考互差加 10⁻¹² 才记一次通过。接触列存比例，其余为 nm。
- **参考边界。** 五域历史参考各两条 10 ps，从共同热化坐标重新赋速。本轮从热化前分开，换摩擦系数时连续推进。即使 S06 与参考等长，起点协议仍有差别。Villin 两条原生参考各 1 ns。四项通过是点估计，不能单独证明跨家族非劣、稳态分布或动力学正确。

<a id="account"></a>
## 一项成本为什么有两个数字

[实际账本](results/2026-12-29/E1/costs.csv)只计新启动的进程，从父进程调用至子进程退出，保留失败和独立复查。S03 每域生成固定坐标一次，S06 直接复用。S00 调试、历史数据、编译与离线分析另列。每次只调度一个 E1 模拟进程，后台有 V17 长轨迹。记录的是共享环境的进程墙钟，无法从整机利用率分离 E1 的 GPU 忙碌秒。

[策略对比](results/2026-12-29/E1/comparisons.csv)分别计算单独执行各策略的完整费用。S03 和 S06 的每个策略各承担一次本域固定准备。S03 两批均分，S06 一批全额承担。不可把两策略估算相加作为实耗。降幅为 1 减批量总秒数除以冷启动总秒数。配对中位数是另一列。未通过的批次仍计费，零批合格时对应单位成本留空。

[逐进程记录](results/2026-12-29/E1/profile.csv)中 `step_call_s` 是主机提交积分的耗时，`sync_read_s` 包含等候设备完成、能量与位置读回。设备已有能量计算，未另写接触统计核。异步 `write_s` 可能与计算重叠，只有 `drain_s` 记入主线程等待。不可把全部分项直接相加。S05 仅保留整进程与轨迹结果。内核时间来自独立的 [K01 探针](kernel/results/2026-12-29/E1/K01/profile.csv)。

[重采样程序](aggregate.py)将同域多个批次先合并，五域按域、Villin 按六个完整种子对有放回地重采样，枚举 5⁵ 或 6⁶ 个有序样本。报告每次总耗时比对应降幅的 2.5% 和 97.5% 分位。每个小域只有一至两批，逐域报告实测范围。区间仅描述这些样本，无法消除负载随时间变化或提供全项目同时非劣保证。

<a id="source"></a>
## 输入和代码从哪里来

- 基线为 `36ae852f164afec9d1c0d54aa8d03f21d1ec8626`。[protocol.json](protocol.json) 与各包 `plan.json` 固定种子、顺序、输入和代码指纹。驱动版本见 [worker.py](worker.py)、[campaign.py](campaign.py)、[fixed.py](fixed.py)、[explicit.py](explicit.py)、[extended.py](extended.py) 和 [mirror.py](mirror.py)。[thermal.m](thermal.m) 读独立温度传感器，报告各 PMU tdie 通道最高值，不解释为 GPU 核心温度。
- [五域输入](inputs/)取自 Mirarchi、Giorgino 与 De Fabritiis 的 [mdCATH 原始数据](https://huggingface.co/datasets/compsciencelab/mdCATH/tree/5e3ed8aec62b689e01751db16275fdcdbc39e47f)，沿用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。保留封端 PDB 原子次序和 PSF 的蛋白内部键。见 [mdcath.csv](sources/mdcath.csv) 和[原工作区文件摘要](sources/internal.sha256)。五域评分参考是本机 OpenMM 结果。
- Villin 使用 [warm.gro](../../../../data/v1/warm.gro)、[topol.top](../../../../data/v1/topol.top) 和[原生驱动](../../../../gpu/src/run.py)。[原生轨迹 101](../../../../gpu/results/v1/ns_stock_101.frames.npz) · [202](../../../../gpu/results/v1/ns_stock_202.frames.npz) · [S05 初态 101](../../../../gpu/diagnosis/results/v2/initial_101.npz) · [202](../../../../gpu/diagnosis/results/v2/initial_202.npz) · [V16 轨迹 101](../../../../gpu/diagnosis/results/v16/ns_101_large_large_101.csv) · [202](../../../../gpu/diagnosis/results/v16/ns_202_large_large_202.csv)。
- [打包](pack.py)按摘要去除相同数组的重复副本，异常栈去除机器目录。每包有进程顺序、时钟、负载、每次输出及元数据。S05 保留能量、约束、逐帧状态摘要及 Cα 坐标，不保存整条全原子轨迹。[离线计算](analyze.py) · [校验清单](SHA256SUMS) · [构建与许可](build/README.md)。
