# 分子动力学｜CPU、GPU 加速与数值稳定性

本目录独立保存经典分子动力学（MD）的输入、代码、实验记录和研发文档。CPU 推荐保序裁剪。固定体系连续运行推荐 [GPU V16](gpu/diagnosis/V16.md)。它合并写向同一网格点的电荷，50 ps 进程耗时相对 V14 减少 3.19%，10 组全部更快。[V15](gpu/diagnosis/V15.md) 的样条复用未见稳定加速。[GPU V14](gpu/diagnosis/V14.md)优化长程电荷分配，保留了 V13 的同帧总力。V14 相对 V13 的 50 ps 进程耗时减少 1.91%，8 组全部更快。M2 Pro 单精度 Villin 的 [V13 实测](gpu/diagnosis/V13.md)中，水分子重新分组后，20 ps 完整进程比 V12 少用 17.45% 的时间。[五组 1 ns 对照](gpu/diagnosis/V13.md#drift)中，V13 有三组绝对漂移下降，尚未证实稳定改善。需要检查点时沿用 [V10F](gpu/diagnosis/ENERGY.md)。[V12](gpu/diagnosis/PRECISION.md) 的 14 组 1 ns 配对平均绝对能量漂移较 V11 下降 85.58%。[新增 12 组 10 ps 对照](database/README.md#evidence)中，V12 比原生 OpenMM 单精度少用 14.40% 的进程时间。

[动态蛋白质研究进度](../prd/dynamic_protein_progress.md) · [研究总计划](../prd/dynamic_protein_generation.md) · [任务分工表](../prd/dynamic_protein_tracks.csv)

[A1 盲测与反例](database/frontier/a1/README.md)已封存 8 道隐藏构象题、4 道对照题和 6 道路径题。[A2 数据与物理标签](database/frontier/a2/README.md)已核验 5,128 条记录，仅 735 个连续片段可使用段内时差。

[A3 实验约束](database/frontier/a3/README.md)的留出观测不支持统一赋权。[A4 分层评测](database/frontier/a4/README.md)在两域复现高置信度下误差上升，另有 4 道盲题触发近邻复核。

[B1 慢变量与状态边界](database/frontier/b1/README.md)复核 225 条轨迹，45 个条件均保留连续坐标。[实验过程与复算](database/frontier/b1/v2/RECORD.md)

[B2 协同开合与显式水复验](database/frontier/b2/README.md)保留 [12 个结构起点](database/frontier/b2/v2/results/2026-12-29_B2_002/supported.csv)。两轮模拟和显式水复验均观察到同组接触打开，尚未确认第二稳态。

[B3 未知终态搜索](database/frontier/b3/README.md)第四轮只改候选生成。开发题 h02 直接组确认 2/6，独立新题仍未确认，补充晶体对照 a05 出现告警。

[C3 事件驱动模拟](database/frontier/c3/README.md)在分段点未知的合成试验中检验出口与等待时间。带记忆且变化较弱时，每入口训练量从 1,536 条增至 6,144 条，新入态可同时报出口和等待时间的次数从 0/24 增至 24/24。真实蛋白仍缺少跨态计时证据。

[C4 直接求解与定向补样](database/frontier/c4/README.md)已完成合成验证。[C5 环境对照与独立复验](database/frontier/c5/README.md)显示，水构型会影响 Villin 在 0.2 ps 内的局部越界概率。两项研究均未确认真实状态的首达时间。

[D1 外部留出、盲测与消融](database/frontier/d1/README.md)已完成。四项联合验收未通过，暂停扩库。

[E1 GPU 单步与短任务](database/frontier/e1/README.md)已完成两轮。五域并行复现 20 对轨迹，含核验节时 24.87%，仅 2/10 批合格。Villin 两对 1 ns 合计节时 10.88%，漂移和集合误差未过关，保留 V16。

[对标主流引擎与建库决策](database/README.md) · [算法路线与创新假设](ALGORITHM.md) · [CPU 短程力](short_range/README.md) · [GPU 版本对照](gpu/diagnosis/README.md) · [完整复现](REPRODUCE.md) · [基线测量](#baseline) · [复现与来源](#links)

| 想做什么 | 实现和结果 | 结论与限制 |
|---|---|---|
| 复现 GROMACS 与 OpenMM CPU 基线 | [输入](data/v1/) · [测量程序](src/) · [原始结果](results/v1/) | 比较相同体系的耗时、内存和能量漂移 |
| 优化 CPU 非键力 | [保序裁剪](short_range/screening/ordered/README.md) · [算术优化](short_range/screening/arithmetic/README.md) | 10 轮四线程测试，保序版比固定调度直接索引版进程耗时低 31.6% |
| 优化 GPU 非键力和邻居表 | [V1 内核与约束](gpu/README.md) · [V2 运动预测](gpu/diagnosis/MOTION.md) · [源码](gpu/src/) | V2 在 6 轮 10 ps 配对中相对原始 OpenMM 进程耗时降低 11.36%，仍需跟踪长期漂移 |
| 查看未带来稳定提速的方案 | [V3 分级与跳算](gpu/diagnosis/EXPERIMENTS.md) · [V4 压缩与维护](gpu/diagnosis/COMPRESSION.md) | 减少候选、轮次或存储量未能稳定降低总耗时 |
| 研究每步计算量 | [V5 逐步回放](gpu/diagnosis/STEP_MATH.md) · [数据与内核](gpu/diagnosis/results/v5/) | 8 次近似在半纳米以外的指定区间通过单函数检查 |
| 检验完整模拟的速度和漂移 | [V6 端到端](gpu/diagnosis/SPLIT.md) · [两条 1 ns 轨迹](gpu/diagnosis/SPLIT.md#drift) · [力与势能](gpu/diagnosis/SPLIT.md#force) | 严格分段版两批进程耗时增加 4.49% 和 0.56%。平均漂移从 +110.04 变为 +111.01 kJ/(mol·ns) |
| 检验能否省去逐对分支 | [V7 整轮判断](gpu/diagnosis/ROUND_MASK.md) · [设备跟踪](gpu/diagnosis/ROUND_MASK.md#history) · [四条 1 ns 轨迹](gpu/diagnosis/ROUND_MASK.md#drift) | 61.79% 的非空普通轮次可提前判定全远，两种策略复测相对 V2 多用 13.97% 和 11.99% 进程时间 |
| 联合优化势能与力 | [V8 全区间近似](gpu/diagnosis/JOINT.md) · [精度与淘汰记录](gpu/diagnosis/JOINT.md#precision) · [四条 1 ns 轨迹](gpu/diagnosis/JOINT.md#drift) | even7 在 30 组中 28 组更快，平均漂移从 V2 的 +110.04 增至 +111.94 kJ/(mol·ns) |
| 按 GPU 实际舍入误差选系数 | [V9 全流程](gpu/diagnosis/FINITE.md) · [五种子配对](gpu/diagnosis/FINITE.md#drift) · [搜索回放](gpu/diagnosis/FINITE.md#files) | 力因子均方根误差比 V8 低 35.4%，五种子平均漂移低 0.29%，仅两个种子改善 |
| 定位长期漂移并验证加速 | [V10 分项实验](gpu/diagnosis/ENERGY.md#factor) · [V10F 独立计时](gpu/diagnosis/ENERGY.md#speed) · [全部原件](gpu/diagnosis/results/v10/) | 八组漂移都降低。首版失去加速，优化回写并合并约束后，20 ps 测试 12 组全部快于 V2 |
| 区分坐标舍入和质心操作的影响 | [V11 分项对照](gpu/diagnosis/ORIGIN.md#factor) · [计时](gpu/diagnosis/ORIGIN.md#speed) · [原件](gpu/diagnosis/results/v11/) | 写回补偿和约束修正使平均斜率从 +17.01 变为 −7.73 kJ/(mol·ns)。每 100 步处理质心主要节省耗时 |
| 检验力读取精度与积分误差 | [V12 做功分解](gpu/diagnosis/PRECISION.md#work) · [计时](gpu/diagnosis/PRECISION.md#speed) · [原件](gpu/diagnosis/results/v12/) | 只改力坐标未能稳定降低漂移。同步推进并修正约束后，平均绝对漂移从 7.74 降到 1.12 kJ/(mol·ns)，12 条轨迹转为正漂移 |
| 测试水分子排列与双截断 | [V13 分项实测](gpu/diagnosis/V13.md) · [程序](gpu/diagnosis/v13/) · [建库调度](gpu/diagnosis/V13.md#batch) · [原件](gpu/diagnosis/results/v13/) | V13 和 V13Q 在 10 ps 配对中比原生 OpenMM 单精度分别少用 28.81% 和 23.91% 的时间，均不支持检查点 |
| 联合优化电荷分配、插值阶数与 FFT 网格 | [V14 实测](gpu/diagnosis/V14.md) · [程序](gpu/diagnosis/v14/) · [原件](gpu/diagnosis/results/v14/) | 八种子力势回放、八种子 1 ns 配对。V14 与 V13 的 16,008 个采样状态摘要一致 |
| 测试电荷分配和力插值共享样条权重 | [V15 实测](gpu/diagnosis/V15.md) · [程序](gpu/diagnosis/v15/) · [原件](gpu/diagnosis/results/v15/) | 相对 V14，50 ps 配对耗时增加 0.45%，区间跨零。20 帧总力与倒空间势能相同，十组 1 ns 共 20,010 个状态摘要相同 |
| 合并 PME 网格电荷写入 | [V16 实测](gpu/diagnosis/V16.md) · [程序](gpu/diagnosis/v16/) · [原件](gpu/diagnosis/results/v16/) | 连续 96 步的全局原子加法减少 79.07%。相对 V14，24 帧总力与倒空间势能一致，12 组 1 ns 共 24,012 个状态摘要相同 |

以上数据限于 2026 年 12 月 27–29 日 Apple M2 Pro 上的 8,867 原子 Villin 测试。各行使用各自基线。使用 Python、NumPy、C++17 编译器和 shasum，在本目录运行以下命令即可离线复核已有 CPU、GPU 实验及 V5 至 V16 归档。

```sh
sh tests/verify_archives.sh
```

[离线核验脚本](tests/verify_archives.sh)不会启动新的 MD 轨迹。另见 [V5 逐项复算和 GPU 精度核验](gpu/diagnosis/STEP_MATH.md#files)、[CPU 环境](REPRODUCE.md#rerun)及 [GPU 构建与运行](gpu/REPRODUCE.md#rerun)。

<a id="baseline"></a>
## GROMACS 与 OpenMM 的 CPU 基线和专项报告

本项目单独研究经典分子动力学（MD）。在 8,867 个原子的显式水蛋白测试中，GROMACS 的 Force 阶段占时 84.1%，OpenMM 主线程有 81.1% 的样本落在直接空间非键路径。内存热点不同，GROMACS 的粒子网格 Ewald（PME）占已采集存活堆的 34.1%，OpenMM 的邻居表占 43.0%。

**优化时先检查邻居表与能量漂移，再提高力计算吞吐。** 本机对照显示，修改邻居表策略对短时能量斜率的影响大于加密 PME 网格。本节基线每条轨迹只有 10 ps，无法据此预测纳秒或微秒的误差。长期风险判断另用论文中的独立重复和长时间对照。

[自研 MD 算法路线与数学问题](ALGORITHM.md)区分物理模型和数值求解方法，整理与现有工作的差异。V2 是历史速度基线。V12 的适用范围、静电误差复核与大规模生产前的验收方案见[建库评估](database/README.md)。

[独立 GPU 优化与数值稳定性实验](gpu/README.md)以原始 OpenMM OpenCL 单精度版为基线。短程性能组合加刚性水约束修正后，10 ps 端到端耗时下降 5.68%。两组种子 1 ns 的平均能量漂移降低 82.46%，仍为正值。

[GPU 数学问题定位报告](gpu/diagnosis/README.md)用 38 个完整邻居表复用周期，分析如何在保持力累加顺序的条件下减少无效原子对计算。

[短程非键力专项报告](short_range/README.md)进一步拆解了距离筛选、LJ、静电与写回。实测中，OpenMM CPU 改用直接索引后，1 ps 生产进程耗时中位数减少 11.4%。

[有效相互作用组筛选专项实验](short_range/screening/README.md)进一步核查了筛选成本。距离分桶与动态裁剪相对直接索引版的配对耗时降幅中位数为 19.9%。三对 50 ps 轨迹提示需继续验证长期漂移。

[保序裁剪和纳秒级数值核验](short_range/screening/ordered/README.md)在相同的四线程固定调度下，将端到端耗时降低 31.6%，峰值常驻内存降低 5.7%。

[几何预裁剪与 SIMD 掩码压缩](short_range/screening/geometry/README.md)以保序版为基线，分批版在力循环中少做 20.86% 的完整距离判断。两种新实现各运行 1 ns，所有采样状态均与基线逐位一致。

[有效原子对算术与纳秒级核验](short_range/screening/arithmetic/README.md)以保序版为基线，改进 LJ 分支、Ewald 表读取和力归约。3 ps 端到端复测耗时下降 8.31%，1 ns 的 2,001 个采样点与保序版逐位一致。

[Ewald 实空间无查表近似](short_range/screening/ewald/README.md)以保序组合版为基线，混合版在 3 ps 复测中耗时下降 7.64%。同帧力和势能误差更小，单种子 1 ns 能量漂移高于基线。

[测试范围](#scope) · [模块耗时](#time) · [内存](#memory) · [计算复杂度](#cost) · [长程数值稳定性](#stability) · [加速方法](#speed) · [复现与来源](#links)

<a id="scope"></a>
## 1　端到端计时覆盖了哪些步骤

2026-12-26 至 27 日（UTC+8），在 Apple M2 Pro 上运行 GROMACS 2025.1 混合精度 CPU 版与 OpenMM 8.6.1 CPU 平台。两者使用相同的 [Villin N68H 起点](data/v1/warm.gro) 和 [拓扑](data/v1/topol.top)，包括 35 个残基、2 个氯离子和 2,761 个 TIP3P 水分子。蛋白使用 Amber99SB。完整参数见 [2 fs 输入](data/v1/nve2.mdp) 与 [OpenMM 脚本](src/openmm_run.py)。

| 生产任务 | 进程墙钟时间，秒 | 内部运行时间，秒 | 按进程时间折算，ns/天 | 峰值常驻内存，MiB |
|---|---:|---:|---:|---:|
| GROMACS，2 fs | 46.77 | 46.662 | 18.47 | 24.31 |
| OpenMM，2 fs | 63.80 | 63.365 | 13.54 | 93.36 |
| GROMACS，1 fs | 89.42 | 89.352 | 9.66 | 25.08 |
| OpenMM，1 fs | 122.71 | 122.330 | 7.04 | 92.86 |

数据来自 [七组汇总](results/v1/runs.csv)。墙钟时间指进程启动到退出的实际时间。GROMACS 从预编译 TPR 启动，内部计时取 mdrun。OpenMM 从 Python 导入、解析拓扑、建系到保存能量，内部计时包括积分与每 0.1 ps 查询能量。两者均无生产坐标轨迹输出。共同制备阶段[最小化 1,413 步，5 ps 预热用时 20.878 秒](results/v1/preparation.txt)。制备和事后分析未并入进程时间。这种测试适合定位计算瓶颈，高频写盘的训练数据生产还需另测 I/O。

GROMACS 使用 1 个 MPI 秩、2 个 OpenMP 线程。OpenMM 设置 Threads=2，首次测能时[进程共 18 个线程](results/v1/run2.json)，包含额外工作线程。每个配置只测一次，GROMACS 的 1 fs 作业与一次独立采样有短暂重叠。输入处理、并行资源、约束求解和能量约定均有差异，表中速度不能用于评判引擎优劣。

<a id="time"></a>
## 2　一步模拟的时间花在哪里

### GROMACS 的内部计时覆盖 5,000 个积分步

[2 fs 日志片段](results/v1/gmx2.txt) 给出 46.662 秒内部墙钟时间。下表照录 GROMACS 的百分比列，在本次单秩、固定线程配置下与墙钟占比近似一致。初始化时另有一次力评估。

| 阶段 | 秒 | 占比 | 解释 |
|---|---:|---:|---|
| Force | 39.235 | 84.1% | 包括实空间非键、成键等力项，日志未单列纯短程非键时间 |
| PME mesh | 3.319 | 7.1% | 远程静电网格部分 |
| Neighbor search | 2.680 | 5.7% | 501 次邻居搜索 |
| Domain decomp. | 0.478 | 1.0% | 单秩也需整理空间数据 |
| Constraints | 0.420 | 0.9% | 刚性水与涉及氢原子的键长约束 |
| NB X/F buffer ops. | 0.324 | 0.7% | 非键坐标及力缓冲操作 |
| Update | 0.160 | 0.3% | 更新速度和位置 |
| Kinetic energy / Rest | 0.008 / 0.037 | 0.0% / 0.1% | 其余开销，含舍入 |

PME 内部，三维快速傅里叶变换（FFT）用 1.290 秒，电荷铺网 1.028 秒，力插值回原子 0.755 秒，倒空间求解 0.212 秒。四项已在 PME 总时间内，未细分差额 0.034 秒。GPU 与多秩计数器可能重叠，需另看[官方计时说明](https://manual.gromacs.org/documentation/current/user-guide/mdrun-performance.html)。

### OpenMM 的主线程主要在等待直接空间非键任务

独立重跑 10 ps，从首次测能完成后到进程退出，按 2 ms 目标间隔采集 [28,727 个主线程样本](results/v1/main_stack.csv)。带采样的[循环用时 67.625 秒](results/v1/sample2.json)。下表的秒数由样本份额乘未采样的 63.365 秒估算，包含主线程等待。这样可判断哪些路径拖慢整步，后台工作线程同时计算的部分不能再相加。

| 主线程所在路径 | 样本数 | 占比 | 估算秒数 |
|---|---:|---:|---:|
| 直接空间非键 | 23,300 | 81.11% | 51.40 |
| PME 提交、收尾与等待 | 2,368 | 8.24% | 5.22 |
| 邻居表 | 2,232 | 7.77% | 4.92 |
| 键、角、二面角 | 263 | 0.92% | 0.58 |
| 其他及同步 | 210 | 0.73% | 0.46 |
| 约束 | 206 | 0.72% | 0.45 |
| 积分更新 | 148 | 0.52% | 0.33 |

[主线程统计](results/v1/sampling.csv) 之外，另做 [15 轮随机顺序分组测力](results/v1/forces.csv)，每轮每组重复 12 次。每次查询中位数为直接非键 9.975 ms、倒空间 1.096 ms、键 0.087 ms、角 0.116 ms、二面角 0.159 ms，全部力一起为 11.093 ms。分组调用重复了接口开销，也改变了任务重叠，不能将各项相加当作每步总时间。

<a id="memory"></a>
## 3　哪些模块占用内存

进程峰值常驻内存（RSS）给出本次运行观察到的物理内存峰值。下表回答已采到的堆分配来自哪里。两个引擎各在独立 2 fs 任务启动约 2 秒后取一次快照，按分配调用栈归类。分母分别为 **12.405 MiB 和 36.679 MiB**。每格按 MiB 和份额列出。

| 存活堆分配归属 | GROMACS | OpenMM |
|---|---:|---:|
| PME、FFT 和网格 | 4.224 / 34.05% | 1.102 / 3.01% |
| 邻居表和空间网格 | 3.231 / 26.04% | 15.760 / 42.97% |
| 空间域分解 | 1.689 / 13.62% | 未单独识别 |
| 状态、更新和力缓冲 | 1.267 / 10.22% | 1.392 / 3.79% |
| 成键 | 0.610 / 4.92% | 0.552 / 1.50% |
| 其他非键分配 | 0.543 / 4.37% | 3.839 / 10.47% |
| 约束 | 0.243 / 1.96% | 2.113 / 5.76% |
| 其他引擎分配 | 0.475 / 3.83% | 1.700 / 4.63% |
| 运行时及未识别 | 0.123 / 0.99% | 10.221 / 27.87% |

[分配明细](results/v1/heap.csv) 与 [按模块汇总](results/v1/allocation.csv) 只含能够匹配 malloc 区分配的存活字节，未覆盖全部映射、线程栈和共享库。共享缓冲按分配者记账。OpenMM 的未识别部分较大，不能全部归入 Python。此处无法推算峰值 RSS 各模块占比或 GPU 显存占比。

**内存优化优先级**取决于硬件。此 CPU 案例中 GROMACS 的 PME 与邻居表合计 60.1%，OpenMM 单是邻居表就约占 43%。先量有效对数、候选对数和临时网格，再测试压缩索引、复用工作区。盲目缩小缓冲区会增加遗漏相互作用的风险。

<a id="cost"></a>
## 4　原子数、步长和输出频率怎样决定成本

固定密度、截断半径和网格间距时，短程力通常随原子数近线性增长。PME 的 FFT 约为 O(N log N)。小体系上 FFT 的常数和并行度可能使其耗时远低于近线性项。

下表按算法推导工作量，适用于两引擎的常规显式水、固定电荷模型。N 为原子数，B 为成键项数，K 为邻居表候选对数，L 为平均重建间隔步数，G 为网格点数，p 为每维插值支撑点数。C 为约束数，z 为约束图平均连接度，q 为 LINCS 展开阶数，r 为校正次数，W 为刚性水分子数。存储列描述主要数据结构，缓冲可能共享。

| 阶段 | 工作量 | 主要存储 | 影响成本的条件 |
|---|---|---|---|
| 读取已有拓扑、状态初始化 | 通常 O(N+B+C)，一次性 | O(N+B+C) | 不含力场拟合、编译及 FFT 计划生成 |
| 能量最小化与预热 | 力评估次数乘单次成本，预热步数乘单步成本 | 至少 O(N) 状态，另用力计算工作区 | 线搜索可能多次评估力 |
| 分箱、搜索和建表 | 均摊 O((N+K)/L) | O(N+K) | 固定密度下 K 近似正比 N×表半径³，极端聚集可到 O(N²) |
| 键、键角、二面角与例外对 | O(B) | O(B) | 固定局部连通度时 B 通常为 O(N) |
| 短程库仑与 Lennard-Jones 力 | O(K)，每步 | 索引已算入邻居表，另有 O(N) 力数组 | 分块、掩码和向量化决定实际算术开销 |
| PME 铺网及回插 | O(Np³) | 通常 O(Np+G) | GROMACS 本例 p=4，OpenMM 使用自身插值实现 |
| PME 三维 FFT、求解、逆 FFT | O(G log G)+O(G) | O(G) 加 FFT 工作区 | 多卡还需网格转置和通信 |
| 刚性水 SETTLE | O(W) | O(W) | 每个水分子解析求解 |
| LINCS 与其他约束求解 | LINCS 约 O((1+r)qC(1+z))，迭代法按迭代轮数乘每轮工作量 | LINCS 约 O(C(1+z)) | 强耦合可能要求更高阶或更多迭代，OpenMM 的约束实现不套用 LINCS 阶数 |
| Verlet 积分、动能、质心与常见温控 | 每次 O(N) | O(N) | 并行归约有同步开销。压力控制若试算新盒能量，还需额外力场评估 |
| 多秩空间分解和通信 | 均匀三维分区、固定边界厚度时，每秩边界数据量约 O((N/P)^(2/3)) | 本地粒子加边界副本 | P 为秩数。强扩展时需另计消息延迟、负载失衡和 FFT 全局通信 |
| 记录和存盘 | 每个坐标帧 O(Nout)，整段 O(F×Nout) | 流式缓存 O(Nout)，磁盘 O(F×Nout) | F 为帧数，Nout 为输出原子数。请求能量可能触发额外计算 |

算法依据见 [GROMACS 分子动力学](https://manual.gromacs.org/documentation/current/reference-manual/algorithms/molecular-dynamics.html)、[约束算法](https://manual.gromacs.org/documentation/current/reference-manual/algorithms/constraint-algorithms.html)、[长程静电](https://manual.gromacs.org/documentation/current/reference-manual/functions/long-range-electrostatics.html)、[OpenMM 积分器](https://docs.openmm.org/latest/userguide/theory/04_integrators.html) 与 [Páll 等的异构并行论文](https://bpb-us-w1.wpmucdn.com/sites.usc.edu/dist/0/597/files/2020/12/Pall-GROMACS-GPU-JCP20.pdf)。复杂度表示工作量，实际墙钟还受任务重叠和内存带宽限制。

**从单步换算到训练数据生产。** 总步数为物理时长除以步长。100 ns、2 fs 是 5,000 万步。每 1 ps 输出一次有 10 万个间隔。若不计首帧，8,867 个原子的三维坐标用 32 位浮点数无压缩保存，约 10.64 GB。再存速度和力约为 31.92 GB，未计格式开销。此例是容量估算，本轮未生成该规模轨迹。

<a id="stability"></a>
## 5　哪些模块会让长时间运行出现偏差

这里的稳定性指长时间积分的能量漂移、约束误差和统计偏差。两条混沌轨迹逐渐分开很常见。单靠同一时刻的坐标差或蛋白 RMSD，无法判断哪套算法数值更稳定。

### 本机对照中，邻居表策略更值得追查

从相同坐标和速度出发，关闭温压耦合，固定体积，每 100 步移除质心平动。因存在该操作，属于近似 NVE（固定粒子数、体积、能量）诊断。每条 10 ps，按 0.1 ps 记录 101 个总能量点。线性拟合 E(t)=a+bt，b 是全体系有符号斜率。另报去趋势后的残差均方根，用来区分快速波动和缓慢偏移。

| 运行与证据 | 进程秒数 | 斜率 b，kJ·mol⁻¹·ps⁻¹ | 残差 RMS，kJ/mol |
|---|---:|---:|---:|
| [GROMACS 2 fs 基线](results/v1/gmx2.xvg) | 46.77 | +1.738 | 5.36 |
| [GROMACS 1 fs](results/v1/gmx1.xvg) | 89.42 | +1.769 | 1.60 |
| [GROMACS 网格加密](results/v1/fine.xvg) | 50.11 | +1.565 | 6.14 |
| [GROMACS 增大缓冲](results/v1/buffer.xvg) | 58.32 | +0.599 | 6.39 |
| [GROMACS 每步重建](results/v1/list.xvg) | 71.30 | −0.200 | 5.73 |
| [OpenMM 2 fs](results/v1/run2.xvg) | 63.80 | −0.196 | 2.93 |
| [OpenMM 1 fs](results/v1/run1.xvg) | 122.71 | +0.040 | 1.04 |

- **邻居表。** 基线每 10 步重建，力截断 1.000 nm，表半径 1.023 nm。保持频率并[固定表半径为 1.150 nm](results/v1/buffer.txt)，Force 从 39.235 升到 50.755 秒，进程耗时增加 24.7%。改为[每步重建](results/v1/list.txt)，表半径自动降至 1.000 nm，搜索从 2.680 升到 25.520 秒，总耗时增加 52.4%。两种改法均伴随绝对斜率下降。由于力求和次序和轨迹也会改变，尚不能确定漏对贡献了多少漂移。
- **PME。** [网格从 42×40×36 加密到 64×60×52](results/v1/fine.txt)，PME 从 3.319 升到 6.787 秒，FFT 从 1.290 升到 3.609 秒。整段只慢约 7.1%，斜率仍为正。更细网格能控制空间离散误差，能量斜率并非力误差的直接度量。
- **步长。** 减半步长后两套引擎的采样点的去趋势能量波动均下降，但 GROMACS 的斜率没有同步下降。[1 fs 日志](results/v1/gmx1.txt) 显示自动表半径变成 1.005 nm，更新间隔的物理时间也减半。OpenMM 对初始约束的投影、动能重建及两引擎的势能零点有差异，不能用绝对能量差推断精度。
- **窗口敏感性。** OpenMM 2 fs 前后 5 ps 的斜率分别为 −0.958 和 +0.188，去掉第一段 1 ps 后全段拟合变为 −0.047。[全部分段拟合](results/v1/windows.csv) 表明短时拟合容易受窗口影响。101 个相关帧无法充当 101 次独立实验。

### 更长的公开实验说明哪些误差会累积

| 来源与控制变量 | 论文实测 | 验证时应观察什么 |
|---|---|---|
| [Eastman 等，OpenMM 7，表 4–5](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1005659)，精度模式 | 显式水 DHFR，2 fs，每种精度 10 条独立 1 ns NVE 轨迹。全体系平均漂移 ± 标准误为单精度 +1.557 ± 0.003、混合 −0.0047 ± 0.0008、双精度 −0.0062 ± 0.0002 kJ·mol⁻¹·ps⁻¹ | 单精度与混合精度的平均斜率绝对值相差约 331 倍。另一次 Titan X 性能测试为 367、332、18.1 ns/天，单精度转混合约损失 9.5% 吞吐。该结果限于测试版本、体系和硬件 |
| [Kim 等，2023，图 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10720336/)，邻居表 | 33,282 个 POPC 脂质的大型 Martini 膜，生产模拟 1 μs。特定每 25 步更新配置出现压力张量偏差与非物理弯曲，逐步更新作对照 | 检查漏对、压力分量及其与更新周期同步的振荡。短时总能量稳定也可能掩盖方向性偏差 |
| [Thallmair 等，2021，表 1、图 3](https://pure.rug.nl/ws/portalfiles/portal/180621589/acs.jpcb.1c03665.pdf)，约束收敛 | 特定粗粒化膜中 DPPC 和 DLiPC 温度分别为 303.3 与 316.9 K。收紧 LINCS 可削弱偏差，迭代 2 次、阶数 12 时 CPU 性能损失约 4%–6%，所测 GPU 配置最高约 23% | 检查最大约束残差、分组温度和自由度。约束耗时占比小也可能显著影响采样 |

**如何归因。** 本机数据支持按设置报告斜率变化，公开文献支持识别误差机制。各项误差会抵消或放大，无法据此给出相加为 100% 的长期贡献。建议每个独立初态做成对对照，固定物理时间和输出间隔，分别切换步长、精度、邻居表、PME 与约束，再交叉检查步长×约束和精度×网格。对每条轨迹单独拟合，报告成对斜率差、置信区间和不同时间窗口的结果。

生产若有恒温或恒压，热浴会交换能量，还需比较温度分布、压力张量、密度和目标时间相关函数。若要训练时间演化模型，额外核对扩散或构象转移时间。通过断点续算检查速度、盒矢量和随机数状态恢复。验收阈值按目标观测量与高精度参照的统计不确定度设置。

<a id="speed"></a>
## 6　哪些加速方法值得先试

先在同一精度和模型下优化最耗时的阶段。按本机 GROMACS 占比做理想串行估算，Force 耗时减半可获得约 1.73 倍整体速度，单独将 PME 耗时减半约为 1.04 倍。公式为 1/(1−f+f/s)，f 是原耗时占比，s 是模块加速倍数。换到 GPU 后需重新测量。

| 环节 | 可用方法与公开证据 | 代价与验收重点 |
|---|---|---|
| 近邻与短程力 | 空间分箱、分块 SIMD、GPU 分块非键、双层列表与动态裁剪。[Kutzner 等图 7](https://www.mpinat.mpg.de/634401/Kutzner_2019_JCC.pdf) 报告 PME 在 CPU 时 GROMACS 2016 至 2018 提速 6%–9%，主要来自动态裁剪 | 记录候选对数量、内存、压力和漂移。不得仅为了减少重建而延长列表寿命 |
| 直接空间与 PME 分工 | GROMACS 平衡实空间与网格负载，[Páll 等](https://bpb-us-w1.wpmucdn.com/sites.usc.edu/dist/0/597/files/2020/12/Pall-GROMACS-GPU-JCP20.pdf) 在较均衡 CPU/GPU 配置中报告最高约 25% 收益。OpenMM 支持在相应 GPU 平台比较 [UseCpuPme](https://docs.openmm.org/latest/userguide/library/04_platform_specifics.html) | 固定目标力精度，观察两端空闲、传输和同步时间。收益依赖设备搭配 |
| 每步调度与数据传输 | GROMACS 让力、更新和约束尽量驻留 GPU，[CUDA Graphs](https://developer.nvidia.com/blog/?p=63250) 降低重复提交开销。OpenMM 批量调用 step，减少频繁 getState | 对小体系和高频同步更重要。区分吞吐提高和少输出数据带来的节省 |
| 精度与归约 | OpenMM 在支持的 GPU 后端优先测试 mixed。[精度对照](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1005659) 显示它能显著减小特定算例的漂移 | 确定性归约解决可重复性问题，不能代替精度验证。CPU 测试不套用 GPU 精度选项 |
| 多卡强扩展 | GROMACS 采用直接 GPU 通信、空间分解与分布式 FFT，如 cuFFTMp、HeFFTe。[官方手册](https://manual.gromacs.org/documentation/current/user-guide/mdrun-performance.html) 列明后端和构建限制 | 对单条大体系同时测卡数、每步延迟、通信等待和并行效率 |
| 大批独立轨迹 | OpenMM 可用 NVIDIA MPS 共享 GPU。[2025 年 NVIDIA 测试](https://developer.nvidia.com/blog/maximizing-openmm-molecular-dynamics-throughput-with-nvidia-multi-process-service/) 中 H100 上小型 DHFR 的总吞吐超过单任务的两倍 | 这是多条轨迹的总产量。需同时跟踪每条轨迹延迟、显存副本和独立性 |
| 减少积分步数 | 氢质量重分配（HMR）配合约束。[OpenMM 7 表 2](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1005659) 中 Titan X 上 DHFR 从 2 fs 的 367 增至 5 fs 的 706 ns/天，同时改为全共价键约束、氢质量 4 amu | 改变质量和约束会改变动力学。训练真实时间演化模型时应单列数据来源，复核动力学量后再纳入 |

**项目建议。** 小蛋白批量生成轨迹时，优先测每张卡每天产出的合格轨迹总时长，同时报告每条连续轨迹时长。研究单条长轨迹时，优先降低每步延迟。记录力场、水模型、精度、约束、步长、恒温器与写盘间隔，避免把不同生成协议的数据当成相同动力学条件。

<a id="links"></a>
## 7　如何复现与追溯

- [复现命令与口径](REPRODUCE.md) · [输入文件及校验值](data/v1/SHA256SUMS) · [离线验算脚本](tests/check.py)
- [七组运行结果](results/v1/runs.csv) · [分窗斜率](results/v1/windows.csv) · [GROMACS 计时](results/v1/gmx2.txt) · [OpenMM 采样](results/v1/sampling.csv) · [分组计时原始数据](results/v1/groups.json) · [内存分配](results/v1/heap.csv)
- [原始文献、图表位置和软件手册索引](sources/README.md)。核心对照来自 [OpenMM 7](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1005659)、[GROMACS 异构并行](https://bpb-us-w1.wpmucdn.com/sites.usc.edu/dist/0/597/files/2020/12/Pall-GROMACS-GPU-JCP20.pdf)、[GPU 节点优化](https://www.mpinat.mpg.de/634401/Kutzner_2019_JCC.pdf)、[邻居表伪影](https://pmc.ncbi.nlm.nih.gov/articles/PMC10720336/) 和 [约束收敛](https://pure.rug.nl/ws/portalfiles/portal/180621589/acs.jpcb.1c03665.pdf)。
