# 短程非键力拆解与实测：先优化邻居访问，再优化算术

在同一套 8,867 原子显式水蛋白上，OpenMM 直接读取邻居索引和排除掩码，固定构象下的完整直接力内核从 **10.317 降至 8.219 ms**。把改动编进独立 CPU 插件后，六轮 1 ps 模拟的进程耗时中位数从 **6.544 降至 5.797 秒，减少 11.4%**。八个相同构象的直接空间力和能量逐项一致。GROMACS 的主要发现是解析 Ewald 修正比查表更快，尽管其标称浮点运算更多。

这些结论来自 2026-12-27（UTC+8）的 Apple M2 Pro 双线程 CPU 实测。数据覆盖短程计算、整步积分和进程启动开销。长期数值漂移、GPU 性能和物理内存带宽仍需独立测量。

[有效相互作用组筛选专项实验](screening/README.md)进一步核查了筛选成本。距离分桶与动态裁剪相对直接索引版的配对耗时降幅中位数为 19.9%。三对 50 ps 轨迹提示需继续验证长期漂移。

[保序裁剪和纳秒级数值核验](screening/ordered/README.md)在相同的四线程固定调度下，将端到端耗时降低 31.6%，峰值常驻内存降低 5.7%。

[几何预裁剪与 SIMD 掩码压缩](screening/geometry/README.md)以保序版为基线，分批版在力循环中少做 20.86% 的完整距离判断。两种新实现各运行 1 ns，所有采样状态均与基线逐位一致。

[有效原子对算术与纳秒级核验](screening/arithmetic/README.md)以保序版为基线，改进 LJ 分支、Ewald 表读取和力归约。3 ps 端到端复测耗时下降 8.31%，1 ns 的 2,001 个采样点与保序版逐位一致。

[Ewald 实空间无查表近似](screening/ewald/README.md)以保序组合版为基线，混合版在 3 ps 复测中耗时下降 7.64%。同帧力和势能误差更小，单种子 1 ns 能量漂移高于基线。

[计时边界](#boundary) · [算法与算术](#math) · [OpenMM 分段耗时](#stages) · [访存](#memory) · [GROMACS 对照](#gmx) · [优化验证](#experiment) · [文献与优先级](#papers) · [复现与来源](#sources)

<a id="boundary"></a>
## 1　之前的 80% 究竟包含哪些计算

[上轮生产段基线](../README.md#time)中，GROMACS 的 Force 计时器占 84.1%，包含成键等工作。OpenMM 的 81.1% 是主线程处于直接空间非键调用路径的样本份额，包含等待工作线程的时间。两项都不能直接分给库仑力和 Lennard-Jones（LJ）力。

本轮用三种互补方法核对。以下所有表格分别给出其分母。

| 观测层次 | 测量内容 | 能回答的问题 |
|---|---|---|
| 真实模拟 | GROMACS 2025.1 每配置 4 次各 500 步。OpenMM 8.6.1 对照和优化插件各 6 次，每次 500 步 | 改动能否缩短真实的 1 ps 任务 |
| 运行中采样 | GROMACS 另跑 1,500 步，两个线程按 1 ms 目标间隔取栈，合计 25,990 个线程样本 | 多少执行时间落在 SIMD 内核和能识别的子函数 |
| 固定输入内核 | OpenMM 用同一个快照和同一份邻居表，按源码阶段分别编译。GROMACS 用官方纯水内核工具 | 哪种算术、访问方式或分支策略有优化价值 |

两套生产任务沿用 [warm.gro](../data/v1/warm.gro)、[Amber99SB/TIP3P 拓扑](../data/v1/topol.top)、2 fs、1 nm 截断、周期边界和 PME（粒子网格 Ewald）。邻居表重建、PME 的倒空间 FFT、约束及积分位于直接力循环之外。OpenMM 的固定输入测试从原始 GRO 坐标直接构表，未提前施加约束投影。它含排除对的倒空间修正，不含单列的 1–4 特殊作用、线程间最终合并和邻居表重建。见 [CPU 调度代码](https://raw.githubusercontent.com/openmm/openmm/b399af4725573963b46d6c1083fdcf7a37615857/platforms/cpu/src/CpuKernels.cpp) 和 [直接力工作线程](https://raw.githubusercontent.com/openmm/openmm/b399af4725573963b46d6c1083fdcf7a37615857/platforms/cpu/src/CpuNonbondedForce.cpp)。

<a id="math"></a>
## 2　从候选原子对到三维力，每步需要多少算术

短程内核遍历已建好的候选表。N 是原子数，K 是候选通道数，A 是通过整组筛选后实际执行算术的通道数，J 是执行 LJ 分支的通道数，X 是例外对数。一个 SIMD 通道表示一次并行的标量运算。通道虽被掩码屏蔽，仍可能参与向量指令。

设 Δ 为周期修正后的坐标差，s = Δ·Δ，u = 1/√s，r = su，t = (σᵢⱼu)⁶。力的形式可写成

```text
LJ 标量      L = 4εᵢⱼ t (12t − 6)
静电标量    C = k qᵢ qⱼ u [erfc(αr) + 2αr exp(−α²r²)/√π]
成对力      Fᵢⱼ = Δ (L + C) u²
累加        Fᵢ += Fᵢⱼ，Fⱼ −= Fᵢⱼ
```

上式给出普通未排除对的数学目标。实空间静电包含 Ewald 屏蔽函数。OpenMM CPU 对屏蔽因子做线性插值，GROMACS 的本机默认路径用解析近似。两者均复用距离，不需要给每一对单独调用通用幂函数或精确 erfc。

| 内核步骤 | 标量等价工作量 | 规模 |
|---|---|---|
| 取邻居编号和排除位 | 整数寻址、位运算、循环控制 | O(K) |
| 周期映射 | 正交盒按粒子映射时每个空间分量约 5 次加减乘和一次向下取整，可在块内复用。无需跨界时跳过 | 最多 O(K) |
| 距离平方 | 三个减法、三个乘法、两个加法，共 **8 FLOP/候选对** | O(K) |
| 截断、排除与整组跳过 | 比较、掩码合并、判断是否存在有效通道 | O(K) |
| 逆距离 | NEON 一条四路倒平方根估计、两轮修正，再乘 s 得 r | O(A) |
| LJ 参数混合与求值 | 预存 σ/2 与 2√ε。混合 2 次，生成 t 约 4 次，生成 L 约 4 次，合计约 **10 FLOP/执行通道** | O(J) |
| Ewald 实空间修正 | OpenMM 表坐标和插值约 6 次浮点算术，另有取整、限幅、索引转换与取表。电荷乘积及合入约 4 次 | O(A) |
| 投影、累加与写回 | u² 及缩放 2 次，三维投影 3 次，双端累加约 6 次。向量还需水平归约 | O(A) |
| 例外与能量 | 排除修正可能另算 erf 和 exp。请求势能时再求 LJ 能量、静电势与归约 | O(X) 加按需 O(A) |

按一次加、减、乘各计 1 FLOP，融合乘加计 2。表内是便于比较的算术模型，特殊指令、整数寻址、分支、缓存未命中不折算成固定 FLOP。以本次 OpenMM 快照为例，仅坐标差和距离平方就有 4,819,140 × 8 ≈ **3,855 万次**标量等价运算。依据见 [OpenMM SIMD 循环第 191–328 行](https://raw.githubusercontent.com/openmm/openmm/b399af4725573963b46d6c1083fdcf7a37615857/platforms/cpu/include/CpuNonbondedForceFvec.h)、[NEON 实现](https://raw.githubusercontent.com/openmm/openmm/b399af4725573963b46d6c1083fdcf7a37615857/openmmapi/include/openmm/internal/vectorize_neon.h)、[GROMACS 内循环](https://raw.githubusercontent.com/gromacs/gromacs/v2025.1/src/gromacs/nbnxm/simd_kernel_inner.h)。

在固定密度、截断和有界局部连通度条件下，K 近似正比于 Nρ(r截止+缓冲)³，通常单次计算 O(N)，主要数据结构 O(N+K)。固定线程数时，多份力缓冲也随 N 线性增长。若每线程各存全量力，显式写出为 O(TN)。极端聚集或全对计算可退化到 O(N²)。若每隔 L 步重建，分箱构表成本还要加上均摊 O((N+K)/L)。

<a id="stages"></a>
## 3　OpenMM 哪些操作最花时间

**最值得检查的是从邻居读取到筛选的整段代码。** 使用 OpenMM 安装包内原版 C++ 模板生成分段版本，复用原版邻居表、调度与排除修正。每轮随机安排各版本，先热身再连续调用 8 次，测 21 轮。表中“累计”是运行到该位置就停止的版本耗时。“新增”取同轮前后两个版本之差的中位数，方括号给出差值的第 25、75 百分位。单位均为每次直接力调用的毫秒。

| 运行到的步骤 | 累计 ms | 新增 ms [四分位区间] |
|---|---:|---:|
| 调度及共同排除修正 | 0.110 | 0.110 [0.108, 0.113] |
| 块遍历与读取邻居编号 | 1.681 | 1.567 [1.536, 1.594] |
| 加载邻居坐标与电荷 | 1.672 | 0.019 [−0.049, 0.044] |
| 周期映射 | 1.701 | 0.008 [−0.049, 0.049] |
| 坐标差与距离平方 | 1.908 | 0.226 [0.179, 0.252] |
| 生成截断与排除掩码 | 2.690 | 0.819 [0.749, 0.889] |
| 判断整组是否跳过，保留通过组的距离 | 7.974 | 5.237 [5.131, 5.333] |
| 倒平方根修正与距离恢复 | 8.006 | −0.002 [−0.088, 0.173] |
| LJ 力 | 8.714 | 0.766 [0.689, 0.817] |
| 静电插值、合力与尺度变换 | 9.622 | 0.855 [0.752, 1.078] |
| 三维投影和 i 侧块累加 | 9.999 | 0.388 [0.236, 0.577] |
| j 侧归约、读改写，完整版本 | **10.317** | 0.347 [0.195, 0.383] |

[原始计时](results/v1/times.csv) · [分段统计](results/v1/stages.csv) · [生成逻辑](src/prepare.py) · [C++ 驱动](src/kernel.cpp)

**怎样读 5.237 ms。** 掩码版本让编译器保留每组掩码，下一版本开始根据掩码改变控制流，只保留通过组的距离。差值同时受到分支、寄存器存活、编译器排程和流水线重叠影响。没有硬件分支预测计数，不能把它归为纯分支误预测时间。负的小差值也说明相应成本无法单独分辨。各阶段中位差不可当作精确占比相加。

另做完整内核的反向对照。只移除 LJ 计算时为 9.539 ms，减少 7.55%。只移除直接空间库仑主项时为 9.238 ms，减少 10.46%。额外请求能量时为 11.432 ms，增加 10.81%。移除物理项仅用于定位开销。原安装包插件在同一驱动下为 9.976 ms，重编译完整模板相对它慢约 3.4%，因此所有优化都与相同编译条件下的对照比较。[分位数和对照关系](results/v1/quantiles.csv)

<a id="memory"></a>
## 4　访存压力来自哪里

OpenMM 的本次 CPU 路径按 **4 个 i 原子对 1 个 j 邻居**计算。1.25 nm 的外层列表服务于 1.00 nm 的力截断。只有 38.60% 的候选通道真正有效。有效通道之外的工作为数据复用和减少重建付出了代价。

| 每次固定快照调用 | 实测数量 | 含义 |
|---|---:|---|
| i 块 | 2,217 | 末块有填充 |
| 候选四元组 | 1,204,785 | 共 4,819,140 个候选通道 |
| 至少一条通道有效 | 652,599 | 通过 54.17%，其余整组跳过 |
| 通过组的实际有效原子对 | 1,860,080 | 执行算术的通道中 71.26% 有效 |
| 进入 LJ 分支的组 | 248,718 | 其内 287,100 对的两端 LJ 参数非零，占该分支通道 28.86% |

[逐块计数](results/v1/blocks.csv)来自独立插桩运行。另用[双精度全对枚举](src/count_pairs.py)检查最小镜像、截断和全部 11,469 个例外对，两项[有效对数完全一致](results/v1/pair_check.txt)。整组统计只描述该快照。

### OpenMM 的主要数组每次被访问多少字节

下表将实测事件数乘以源代码访问宽度。按数组有效载荷记账，XYZQ 合并一次，未对重复表达式二次记账。单次调用只计算力，浮点数为 4 字节。

| 数组 | 访问模型 | 累计 MiB |
|---|---|---:|
| j 索引与排除掩码 | 4+2 B × 候选组 | 6.89 |
| j 坐标电荷 XYZQ | 16 B × 候选组 | 18.38 |
| ε 与 σ | 4 B × 通过组，另 4 B × LJ 组 | 3.44 |
| Ewald 屏蔽因子表 | 4 个地址各读取 16 B × 通过组 | 39.83 |
| j 侧力数组 | 每通过组读取和写回各 16 B | 19.92 |
| i 侧力数组 | 每块 4 个原子各读写 16 B | 0.27 |
| **上述项目合计** | **93,043,818 字节** | **88.73** |

[逐项字节数](results/v1/bytes.csv) · [内存计算脚本](src/summarize.py) · [插值表构造](https://raw.githubusercontent.com/openmm/openmm/b399af4725573963b46d6c1083fdcf7a37615857/platforms/cpu/src/CpuNonbondedForce.cpp) · [NEON gatherVecPair](https://raw.githubusercontent.com/openmm/openmm/b399af4725573963b46d6c1083fdcf7a37615857/openmmapi/include/openmm/internal/vectorize_neon.h)

屏蔽因子表只有 2,052 个 float，约 8 KiB。每条通道插值只用相邻两项，但该 NEON 实现加载四项再转置。即使反复访问约 39.83 MiB，也很可能重复命中缓存。表中未计块准备、例外修正、寄存器溢出到栈上的访问、缓存行填充和写分配。**88.73 MiB 是选定数组的逻辑访问量，无法用它推断 DRAM 带宽或峰值内存。**

### GROMACS 的 4×4 分块怎样摊薄访存

SIMD4xM 在本机把 4 个 i 原子与 4 个 j 原子组成 16 条通道。以启用 LJ 和静电的单精度块为例，固定 i 块并复用其参数，j 侧三维坐标 48 B、电荷 16 B、两组 LJ 参数 32 B、三维力读写 96 B，合计 192 B，约 **12 B/候选通道**。仅静电约 10 B。这里忽略索引、掩码、i 侧摊销、查表和缓存行为，不能直接与 OpenMM 的整次字节表比较。[分块设计图 1](https://arxiv.org/pdf/1306.1737) · [GROMACS 2025.1 内循环](https://raw.githubusercontent.com/gromacs/gromacs/v2025.1/src/gromacs/nbnxm/simd_kernel_inner.h)

<a id="gmx"></a>
## 5　GROMACS 用更少 FLOP 查表，为什么反而更慢

### 真实蛋白模拟中的时间与调用路径

[双线程采样](results/v1/sample.csv)共 25,990 个线程样本。21,193 个落在短程 SIMD 调用树，占 **81.54%**。子函数按最深调用帧互斥归类。下表右列的分母仅为这 21,193 个样本。

| 可识别位置 | 样本 | 占内核 |
|---|---:|---:|
| SIMD 内核主体，包含内联代码 | 14,664 | 69.19% |
| CoulombCalculator | 5,670 | 26.75% |
| invsqrt | 843 | 3.98% |
| 单独可见的归约和 LJ 符号 | 16 | 0.08% |

[归因表](results/v1/profile.csv)不能分离所有指令。例如仅 5 个样本显示独立 LJ 符号，大量相关代码已编译进主体。按符号判断 LJ 只花 0.02% 会严重误导。更可靠的佐证是下方官方内核对照。

| 同一蛋白，500 步、501 次力调用 | 整个进程 s | mdrun 内部 s | Force s | 每次 Force ms |
|---|---:|---:|---:|---:|
| [4×4 SIMD，解析 Ewald](results/v1/analytic.txt) | 4.710 | 4.637 | 3.903 | 7.79 |
| [4×4 SIMD，查表修正](results/v1/table.txt) | 5.085 | 5.015 | 4.284 | 8.55 |
| [禁用 SIMD 内核，plain C 4×4](results/v1/scalar.txt) | 8.985 | 8.876 | 8.088 | 16.14 |

[四轮随机次序记录](results/v1/md.csv)取各列中位数。每次 Force 为该列秒数除以 501，仍含成键等工作。禁用 SIMD 内核会改变多处实现，整段 mdrun 时间约为基线的 1.91 倍。查表版比解析版的 Force 慢 9.76%，mdrun 慢 8.16%。

### 标称 FLOP 不等于处理器指令

GROMACS [nrnb.cpp 第 86–97 行](https://raw.githubusercontent.com/gromacs/gromacs/v2025.1/src/gromacs/gmxlib/nrnb.cpp)用固定权重乘内核计数。第一轮解析版每次力调用平均记账约 367 万通道、2.36 亿 FLOP。此处包含掩码通道，不能与真实有效原子对数等同。

| 每候选通道的记账 FLOP | 只算静电 | 静电与 LJ | 静电并求能 | 静电与 LJ 并求能 |
|---|---:|---:|---:|---:|
| 解析 Ewald | 61 | 66 | 84 | 107 |
| 表格修正 QSTab | 34 | 41 | 41 | 59 |

解析版将距离平方转换为屏蔽修正的自变量，计算向量化近似，再用融合乘加合并。查表版需要生成索引并访问相邻表项。向量算术能连续执行，依赖前序距离结果的分散读取则可能限制吞吐。这里观察到时间顺序与标称 FLOP 顺序相反。没有硬件缓存计数器，无法确定慢了多少来自缓存、寻址或编译器排程。[两种库仑实现](https://raw.githubusercontent.com/gromacs/gromacs/v2025.1/src/gromacs/nbnxm/simd_coulomb_functions.h)

### 官方纯水基准进一步分离能量和 LJ 路径

使用 [gmx nonbonded-benchmark](https://manual.gromacs.org/documentation/2025.1/onlinehelp/gmx-nonbonded-benchmark.html)，含 6,000 个原子的纯水体系，2 线程，1 nm 截断。每配置 9 轮，每轮预热 5 次、计时 30 次。此处只有内核，无积分或 PME 网格。[原始记录](results/v1/water.csv)

| 变体 | 中位 ms/次 | 相对基线 |
|---|---:|---:|
| SIMD 4×4、解析修正、Lorentz–Berthelot 混合、半块 LJ | 4.871 | 基线 |
| 对整个块计算 LJ | 5.599 | +14.95% |
| 同时计算势能 | 5.950 | +22.16% |
| SIMD 查表 | 5.317 | +9.15% |
| 非 SIMD 查表 | 10.125 | +107.86% |
| 几何混合 | 4.892 | +0.43% |
| 反应场代替 Ewald | 3.867 | −20.62% |

半块 LJ 利用许多水模型的氢原子无 LJ 作用这一特点。全块对照测的是多做这些通道的代价，不能推导全部 LJ 力占时。几何混合、反应场会改变物理模型或参数语义，只作为成本参照。每次都求能的开销也不能套用到偶尔记录能量的轨迹。

<a id="experiment"></a>
## 6　哪些改动在这台机器上确实有效

### 直接读取索引和排除掩码，端到端少用 11.4% 时间

原版 [CpuNeighborList.cpp 第 715–750 行](https://raw.githubusercontent.com/openmm/openmm/b399af4725573963b46d6c1083fdcf7a37615857/platforms/cpu/src/CpuNeighborList.cpp) 的迭代器同时支持稠密和稀疏列表。普通截断列表实际已有连续的邻居编号和排除掩码数组。实验版本在块外选定访问方式，在稀疏路径直接按偏移读取两组数组，保留稠密迭代器。物理公式、数据顺序、外层缓冲和截断均保持不变。改动见 [插件构建脚本](src/build_plugins.sh)。

| 观测 | 对照中位数 | 优化中位数 | 耗时变化 |
|---|---:|---:|---:|
| 固定构象直接力内核，21 轮 | 10.317 ms | 8.219 ms | −20.34% |
| 真实 1 ps 循环，含能量查询，6 轮 | 6.232 s | 5.480 s | −12.07% |
| 真实 1 ps 进程，含启动与建系，6 轮 | 6.544 s | 5.797 s | **−11.41%** |

[端到端原始数据](results/v1/ab/runs.csv)中，按轮交替先运行哪一个版本，每轮优化版均更快。两套插件来自相同 OpenMM 提交和 Apple Clang 17 编译参数。固定构象内核使用编译期稀疏路径，插件保留运行期稠密回退。两者的收益不用彼此换算。

[八帧核对](results/v1/ab/check.csv)使用对照轨迹第 0、20、…、140 步的相同坐标，单线程分别计算两版直接空间力和能量。相对力二范数误差、最大力分量差与能量差均为 0。双线程 1 ps 轨迹末能有差异，未做长期无偏性验证。实验插件只在临时目录加载，没有替换本机安装。

### 查表读取减半收益有限，删掉整组跳过反而更慢

另一组[独立编译的 21 轮对照](results/v1/extra.csv)单独验证了两项更激进的改动，以下只在该组内部比较。

| 已采用直接索引的版本 | ms/次 | 相对索引基线 |
|---|---:|---:|
| 索引基线 | 8.154 | 基线 |
| 四个 128 位表读取改为四个 64 位读取，再重排 | 8.024 | −1.59% |
| 取消整组跳过，屏蔽无效距离后统一计算 | 8.326 | +2.12% |
| 两项一起应用 | 8.154 | 约 0% |

[改动生成脚本](src/extra.py)和[单帧力检查](results/v1/extra_check.csv)均已归档。窄读取让每组的表读取量从 64 B 降至 32 B。取消跳过则需处理原来全空的 552,186 组。这个对照直接说明，分段时间中的 5.237 ms 并不等于可以省去的时间。

<a id="papers"></a>
## 7　文献提供了哪些方法，还有哪些空间

| 优先级和环节 | 已有方法与实验证据 | 适用范围和下一步 |
|---|---|---|
| 1　邻居迭代 | 本轮直接索引已在 OpenMM 的实际 MD 路径缩短进程时间 | 对比仅内联迭代器、链接时优化和直接索引，分清外部调用与数据布局各自的影响。加入稠密列表、三斜盒、不同线程数回归 |
| 2　减少无效候选 | [Páll、Hess 2013 图 1](https://arxiv.org/pdf/1306.1737)用 4×4 块复用载入数据。[Páll 等 2020](https://bpb-us-w1.wpmucdn.com/sites.usc.edu/dist/0/597/files/2020/12/Pall-GROMACS-GPU-JCP20.pdf)使用双层邻居表与动态裁剪。[Kutzner 等 2019 图 7](https://www.mpinat.mpg.de/634401/Kutzner_2019_JCC.pdf)报告特定版本与配置下整体提升 6%–9%，主要归于动态裁剪 | 本例全空组达 45.83%。优先试保留安全外表、按位移上界裁剪内表。将裁剪时间、漏对数、压力和漂移一起验收 |
| 3　水与非零 LJ 分组 | [GROMACS 官方基准](https://manual.gromacs.org/documentation/2025.1/onlinehelp/gmx-nonbonded-benchmark.html)支持半块 LJ。本机 OpenMM 进入 LJ 分支的通道仅 28.86% 真正需要 LJ | 试按零 ε 和非零 ε 分块，监测空间局部性、组数和分支分布，避免参数分组抵消空间排序收益 |
| 4　解析近似与加载宽度 | GROMACS 解析版胜过查表。OpenMM 窄读取仅节省约 1.6% | 在相同误差限下比较向量有理近似、表插值和内联。检查近距离、截断附近和排除对修正，分别测试力与能量 |
| 5　GPU 分块和负载均衡 | [Eastman、Pande 2010](https://pmc.ncbi.nlm.nih.gov/articles/PMC2841709/)在 GPU 使用 32×32 分块、包围盒筛选及空间排序。[Alekseenko 等 2024 图 2](https://cug.org/proceedings/cug2024_proceedings/includes/files/pap149s2-file1.pdf)讨论裁剪后按列表长度排序，估计小体系短程内核可缩短 10%–25% | GPU 应独立测线程束分歧、带宽、占用率和排序成本。论文估计仅针对相关 GPU 短程内核 |
| 6　力归约与写回 | [Páll 等 2020](https://bpb-us-w1.wpmucdn.com/sites.usc.edu/dist/0/597/files/2020/12/Pall-GROMACS-GPU-JCP20.pdf)讨论线程局部缓冲与归约。双端作用力复用可少算一遍原子对 | 比较按块归约、线程私有缓冲和原子加法，记录额外内存、同步及归约顺序对数值的影响 |

**验证顺序。** 先扩大已验证的索引优化测试范围。随后保持外表和精度不变，比较不同内层裁剪策略，记录每步候选数、有效率、重建频率和整段耗时。对入选版本做多初态、相同物理时长的 NVE 对照，比较每条轨迹的漂移斜率及压力张量。仅在这些检查通过后，才评估可用于训练数据生产的长轨迹吞吐。

<a id="sources"></a>
## 8　复现、数据和原文

- [复现与验算](REPRODUCE.md) · [测试脚本入口](src/reproduce.sh) · [全部分位数和对照](results/v1/quantiles.csv) · [原项目基线](../README.md)
- GROMACS 2025.1 的源码与手册包括 [simd_kernel_inner.h](https://raw.githubusercontent.com/gromacs/gromacs/v2025.1/src/gromacs/nbnxm/simd_kernel_inner.h)、[simd_coulomb_functions.h](https://raw.githubusercontent.com/gromacs/gromacs/v2025.1/src/gromacs/nbnxm/simd_coulomb_functions.h)、[nrnb.cpp](https://raw.githubusercontent.com/gromacs/gromacs/v2025.1/src/gromacs/gmxlib/nrnb.cpp)、[nonbonded-benchmark](https://manual.gromacs.org/documentation/2025.1/onlinehelp/gmx-nonbonded-benchmark.html)。
- OpenMM 源码固定到 b399af4，使用 [CpuKernels.cpp](https://raw.githubusercontent.com/openmm/openmm/b399af4725573963b46d6c1083fdcf7a37615857/platforms/cpu/src/CpuKernels.cpp)、[CpuNeighborList.cpp](https://raw.githubusercontent.com/openmm/openmm/b399af4725573963b46d6c1083fdcf7a37615857/platforms/cpu/src/CpuNeighborList.cpp)、[CpuNonbondedForce.cpp](https://raw.githubusercontent.com/openmm/openmm/b399af4725573963b46d6c1083fdcf7a37615857/platforms/cpu/src/CpuNonbondedForce.cpp)、[CpuNonbondedForceFvec.h](https://raw.githubusercontent.com/openmm/openmm/b399af4725573963b46d6c1083fdcf7a37615857/platforms/cpu/include/CpuNonbondedForceFvec.h) 和 [vectorize_neon.h](https://raw.githubusercontent.com/openmm/openmm/b399af4725573963b46d6c1083fdcf7a37615857/openmmapi/include/openmm/internal/vectorize_neon.h)。
- 方法论文包括 [Efficient Nonbonded Interactions，2010](https://pmc.ncbi.nlm.nih.gov/articles/PMC2841709/)、[A flexible algorithm for calculating pair interactions，2013](https://arxiv.org/pdf/1306.1737)、[More Bang for Your Buck，2019](https://www.mpinat.mpg.de/634401/Kutzner_2019_JCC.pdf)、[Heterogeneous parallelization and acceleration，2020](https://bpb-us-w1.wpmucdn.com/sites.usc.edu/dist/0/597/files/2020/12/Pall-GROMACS-GPU-JCP20.pdf) 和 [GROMACS on AMD GPU-Based HPC Platforms，2024](https://cug.org/proceedings/cug2024_proceedings/includes/files/pap149s2-file1.pdf)。
