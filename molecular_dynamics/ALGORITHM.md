# 自研经典分子动力学算法｜先减少每步力计算，再验证能否降低更新频率

本项目在 OpenMM 上研发经典分子动力学（MD）求解算法。[主流引擎对标与建库评估](database/README.md)汇总 V12 的适用范围和下一轮实验。保留现有力场和 2 fs 时间步，让每次计算力时用更少的运算得到可核验的结果。在本项目固定的 M2 Pro 单精度 Villin 体系上，[V13](gpu/diagnosis/V13.md)沿用 V12 积分与约束，调整水分子排列后减少 17.45% 的 20 ps 进程时间。[V14](gpu/diagnosis/V14.md#math)以两个带符号的 32 位数组保持原定点电荷和，降低 PME 排序频率。[V16](gpu/diagnosis/V16.md#algorithm)将逐项定点化后的电荷先按目标格点在工作组内合并，连续 96 步的诊断中全局原子加法减少 79.07%。[V15](gpu/diagnosis/V15.md#math)在同一次求力中复用四阶样条系数，保持五阶权重和导数的计算顺序。需要检查点时沿用 [V10F](gpu/diagnosis/ENERGY.md)。V10F 沿用 [V2 运动预测与按需排序](gpu/diagnosis/MOTION.md)和 V9 静电，修正每步约束及速度更新。[V7 建表时选择整轮静电公式](gpu/diagnosis/ROUND_MASK.md)能提前确定 61.79% 的非空普通轮次全在远区。两种实现各测 20 个种子，均慢于 V2。[V8 全区间联合拟合](gpu/diagnosis/JOINT.md)在 30 个种子中有 28 个比 V2 快，耗时降低约 2%。最初两条 1 ns 的平均漂移增加 1.73%。[V9 按设备读数优化系数](gpu/diagnosis/FINITE.md)降低了力因子均方根误差，保留约 2% 的加速，五种子漂移未稳定下降。

截至 2026 年 12 月 28 日（UTC+8），[V5 的 8 次公式](gpu/diagnosis/STEP_MATH.md)已经接入 M2 Pro 的完整模拟。**逐对分段未能稳定提速，当时保留 V2 作为对照。** 两条 1 ns 的平均能量漂移从 +110.04 变为 +111.01 kJ/(mol·ns)，两个种子的变化方向相反。[V6 对照与原始数据](gpu/diagnosis/SPLIT.md)

[研发边界](#scope) · [与现有方法比较](#compare) · [每步算什么](#step) · [数学问题](#questions) · [实验决策](#test) · [来源](#sources)

<a id="scope"></a>
## 1　我们自己要做哪一层

| 层次 | 目前采用的方法 | 自研范围 |
|---|---|---|
| 物理模型决定原子怎么相互作用 | 蛋白用 Amber99SB，水用 TIP3P，保留拓扑排除、约束和周期边界 | 第一阶段固定这些条件。改变势能函数或训练神经网络势，需另立模型验证任务 |
| 数值算法决定如何得到力和轨迹 | OpenMM 的 Verlet 积分、粒子网格 Ewald 长程静电法（PME）、刚性水约束求解器 SETTLE | 主攻运动范围估计、按组选择公式、力与势能一致性、约束误差控制 |
| GPU 实现决定这些算法的实际成本 | OpenMM 8.6.1 OpenCL 单精度插件 | 在设备上检查越界、生成索引和执行力内核，分别测局部成本与进程总时间 |

固定坐标时，模型给出势能 U，力由 Fᵢ = −∇ᵢU 决定。速度预测只用来判断哪些计算可以省去。预测错了就要在这一步算力前恢复候选。第一阶段交付物是可开关的求解模块、正确性检查和基准数据。当前没有训练新的势能模型，也没有独立实现整个模拟引擎。[体系与参数](README.md#scope) · [实际运行代码](gpu/src/run.py)

<a id="compare"></a>
## 2　与已有工作相比，哪些差异值得继续研究

| 已有方法 | 我们做了什么或准备验证什么 | 证据边界 |
|---|---|---|
| [GROMACS 的粒子簇、双层表和滚动裁剪](https://arxiv.org/pdf/2006.09167) | V2 按速度移动每个原子的预测球心，区分氢与其他原子的活动半径。每步先查越界，仅重建时排序 | [6 轮 10 ps 配对](gpu/diagnosis/MOTION.md#speed)相对原始 OpenMM 进程耗时中位降幅 11.36%，相对 V1 降 6.97%。已有按需排序时，加运动预测后进程耗时再降 1.85% |
| [Thaler 与 Keller，IPDPS 2026](https://arxiv.org/abs/2602.19873)用空间填充曲线和簇编号差分压缩列表 | V3、V4 保留既有原子顺序，按两个端点的运动等级索引待激活的相互作用，另做了块标记版本 | [逐对索引](gpu/diagnosis/COMPRESSION.md#codec)最多缩小 49.04%，维护变慢。[块标记版](gpu/diagnosis/COMPRESSION.md#timing)两批进程耗时中位增加 2.38% 和 1.59%，两者是不同实验 |
| [OpenMM 的实空间静电](https://docs.openmm.org/latest/userguide/theory/02_standard_forces.html)和[项目已有双链近似](gpu/README.md#transfer) | 本次提出把运动范围的用途从“整组能否跳过”扩展到“这一整组最低需要几次多项式”。不用保存上一步的逐对力 | [V7 实机验证](gpu/diagnosis/ROUND_MASK.md#history)发现，未确认轮次统一用长公式时，同一距离的力会依赖建表历史。保留逐对判断能避免这个问题，但耗时增加 |
| OpenMM 刚性水约束 | 约束后按质量补回共同平移，尽量消除单精度内部冲量残差 | [V1 两个种子各 1 ns](gpu/README.md#stability)的平均漂移从 +647.10 降到 +113.50 kJ/(mol·ns)。[V2](gpu/diagnosis/MOTION.md#accuracy)仍有 +110.04，原因未完全分离 |

**已测试的算法假设**是让同一个几何下界同时决定是否算、用哪种公式算、何时需要恢复。若它比每步重新判别更便宜，而且不引入依赖邻居表历史的力误差，就有独立的算法价值。速度预测、分段近似、压缩和多时间步都有既有研究。以上比较只说明项目差异，尚不足以主张首创或快于 GROMACS、IPDPS 论文实现。

<a id="step"></a>
## 3　每个时间步到底重复了哪些计算

一个时间步推进 2 fs。一个普通 GPU 块存放两组各 32 个原子，按 32 轮轮换搭配，每轮并行处理 32 个槽位。**时间步决定多久更新一次物理状态，块内轮次决定同一步要执行多少组计算。** 两者可以分别优化。

下表来自 [V2 的 1,000 步设备事件](gpu/diagnosis/results/v2/module.csv)，共 1,004 次直接力调用，含能量查询产生的额外工作。分母为记录到的 GPU 内核时间。用户最初关注的 66.35% 来自[较早的 V1](gpu/results/v1/module.csv)，V2 短程力与邻居表合计为 62.17%。

| 每步执行的任务 | μs/积分步 | 占比 | 可研究的重复计算 |
|---|---:|---:|---|
| 短程直接力 | 316.22 | 45.96% | 最小镜像距离、倒距离、静电、Lennard-Jones 排斥与色散、力累加 |
| 邻居表 | 111.59 | 16.22% | 每次检查有效性，1,004 次只重建 145 次。可复用几何界 |
| PME 网格与变换 | 165.01 | 23.98% | 电荷分配、快速傅里叶变换、网格求解和力插值。可单独考察更新频率 |
| 键合、约束、积分与其余项 | 95.28 | 13.85% | 每步更新位置、速度和约束，重点跟踪有限精度引起的长期误差 |

积分需要当前力。现有代码已经将额外的势能求值放在查询路径，正式计时每 250 步查询一次。[代码](gpu/src/generate.py) · [重建与调用次数](gpu/diagnosis/MOTION.md#speed)。若其他成本完全不变，仅靠直接力让内核总时间降低 5%，直接力本身就要省约 10.9%。真实进程还包括启动和同步，不能用单个公式的运算量代替进程耗时。

<a id="questions"></a>
## 4　优先攻关哪五个数学问题

### ① 能否让远距离的一整轮只算 8 次多项式

对 1 nm 内的短程静电，近处变化快，较远处可在更窄区间拟合。先试 0.5 nm 分界。[当前回放](gpu/diagnosis/STEP_MATH.md#rounds)中，89.74% 的普通命中落在远段，75.31% 的非空轮次全部落在远段，57.40% 可以由建表时的距离加位移界提前确认。第三个数决定能否免去每步逐对分类。

[V6](gpu/diagnosis/SPLIT.md#implementation)按当前距离逐对选择。[V7](gpu/diagnosis/ROUND_MASK.md#speed)只在已确认全远的轮次省去判断，复测比逐对版慢 7.41%。若其余轮次统一使用长公式，仍慢 5.50%，而且在往返扫描的 225 个位置中有 14 处力不同。**几何下界足以确认短公式适用，却不能把其余轮次全部判为近区。**

### ② 能否让力与势能共用一个数学约束

把静电势写成常数乘以 U(r)/r，对应力的屏蔽因子必须满足 S = U − rU′。V2 对两者分别拟合。[V6 往返扫描](gpu/diagnosis/SPLIT.md#force)中相同位置的力与势能一致，但按连续多项式计算，0.5 nm 接点仍有 4.56×10⁻⁸ 的屏蔽因子跳变。只降低单点误差不能说明能量漂移会下降。[既有导数诊断](short_range/screening/ewald/src/consistency.py) · [本轮扫描](gpu/diagnosis/results/v5/scan.csv)

[V8](gpu/diagnosis/JOINT.md#math)用同一个指数因子乘两个多项式，在全区间联合约束势能、力、从势能求导得到的力和两种力之间的残差。7 次双链版把力屏蔽因子的常规算术从 27 次降到 18 次，另需一次原生指数求值。连续导数残差均方根降低约 63%，设备单精度下力因子均方根误差却增大约 13.5%。[两个种子的长期漂移](gpu/diagnosis/JOINT.md#drift)均略高于 V2。

[V9](gpu/diagnosis/FINITE.md#method)把指数偏移、融合乘加顺序和单精度系数一起搜索。改变指数的计算范围贡献了主要收益。设备力因子均方根误差比 V8 低 35.4%，但两个新旧样本组给出不同的漂移方向。在[五个匹配种子](gpu/diagnosis/FINITE.md#drift)上，V9 相对 V8 的平均斜率低 0.29%，新增三个种子却高 0.51%。

[V10 的 500 ps 分项实验](gpu/diagnosis/ENERGY.md#factor)固定了力公式。仅修正刚性水角冲量就把三种子平均漂移从 +111.07 降到 +24.75 kJ/(mol·ns)，用约束前后的位移差更新速度后降至 +19.29。首版在速度回写时使用 volatile，进程耗时反而增加。[V10F](gpu/diagnosis/ENERGY.md#speed)保留舍入后的位移乘积，合并不相交的约束计算。八种子各 1 ns 的平均漂移较 V9 降低 84.33%，20 ps 进程耗时比 V2 低 2.43%。

### ③ 每步都需要重新计算整个长程电场吗

[OpenMM 的 rRESPA 多时间步积分](https://docs.openmm.org/latest/api-python/generated/openmm.mtsintegrator.MTSIntegrator.html)允许不同力按不同频率更新。先用同一个积分器做全部 2 fs 的对照，再试短程 2 fs、倒空间 4 fs 的对称分裂。若 PME 全部成本恰好减半，算术上限约占记录内核时间的 11.99%。额外分组、约束、查询都会吃掉收益。

这项实验改变了积分方案。必须比较等长物理时间下的能量斜率、温度、约束和结构分布，单独排查[多时间步共振](https://www.sciencedirect.com/science/article/pii/S002199919895879X)。直接沿用旧力和对称分裂的更新方程不同。

### ④ 能否按运动范围局部更新，同时保持力累加顺序

[V2 的 256 个时间样本](gpu/diagnosis/results/v2/device.csv)中，普通槽位只有 19.92% 命中，但完全空的轮次仅占 10.94%。应研究如何把需要相同运算的原子对排到一起，同时保持两个端点各自的累加次序。用每个端点的先后关系建立有向图，最长依赖链给出轮数下界，再比较求解、搬移与同步成本。

[V3 对半分组](gpu/diagnosis/EXPERIMENTS.md#gpu)少执行 13.05% 的轮次，换种子后积分反而慢 0.17%。[V4 即便把所有延迟块免费处理](gpu/diagnosis/STEP_MATH.md#blocks)，在固定主表下也仅比 V2 少约 0.039% 的块。下一轮优先改块内算术与重建成本。

### ⑤ 能否定位剩余能量漂移是在哪一步产生的

逐步记录每个水分子约束前后的质量加权位移残差，以及约束冲量对质心速度的贡献。将约束精度、累加精度和时间步长分别改变，每次只动一项。以 1 fs 对照 2 fs，比较等长轨迹的分窗漂移。如果改进约束比改变力近似更有效，应优先改约束。[V10 分项实测](gpu/diagnosis/ENERGY.md#factor)已区分几种机制。[约束推导和对照](gpu/README.md#stability)

[V11 对照](gpu/diagnosis/ORIGIN.md#factor)显示，只改质心操作频率没有稳定降低漂移。把写回余量用于坐标更新和下一步约束，加上每 100 步处理一次质心，11 组 1 ns 的平均绝对漂移较 V10F 下降 54.56%，20 ps 进程耗时降低 1.26%。所有轨迹仍有负漂移。

[V12 逐步做功与分项实验](gpu/diagnosis/PRECISION.md#work)显示，补偿求力坐标可改善同帧精度，未稳定降低长期漂移。按最终半步速度推进并修正约束残差后，14 组平均绝对漂移比 V11 低 85.58%。20 ps 进程耗时比 V2 低 4.28%，与 V11 接近。下一步应单独检验水约束修正对正漂移的贡献，再换水模型和设备复测。

<a id="test"></a>
## 5　下一轮如何决定保留或淘汰

| 顺序 | 研发交付物 | 验收与停止条件 |
|---|---|---|
| 第一轮，固定积分器 | V2、全区间单一近似、联合约束力和势能导数的近似 | 两种种子逐帧穷举普通对与特殊块，漏算、重复、误分到适用域外均为零。另测越界、跨盒、重排和接点 |
| 第二轮，同坐标验证 | 与双精度参考及 V2 的逐原子力、势能、净力和接点误差表 | 分开比较均方与最大误差。若超出预先由 V2 重复测量确定的容差，先修正公式。按相同坐标强制重建，检查力是否依赖列表历史 |
| 第三轮，完整设备测试 | 建表、力内核、积分与进程计时，分开报告 | 建议至少 8 轮随机交叉配对，换种子复测，报告配对中位降幅和区间。若区间含零，保留实验分支。通过后再用多个种子各跑 1 ns 验证漂移，并增加第二种规模 |
| 独立分支 | 2/2 fs 与 2/4 fs 的分裂积分测试 | 单独报告积分误差和收益，不与短程百分比相加。出现共振或稳定性退化时停用 |

以上为研发建议。V2 保留为速度对照，所有结论限于现有固定盒 Villin 测试。更换力场、截断、PME 参数、精度或硬件时，需要重新验证范围和性能。

<a id="sources"></a>
## 6　来源与历史入口

- 原始输入 [warm.gro](data/v1/warm.gro)、[topol.top](data/v1/topol.top) 与 [run.py](gpu/src/run.py)。[GPU 复测环境](gpu/REPRODUCE.md)。
- 项目各阶段的 [V1](gpu/README.md)、[V2](gpu/diagnosis/MOTION.md)、[V3](gpu/diagnosis/EXPERIMENTS.md)、[V4](gpu/diagnosis/COMPRESSION.md)、[V5 函数核验](gpu/diagnosis/STEP_MATH.md#files)、[V6 完整模拟](gpu/diagnosis/SPLIT.md#files)、[V7 整轮选择](gpu/diagnosis/ROUND_MASK.md#files)、[V8 联合拟合](gpu/diagnosis/JOINT.md#files)、[V9 有限精度](gpu/diagnosis/FINITE.md#files)、[V10 长期能量漂移](gpu/diagnosis/ENERGY.md#files)、[V11 坐标与质心](gpu/diagnosis/ORIGIN.md#files)、[V12 力坐标与积分误差](gpu/diagnosis/PRECISION.md#files)、[V13 分组](gpu/diagnosis/V13.md#files)、[V14 电荷分配](gpu/diagnosis/V14.md#files)、[V15 样条复用](gpu/diagnosis/V15.md#files)和 [V16 网格合并](gpu/diagnosis/V16.md#files)。
- Páll 等，[GROMACS 异构并行与动态裁剪，第 V 节](https://arxiv.org/abs/2006.09167)。Thaler 与 Keller，[IPDPS 2026，压缩邻居表，第 II.B 节](https://arxiv.org/abs/2602.19873)。
- OpenMM [标准力，第 19.6 节](https://docs.openmm.org/latest/userguide/theory/02_standard_forces.html)、[MTSIntegrator](https://docs.openmm.org/latest/api-python/generated/openmm.mtsintegrator.MTSIntegrator.html)。[Nonlinear Resonance Artifacts in Molecular Dynamics Simulations](https://www.sciencedirect.com/science/article/pii/S002199919895879X)。
