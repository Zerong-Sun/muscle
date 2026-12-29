# V12 对标与建库决策｜保留低漂移方案，先验证跨体系精度与有效产量

2026 年 12 月 29 日（UTC+8）。面向显式水、全原子经典 MD 数据库。V12 在 Villin 上比原生 OpenMM 单精度少用 [14.40% 的 10 ps 进程时间](v12/timing.csv)，比自研 V11 降低 [85.58% 的 1 ns 平均绝对漂移](../gpu/diagnosis/results/v12/means.csv)。两项基线不同。**没有证据表明它是最快、最准或最适合批量生产的引擎。** 建议先用成熟引擎产出小批可验收数据，V12 在同一批输入上并行对照。

[动态蛋白质研究进度](../../prd/dynamic_protein_progress.md) · [研究总计划](../../prd/dynamic_protein_generation.md) · [任务分工表](../../prd/dynamic_protein_tracks.csv)

[A1 盲测与反例](frontier/a1/README.md)已封存 8 道隐藏构象题、4 道对照题和 6 道路径题。[A2 数据与物理标签](frontier/a2/README.md)已核验 5,128 条记录，仅 735 个连续片段可使用段内时差。

[A3 实验约束](frontier/a3/README.md)的留出观测不支持统一赋权。[A4 分层评测](frontier/a4/README.md)在两域复现高置信度下误差上升，另有 4 道盲题触发近邻复核。

[B1 慢变量与状态边界](frontier/b1/README.md)复核 225 条轨迹，45 个条件均保留连续坐标。[实验过程与复算](frontier/b1/v2/RECORD.md)

[B2 协同开合与显式水复验](frontier/b2/README.md)保留 [12 个结构起点](frontier/b2/v2/results/2026-12-29_B2_002/supported.csv)。两轮模拟和显式水复验均观察到同组接触打开，尚未确认第二稳态。

[B3 未知终态搜索](frontier/b3/README.md)第四轮只改候选生成。开发题 h02 直接组确认 2/6，独立新题仍未确认，补充晶体对照 a05 出现告警。[逐次记录](frontier/b3/v4/results/2026-12-30/combined/discoveries.csv)含本轮 2,940 次新运行和 870 次历史基线。[局部取向交接表](frontier/b3/v2/atomic/results/2026-12-29/scores/handoff.csv)仅供复核，不提供占比、物理时间或全原子力标签。

[C4 直接求解与定向补样](frontier/c4/README.md)已完成合成验证。[C5 环境对照与独立复验](frontier/c5/README.md)显示，水构型会影响 Villin 在 0.2 ps 内的局部越界概率。两项研究均未确认真实状态的首达时间。

[D1 条件构象生成](frontier/d1/README.md)已完成独立留出与盲测。新接触误差升高，暂停扩库。[新增预算收益](frontier/d1/v2/transfer/README.md#budget)

[E1 GPU 单步与短任务](frontier/e1/README.md)已完成两轮。五域并行复现 20 对轨迹，含核验节时 24.87%，仅 2/10 批合格。Villin 两对 1 ns 合计节时 10.88%，漂移和集合误差未过关，保留 V16。

本次对[既有 GPU 数据](../gpu/diagnosis/PRECISION.md)重新分析，并在 OpenMM Reference 上用九帧归档坐标做了静电与坐标量化试验。关键发现是同一套粒子网格 Ewald（PME）参数会掩盖共同误差，低精度坐标还可能让力标签失配。另在 M2 Pro 上新增 36 次正式 GPU 短测和 3 次预热，未新增长轨迹。下文的外部倍数均为原作者报告，不能移作本项目收益。

[1 已证实的优势](#evidence) · [2 同行对标](#frontier) · [3 数学与实测](#math) · [4 数据质量](#labels) · [5 建库与成本](#scale) · [6 实验顺序](#plan) · [7 复核与来源](#sources)

<a id="evidence"></a>
## 1　哪些优势有实测支持

研发对象是 OpenMM 的数值算法和设备实现。力场仍是 Amber99SB 和刚性 TIP3P 水。原 GPU 验证限 8,867 原子的 Villin、M2 Pro、OpenMM 8.6.1、OpenCL 单精度、2 fs Verlet、定容无恒温器，V12 每 100 步去除全体系质心动量。它接近恒能量测试，不能直接代表恒温恒压生产。[运行参数](../gpu/src/run.py) · [质心与约束](../gpu/src/origin.py)

| 问题 | 已有证据 | 结论边界 |
|---|---|---|
| V12 减少了多少漂移 | [14 组各 1 ns](../gpu/diagnosis/results/v12/means.csv)的平均绝对能量斜率从 V11 的 7.738 降至 1.116 kJ/(mol·ns)，14 组都下降，降幅 85.58% | 12 条变为正漂移，有符号均值 +0.997，95% 重采样区间 +0.57 至 +1.40。只看后 500 ps，改善缩至 75.69%。14 个初速只覆盖一个体系 |
| V12 是否更快 | [两批各 12 组配对](../gpu/diagnosis/results/v12/timing.csv)，10 和 20 ps 相对 V2 的进程时间中位变化分别为 −3.34% 和 −4.28%。20 ps 相对 V11 为 −0.10%，95% 区间 −0.74% 至 +1.41% | 有证据快于 V2。未证明快于 V11，也未预设等效界限。原档没有同批原生 GPU OpenMM，不能把 [V2 的历史收益](../gpu/diagnosis/MOTION.md)叠加进去 |
| 力更准能否解释漂移 | [三种子消融](../gpu/diagnosis/PRECISION.md#drift)中，全部力读取补偿坐标使同参数力误差下降 83.81%，平均绝对漂移却从 7.74 变为 8.13，20 ps 耗时增加 8.83%。只用最终半步速度推进坐标降到 2.84，再修正约束降到 1.49 | 局部证据支持优先消除位移与速度不一致。不能据此排除不同来源的误差抵消，也不能断言读补偿坐标普遍有害 |
| 索引和调度还有价值吗 | [CPU 四线程](../short_range/screening/ordered/README.md)相对自研固定调度时间少 31.6%。[GPU V4](../gpu/diagnosis/COMPRESSION.md)无损索引最多缩小 49.04%，[V7](../gpu/diagnosis/ROUND_MASK.md)能识别 61.79% 的全远普通非空轮次 | CPU 数据未对标完整引擎。两种 GPU 方法都未稳定提速。调度、解码和线程空转要一起计时 |

### 重新核对构建后的同批 GPU 测试

**更正。** 旧插件未包含半步速度同步和额外约束修正，撤回此前的 13.44%。以下结果来自完整重编译后在相同顺序与初速上的复测，运行前复现了 V12 前 5 ps 的全部 11 个状态摘要。仅更正这批 GPU 计时，静态精度筛查与既有的 14 组长测保持不变。[作废原件](v12/invalid-plugin/README.md) · [预检](../gpu/diagnosis/results/v13/preflight.log)

**在本机这一组配置中，V12 确实快于原生 OpenMM 单精度。** 2026 年 12 月 29 日，12 个初速种子，每组 3 个独立进程，三种配置的六种顺序各跑两遍。每次 5,000 步，计入启动、初始化、每 250 步查询并写出能量和退出。每种配置另预热 250 步。所有正式结果保留。按组计算耗时相对变化后取中位数，按种子重采样 20,000 次给出 95% 分位区间。[原始计时](v12/gpu.csv) · [汇总](v12/timing.csv) · [原始能量及环境](v12/raw.zip)

| 配置 | 进程中位秒数 | 相对原生的配对变化 | 95% 区间 | 更快组数 |
|---|---:|---:|---:|---:|
| 原生 OpenMM，42×40×36 | 4.162 | 基准 | — | — |
| V12，42×40×36 | 3.565 | **−14.40%** | −14.89% 至 −14.28% | 12/12 |
| 原生仅换网格，54×50×45 | 4.331 | +3.97% | +3.58% 至 +4.36% | 0/12 |

单看积分循环，两组变化分别为 −15.61% 和 +4.23%。三组都用 1 nm 截断和相同 α。两套实现使用相同的[输入驱动](../gpu/src/run.py)，但 V12 改了[质心执行频率](../gpu/diagnosis/ORIGIN.md)、约束、积分和求力。这是整套配置的收益，未隔离某个公式。短测未计入生产轨迹、恢复和质检，也未比较原生混合精度或其他引擎的 GPU 速度。

**最有研究价值的是定位误差的证据链。** [V9](../gpu/diagnosis/FINITE.md)在设备上联合优化势能和导数，[V10F](../gpu/diagnosis/ENERGY.md)改约束与速度更新，[V11](../gpu/diagnosis/ORIGIN.md)保留位置写回余量，[V12](../gpu/diagnosis/PRECISION.md#work)把逐步做功、约束残差与配对长测对应起来。可以检验的创新假设是，在缺少高吞吐双精度的设备上，只对积分和约束中会积累系统偏差的运算补偿，能否在相同精度预算下获得更高吞吐。尚未证明优先权或跨设备优势。

<a id="frontier"></a>
## 2　主流引擎与近期工作已经做到什么

选择常见的生物分子 MD 软件作参照。未找到覆盖整个学界、统计口径一致的使用率排名。下表区分正式论文、预印本、软件文档与厂商测试。

| 对照 | 最相关的做法 | 下一步借鉴 |
|---|---|---|
| [GROMACS 2026.4](https://manual.gromacs.org/2026.4/reference-manual/algorithms/molecular-dynamics.html) | 按簇成表并动态裁剪。[SETTLE](https://manual.gromacs.org/2026.4/reference-manual/algorithms/constraint-algorithms.html) 已通过避免显式水分子质心计算来减小舍入影响 | 外层低频建表，内层分摊裁剪。测平移与盒长对漂移的影响。不能把分级表和水约束修正本身视为首创 |
| [OpenMM 混合精度](https://docs.openmm.org/7.5.0/developerguide/developer.html)、[AMBER SPFP](https://doi.org/10.1016/j.cpc.2012.09.022) | OpenMM 已有主坐标加修正数组，AMBER 已结合单精度与 64 位定点运算 | 与原生混合精度、定点累加分别对照。V12 的候选差异是补偿哪些运算、何时回写，以及如何证明有效 |
| [NAMD 3](https://www.ks.uiuc.edu/Research/namd/3.0/ug/node102.html)、[GROMACS GPU 常驻](https://manual.gromacs.org/2026.4/user-guide/mdrun-performance.html) | 让积分数据跨步留在 GPU，减少主机同步。GROMACS 支持 CUDA Graphs | 分开测无输出、能量查询、完整落盘。CUDA 专项放在 NVIDIA 平台，Apple 单独评估命令提交开销 |
| [Thaler 和 Keller，IPDPS 2026](https://arxiv.org/abs/2602.19873) | 空间填充曲线、粒子簇和差分编码，约 200 邻居仅需约 4 字节/粒子。对 GROMACS 的比较是邻域遍历 | 只有显存限制了并发数时才优先重启压缩研究。我们的 V4 没有移植完整空间布局 |
| [MINT32，JCIM 2026](https://pubmed.ncbi.nlm.nih.gov/41934384/) | 把周期盒映射到 32 位整数网格。作者在约 1.2 万至 9.1 万原子的三体系报告恒能量（NVE）漂移降低 5–10 倍，匹配分块后整数算术开销 0–5% | 这是坐标路线最直接的竞争方案。固定相同分块、积分和约束，比绝对斜率、位移误差和换盒开销。不同基线的降幅不能排名 |
| [ESP，Nature Communications 2026](https://pubmed.ncbi.nlm.nih.gov/42168174/) | 用长球面波函数重做静电分裂，缩减网格与通信。约千核、容差 10⁻³ 至 10⁻⁴ 下，作者报告静电约 3 倍、完整 MD 约 2.5 倍 | 把问题从每对少几次乘加扩展到需要多少近场对、多少网格点。此结果不能外推到单卡 |
| [NVIDIA cuPotential，厂商测试](https://developer.nvidia.com/blog/accelerate-molecular-dynamics-simulations-with-accurate-flexible-primitives-using-nvidia-cupotential) | 恒温恒压（NPT）下公开了约 2 到超过 3 倍的部分整套配置加速，使用 4 fs、氢质量重分配、混合精度，并替换非键力、积分器和压强控制器 | 在 CUDA 上应列为强基线。另报的 10 ns 漂移来自 2 fs 纯水，不应与蛋白速度数据绑定 |
| [ACEMD Engine，2026 年 12 月 9 日预印本，第 3 节和表 2–4](https://arxiv.org/html/2612.15283v1) | 按是否有 Lennard-Jones（LJ）项分配位移余量，短程库仑紧支撑，双交错网格联合拟合。L40S 上四个蛋白算例，4 fs、恒温恒容（NVT）、单精度，排除启动预热，速度为 OpenMM 8.4 的 3.8–4.4 倍、OpenMM 加 cuPotential 的 1.22–1.32 倍 | 先借鉴分类型余量、实际施加力回算和留出体系验证。该文 4 fs 混合精度 NVE 四个蛋白的漂移为 OpenMM 的 1.3–1.7 倍，最快路径还有恒压等限制。速度纪录不能代替精度验收 |

这里最值得对照的两个问题分别是 **MINT32 能否替代位置补偿**，以及 **ACEMD 的静电分裂能否与 V12 的积分改进互补**。用相同坐标和两套积分器做交叉试验，才能把两者分开。



<a id="math"></a>
## 3　怎样从数学上减少每步工作

### 先分清三种误差

同一坐标上，令 F₀ 是原参数的双精度参考，F★ 是加密网格、延长实空间截断后的参考。总差向量满足

```
F_GPU − F★ = (F_GPU − F₀) + (F₀ − F★)
```

**九帧合并后，V12 对 F₀ 的相对二范数误差为 1.047×10⁻⁵，对 F★ 为 8.730×10⁻⁵。** F₀ 本身对 F★ 已有 8.665×10⁻⁵。三者是向量范数，不能相减分摊比例。这表明只优化单精度舍入可能绕过了更大的静电离散误差。第三类问题是积分中的系统做功偏差，要另测长轨迹。[GPU 力与两种参考](v12/reference.csv) · [参考收敛检查](v12/pme.csv)

本次在 3 个初速、各第 1、250、500 步的 [V11 坐标](../gpu/diagnosis/results/v12/readings.npz)上，以 OpenMM 8.6.1 Reference 复现原参考力和能量，再只替换电荷项。Lennard-Jones（LJ，色散和排斥）截断保持 1 nm，其他项不变。F★ 的电荷截断 1.4 nm、分裂参数 α = 3.7 nm⁻¹、网格 108×100×90。再改为 1.5 nm、3.85 nm⁻¹ 和 128×120×108，两者相差 1.90×10⁻⁶。它是数值参考，仍有误差。总力分母包括成键力，和论文中去掉约束方向的力指标不能直接比较。

### 近场少算多少，远场付出多少

标准 Ewald 把 1/r 分为 erfc(αr)/r 与 erf(αr)/r。缩短静电截断 R 时增大 α 可以压低近场尾项，但远场变化更快，需要更细的网格。按真实周期距离排除 11,469 个例外对，九帧平均每帧有约 186 万个普通电荷对，只有 28.69 万个普通对同时有 LJ。**84.58% 的普通有效对只含电荷项**，适合尝试分类建表。这个比例不代表可省的指令数。[逐帧计数](v12/pairs.csv) · [拓扑](../data/v1/topol.top)

| 静电方案，距离单位 nm | 近场并集少算 | 网格点倍数 | 总力相对误差 | 势能误差标准差，kJ/mol |
|---|---:|---:|---:|---:|
| 原参数 1.00，42×40×36 | 0 | 1.00 | 8.665×10⁻⁵ | 0.0790 |
| 仅截断到 0.80 | 41.68% | 1.00 | 1.346×10⁻³ | 4.5860 |
| 0.80，α = 3.9043，64×60×50 | 41.68% | 3.17 | 5.794×10⁻⁵ | 0.1356 |
| 0.90，α = 3.5000，54×50×45 | 23.20% | 2.01 | 5.579×10⁻⁵ | 0.0617 |
| 0.90，α = 3.5556，54×50×45 | 23.20% | 2.01 | 5.500×10⁻⁵ | 0.0472 |

[55 行完整测量](v12/pme.csv)包括原参数、两个参考和三组不改截断的测试。49 组较短截断中，20 组的总力相对误差不高于原参数，加入最差帧相对误差和最大分量误差后剩 16 组，再加势能误差标准差和最大绝对误差后剩表末两组。筛选是看过数据后的探索，势能常数偏移会影响最后一项。九帧互相关联，不能作独立验证。这里只测原生 Ewald 公式，改 α 后需重新拟合 V9 系数并验证截断接点。[筛选脚本](v12/check.py)

### 哪些优化可能改变总耗时

从 [V12 的 1,000 步设备事件](../gpu/diagnosis/results/v12/module.csv)重新加总，直接空间占 45.81%，邻居表占 17.41%，PME 共 25.22%，约束占 2.34%。前两项合计 **63.22%**，早期 66.35% 不再是当前比例。[建表内核](../gpu/diagnosis/results/v12/kernel.csv)单次均值 83.72 μs、中位数 3.88 μs，应优先分析重建高峰。

按串行时间占比估算，某模块加速 s 倍，节省总时间比例约为 f(1−1/s)。直接空间快 20% 约省 7.63%，约束快一倍约省 1.17%。若近场并集少 23.20% 且直接力耗时等比例下降，约省 10.63% 的设备时间。其余成本不变时，PME 时间增加约 42% 就会吃掉收益。仅为敏感性估算，网格点数和时间没有固定比例，真实并发、掩码和内存流量会改变结果。

原生单精度上，仅为两组候选加密网格的[实测进程代价](v12/timing.csv)为 +3.97%。它与上面的设备占比估算分母不同，不能直接相减。两组候选都要求把电荷和 LJ 截断分开，还要处理掩码、建表与例外项。该实验仅隔离网格代价。后续 [V13 实机对照](../gpu/diagnosis/V13.md#speed)显示，保持旧排列的双截断没有提速，配合水分子重排才获得净加速。

1. **先做不改变公式的版本。** 对无 LJ 的电荷位点、含 LJ 的位点设不同的位移限额 δ。建表保留距离不超过 Rᵢⱼ + δᵢ + δⱼ 的对。每次求力前若位移超限就重建，基于三角不等式可排除漏对。对跨边界、变盒、舍入和例外对保留安全余量或直接回退。固定截断时，第一项收益来自减轻水氢触发的重建和省掉无用 LJ 运算，仍须计算所有有效库仑对。
2. **再做真正的近远场联合设计。** 先用上表两个点验证标准 PME 的代价，再对照 ESP 或交错网格。联合选截断、分裂函数、插值阶数、FFT 尺寸和实际舍入下的势能系数。力由同一个势能表达式求导，约束截断附近的力和势能连续性，保留自能、例外对和压力修正。固定盒可预计算网格影响函数，变盒后必须更新。按整步时间选择通过独立帧、做功与长测的方案。
3. **最后测试降低更新频率。** 将慢变远场放到可逆多时间步积分中，先测试近场 2 fs、远场 4 fs。理想情况下只省约一半 PME，即 12.61% 设备时间。需排查共振、扩散、温度分配和压力偏差。另立[氢质量重分配](https://pubmed.ncbi.nlm.nih.gov/26574392/)试验，避免同时改质量、步长和静电后无法归因。涉及动力学的数据保留物理质量对照。


<a id="labels"></a>
## 4　力标签数据库最容易丢掉什么

**同一坐标的存储精度可能比内核近似影响更大。** 在原 PME 参数下，把完整坐标按下表取整后，用相同双精度引擎重算势能与力，和取整前比较。没有再次施加约束。九帧共 239,409 个力分量。[逐项结果](v12/rounding.csv)

| 保存坐标的方式 | 总力相对二范数差 | 最大力分量差，kJ/(mol·nm) | 势能差标准差，kJ/mol |
|---|---:|---:|---:|
| 每分量转为 FP32 | 1.037×10⁻⁵ | 0.155 | 0.00424 |
| 0.000001 nm 间隔 | 5.084×10⁻⁵ | 0.940 | 0.0305 |
| 0.00001 nm 间隔 | 5.075×10⁻⁴ | 6.72 | 0.444 |
| 0.0001 nm 间隔 | 0.511% | 67.20 | 2.83 |
| 0.001 nm 间隔 | **5.119%** | 864.69 | 19.28 |

[GROMACS 压缩坐标默认精度参数为 1000](https://manual.gromacs.org/2026.4/user-guide/mdp-options.html)，[XTC 编码](https://manual.gromacs.org/2025.1/reference-manual/file-formats.html)通常对应 0.001 nm 的间隔。这里模拟的是量化间隔，未实测具体编解码器。取整会破坏刚性水几何，力差包含约束方向的分量。5.119% 衡量原力标签与保存坐标的失配，不能解释为构象统计偏差或训练损失。

- **结构检索层**可只保存对齐后的蛋白和低精度预览。记录对齐、周期边界处理和原子映射。先测试压缩前后接触、二面角与构象簇是否稳定。
- **力与能量标签层**保留未对齐的全体系状态、盒矢量、拓扑、参数和同一步的标签。优先用无损保存的实际求力坐标，从保存的数据回读后生成或核验标签。保留水和离子可复算显式溶剂力。只交付蛋白时需标明标签包含环境作用，同一蛋白几何可能对应不同溶剂力。标清原始势能力、约束投影力或约束冲量。
- **动力学层**记录坐标和半步速度对应的时间、质心处理、温压控制、质量和采样间隔。高频连续片段保留原始时序与周期跨盒信息。间隔很长的静态快照不能重建短时动力学。
- **续跑层**独立保存积分状态。当前 [V12 插件](../gpu/src/origin.py)主动拒绝创建和加载检查点，普通坐标上传还会清空余量。[现有长测记录](../gpu/diagnosis/src/trace_origin.py)主要是能量、误差和状态摘要，不能恢复完整轨迹。优先补齐位置余量、半步速度、逻辑原子编号、盒、步数、随机数及温压控制状态。故障注入后核对下一步、能量和分片边界，区分逐位重现和统计一致。

<a id="scale"></a>
## 5　大规模建库按什么指标调度

[ATLAS](https://pubmed.ncbi.nlm.nih.gov/37986215/)以三次 100 ns 重复研究蛋白柔性。[mdCATH](https://pubmed.ncbi.nlm.nih.gov/39609442/)覆盖 5,398 个结构域、五个温度和每温度五个重复。[DynoDB，2026](https://pubmed.ncbi.nlm.nih.gov/42380637/)聚焦 5–100 个氨基酸的小蛋白，配有功能注释和动力学分析。先查 [MDverse](https://mdverse.eu/) 及现有数据许可，形成缺口清单。优先补已有库缺少的同帧可复算力、不同起始构象和独立重复，而非无差别增加同源体系。

| 数据用途 | 主要验收指标 | 计算预算如何分配 |
|---|---|---|
| 近似平衡构象 | 每 GPU 小时的有效独立样本数，状态占比及误差区间 | 用多个平衡起点和独立重复。检查慢变量、各副本的状态覆盖与收敛，按缺口延长 |
| 跃迁与动力学 | 每 GPU 小时的可用连续时长、独立跃迁次数和速率不确定度 | 预留足够长的连续轨迹，保留无偏对照。不同温度、重启分支和自适应短轨迹不能直接拼成自然时间序列 |
| 能量、力监督训练 | 每 GPU 小时通过回读复算的多样构象数，按体系报告误差尾部 | 先广泛取样，对少量代表帧用严参考重标。若还原平衡分布，记录抽样概率和权重，保留未筛选样本 |

对平稳且已平衡的标量序列，可估算有效样本量 N_eff ≈ N / (1 + 2 Σρₖ)，其中 ρₖ 是相隔 k 帧的自相关，求和用稳定截断。分别看接触、二面角、慢态指标，不能只看能量。没有观察到跨态跃迁时要标记覆盖未知。统计区间以体系和独立重复为单位，不能把每帧当作独立实验。[采样与不确定度指南](https://pubmed.ncbi.nlm.nih.gov/30533602/)

**后续实测。** [V13 本地分片试验](../gpu/diagnosis/V13.md#batch)在 20 个初速上比较了五种运行方式。四条各 2 ps 的任务包含写盘、回读和力势复算。四进程并发比逐条启动相同 V13 少用 45.30% 的时间。60 次跨调度检查中，坐标、速度、力均逐位相同，势能最多差 0.0254 kJ/mol。仍需长任务、跨体系和远端存储实测。

**编排优先处理三个问题。**

1. 在 CPU 上流水化准备、质检、压缩与写入。按原子数、水比例、网格、协议和实测步时分桶，长任务优先派发。GPU 常驻 worker 复用编译结果，只对兼容拓扑复用上下文，重置所有状态。用有界队列限制积压，分开记录排队、构建、平衡、模拟、传输、写盘与重算耗时。
2. 每张卡实测 1、2、4、8 个副本，按**通过质检的总 ns/GPU 小时**选择并发度，同时记录尾部延迟、显存与失败率。[NVIDIA 的 MPS 测试](https://developer.nvidia.com/blog/maximizing-openmm-molecular-dynamics-throughput-with-nvidia-multi-process-service/)中，H100 上约 2.3 万原子的 DHFR 总吞吐超过单任务两倍。单条轨迹可能变慢，M2 Pro 不能使用 MPS。[FiuMD 2026 预印本](https://arxiv.org/abs/2611.20429)演示了不同大小体系合批，但对象是粗粒化神经网络势。全原子 PME 合批要先验证周期盒、网格和随机数互不串扰。
3. 每个任务用输入、协议版本、初态、种子和片段范围确定唯一身份。中间文件写完校验再登记，重试去重，保留失败原因和消耗。先按序列同源簇、结构家族和母结构划分训练与测试，同源体、重复轨迹及其派生帧跟随母体。质子化、缺失残基、配体参数、离子条件、力场版本和许可都要可追溯。单独统计难体系失败率，防止数据库只剩易跑样本。[FAIR 数据实践](https://pure.mpg.de/rest/items/item_3747994_1/component/file_3747995/content)

### 成本示例只用于确定数量级

假设 1 万个体系、各 3 次 100 ns，每 10 ps 存一帧，不含初态，共 3 ms、3 亿帧。若均为 8,867 原子，全体系 FP32 坐标裸数据 **31.92 TB**。若平均 5 万原子则是 **180 TB**，再存同精度力共 360 TB，不含索引、检查点、备份及压缩。两类任务可以共用元数据和状态标识，按需读取不同精度的分片。

[V12 的 20 ps 进程中位数](../gpu/diagnosis/results/v12/timing.csv)为 6.351 秒，机械折算约 272 ns/日，完成上述 3 ms 需约 11,026 个同类 GPU 日。短测试含启动、无完整轨迹写盘，不能据此采购或估算其他规模。另举假设，若某卡同桶总吞吐为 1,000 ns/日，有效利用率 75%，100 卡完美均衡则需 40 天。应分桶用实测有效吞吐替换，已包含的损耗不重复扣除。

```sh
python3 database/capacity.py
python3 database/capacity.py --atoms 50000 --fields 2 --rate 1000 --efficiency 0.75 --gpus 100
```

[容量计算器](capacity.py)的默认速率只代表 Villin 示例。实际预算按每桶的目标物理时长除以每卡有效速率后求和，另列 CPU、存储、网络和长期维护成本。


<a id="plan"></a>
## 6　下一轮按什么顺序验收

建议先用验证过的原生混合精度引擎做小规模生产对照，V12 暂用于固定体系连续研究。下表记录建议的验收顺序，V13 的后续执行进展见[分项实测](../gpu/diagnosis/V13.md)。每阶段同时归档失败、回退、精度与实际成本。

| 顺序 | 谁交付什么 | 进入下一阶段前检查什么 |
|---|---|---|
| 先定数据用途 | 数据负责人定义平衡、动力学或力标签的主目标。按链长、盒大小、水比例、电荷和约束类型选小、中、大三个规模，保留整类体系不参与调参 | 冻结力场、质子化、盐浓度、输入映射、采样频率、精度容差和拆分清单。保留纯水、含离子、不同形状盒及其他结构家族 |
| 先补工程能力 | 引擎开发解除[固定原子数、设备和网格](../gpu/src/run.py)等假设，建立不支持配置的原生回退。数据工程交付可中断续跑和可回读分片 | 主动中断一次，核对无漏帧、无重复、余量恢复、原子顺序、状态摘要和力标签。中断不可恢复或标签无法复算则不放量 |
| 建立强基准 | 性能负责人先在同一后端比原生、V12 与可用的混合精度。迁移 CUDA 后另比调优 GROMACS、OpenMM、cuPotential、ACEMD，具备许可时加入 AMBER，另测 NAMD | 分两榜。第一榜固定质量、2 fs、约束、截断、输出及实际质心频率。第二榜允许各自调优但限定物理可观测量与误差预算。按体系配对随机计时，分别记录冷启动、稳态、完整入库、能耗和失败重算 |
| 验证数学改动 | 算法开发依次交付分类位移余量、双截断、紧支撑分裂和整数坐标对照。一次只改一个因素 | 在未调参帧上穷举漏对、重复和重建历史。比较高精度总力、分项力、约束切向力、净力矩、势能差、数值导数、跨截断做功及压力张量。用短窗口位移反推实际施加力，防止只在查询时正确 |
| 放量前做独立长测 | 验证负责人建议每个代表体系先做至少 5 个独立初态的 1 ns 筛查，通过者扩到 10 ns，再按慢变量相关时间决定生产长度 | 单列无恒温器且关闭质心移除的能量斜率、残差和时步敏感性。恒温恒压时检查组分温度、体积、密度、结构分布、扩散和压力各向异性。用跨重复区间检验预设等效界限。未通过就保留对照引擎 |

[邻居表伪影研究](https://pubmed.ncbi.nlm.nih.gov/38035387/)显示，小的方向性压力误差可能在控压时积累成盒形变。恒温器也可能抵消系统增热。因此只检查温度、均方根偏差或总能量的一条斜率不足以验收。数值求解通过后，仍需按数据用途选独立的实验观测量检验力场和模型偏差。

<a id="sources"></a>
## 7　怎样复算，原件在哪里

在 `molecular_dynamics` 下执行。离线核验用 Python 和 NumPy，重新跑静态筛选还需 [requirements.txt](../requirements.txt) 中的 OpenMM 和对应 GROMACS 力场目录。原始探针先因读取盒向量时单位转换失败中止，修正后从头重跑，已生成的舍入表逐字节一致。保留[首批截断结果](v12/initial/pme.csv)、[首批计数](v12/initial/pairs.csv)和[中间扫描](v12/initial/sweep.csv)。筛选脚本会检查前两次结果仍包含在最终归档。

```sh
(cd database/v12 && shasum -a 256 -c SHA256SUMS)
python3 database/v12/check.py
python3 database/v12/timing.py | diff - database/v12/timing.csv

export GMX_INC=/opt/homebrew/share/gromacs/top
scratch=$(mktemp -d)
python3 database/v12/probe.py "$scratch"
python3 database/v12/check.py "$scratch"
```

[GPU 重跑](v12/gpu.py)须在[项目固定环境](../gpu/REPRODUCE.md)下新建临时目录。使用相同的 OpenMM 8.6.1 源码和插件构建，运行期间不与其他任务共享 GPU。以下命令不覆盖归档。

```sh
root=$PWD
scratch=$(mktemp -d)
export GMX_INC=/opt/homebrew/share/gromacs/top
(cd "$scratch" && sh "$root/gpu/src/prepare.sh" && python3 "$root/database/v12/gpu.py")
python3 database/v12/timing.py "$scratch"
```

**项目原件。** [PRECISION.md](../gpu/diagnosis/PRECISION.md) · [module.csv](../gpu/diagnosis/results/v12/module.csv) · [readings.npz](../gpu/diagnosis/results/v12/readings.npz) · [probe.py](v12/probe.py) · [pme.csv](v12/pme.csv) · [pairs.csv](v12/pairs.csv) · [reference.csv](v12/reference.csv) · [rounding.csv](v12/rounding.csv) · [gpu.csv](v12/gpu.csv) · [raw.zip](v12/raw.zip) · [timing.py](v12/timing.py) · [timing.csv](v12/timing.csv) · [SHA256SUMS](v12/SHA256SUMS)

**数值与性能来源。** [OpenMM 7](https://journals.plos.org/ploscompbiol/article?id=10.1371%2Fjournal.pcbi.1005659) · [SPFP](https://doi.org/10.1016/j.cpc.2012.09.022) · [SPFP 书目信息](https://api.crossref.org/works/10.1016/j.cpc.2012.09.022) · [GROMACS 2026.4](https://manual.gromacs.org/2026.4/reference-manual/algorithms/molecular-dynamics.html) · [NAMD 3](https://www.ks.uiuc.edu/Research/namd/3.0/ug/node102.html) · [IPDPS 压缩邻居表](https://arxiv.org/abs/2602.19873) · [MINT32](https://pubmed.ncbi.nlm.nih.gov/41934384/) · [ESP](https://pubmed.ncbi.nlm.nih.gov/42168174/) · [ACEMD Engine 预印本](https://arxiv.org/abs/2612.15283) · [cuPotential 测试](https://developer.nvidia.com/blog/accelerate-molecular-dynamics-simulations-with-accurate-flexible-primitives-using-nvidia-cupotential)

**建库与采样来源。** [ATLAS](https://pubmed.ncbi.nlm.nih.gov/37986215/) · [mdCATH](https://pubmed.ncbi.nlm.nih.gov/39609442/) · [DynoDB](https://pubmed.ncbi.nlm.nih.gov/42380637/) · [FiuMD 预印本](https://arxiv.org/abs/2611.20429) · [OpenMM MPS](https://developer.nvidia.com/blog/maximizing-openmm-molecular-dynamics-throughput-with-nvidia-multi-process-service/) · [采样质量](https://pubmed.ncbi.nlm.nih.gov/30533602/) · [邻居表伪影](https://pubmed.ncbi.nlm.nih.gov/38035387/) · [FAIR 实践](https://pure.mpg.de/rest/items/item_3747994_1/component/file_3747995/content)
