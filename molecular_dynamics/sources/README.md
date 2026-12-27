# 端到端模拟的公开证据与适用条件

截至 2026-12-27，以下原文可用于核对性能、数值误差与参数含义。优先使用论文正文表格和对照实验。软件手册用于解释实现，厂商资料用于解释调度机制。未在这些来源中找到两套引擎在同一体系、同一设备、统一分母下的完整模块显存表。本文的模块内存数据来自独立 CPU 采样。

[对照实验](#papers) · [实现与输入](#manuals) · [返回主报告](../README.md)

<a id="papers"></a>
## 哪些论文直接测了性能或稳定性

| 论文和原始链接 | 定位 | 可用于回答的问题 |
|---|---|---|
| Eastman 等，2017，[OpenMM 7: Rapid development of high performance algorithms for molecular dynamics](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1005659) | 表 2、4、5 与 Precision 段 | DHFR 显式水体系 23,558 原子。吞吐量与无温控能量漂移是两组实验。表 5 的误差是 10 个独立斜率的标准误。 |
| Kutzner 等，2019，[More Bang for Your Buck: Improved use of GPU Nodes for GROMACS 2018](https://www.mpinat.mpg.de/634401/Kutzner_2019_JCC.pdf) | 图 7 及讨论 | 同代硬件上比较版本和 PME 卸载。PME 在 CPU 时 2016 到 2018 提速 6%–9%，作者主要归因于动态裁剪。 |
| Páll 等，2020，[Heterogeneous parallelization and acceleration of molecular dynamics simulations in GROMACS](https://bpb-us-w1.wpmucdn.com/sites.usc.edu/dist/0/597/files/2020/12/Pall-GROMACS-GPU-JCP20.pdf) | 负载均衡段，§VI，图 9–11 和多 GPU 强扩展实验 | RNase、GluCl、膜蛋白、多 GPU 百万原子工作负载。区分单轨迹延迟与多轨迹吞吐。 |
| Thallmair 等，2021，[Nonconverged Constraints Cause Artificial Temperature Gradients in Lipid Bilayer Simulations](https://pure.rug.nl/ws/portalfiles/portal/180621589/acs.jpcb.1c03665.pdf) | 表 1，图 3，性能讨论 | Martini 膜中约束收敛、不同脂质温度和收紧 LINCS 的代价。温差不应直接套用到全原子蛋白。 |
| Kim 等，2023，[Neighbor List Artifacts in Molecular Dynamics Simulations](https://pmc.ncbi.nlm.nih.gov/articles/PMC10720336/) | 图 1、方法和压力张量分析 | 大型 Martini 膜在特定邻居表设置下产生压力偏差和形变。论文观察涉及特定版本与配置。 |

<a id="manuals"></a>
## 哪些文档解释算法和数据来源

- GROMACS 运行手册 [Getting good performance from mdrun](https://manual.gromacs.org/documentation/current/user-guide/mdrun-performance.html)，核对计时器、任务卸载、GPU 通信和分布式 FFT 的构建条件。
- GROMACS 理论手册 [Molecular dynamics](https://manual.gromacs.org/documentation/current/reference-manual/algorithms/molecular-dynamics.html)、[Constraint algorithms](https://manual.gromacs.org/documentation/current/reference-manual/algorithms/constraint-algorithms.html)、[Long range electrostatics](https://manual.gromacs.org/documentation/current/reference-manual/functions/long-range-electrostatics.html)，核对 Verlet 缓冲、LINCS、SETTLE 和 PME。手册链接会随版本更新，本地参数以归档日志为准。
- OpenMM 用户指南 [Platform-specific properties](https://docs.openmm.org/latest/userguide/library/04_platform_specifics.html) 和 [Integrators](https://docs.openmm.org/latest/userguide/theory/04_integrators.html)，核对 GPU 精度、UseCpuPme、确定性与 Verlet 速度的半步定义。
- NVIDIA 工程文章 [A Guide to CUDA Graphs in GROMACS 2023](https://developer.nvidia.com/blog/?p=63250)，说明减少每步 CPU 提交开销的条件。
- NVIDIA 工程测试，2025-06-04，[Maximizing OpenMM Molecular Dynamics Throughput with NVIDIA Multi-Process Service](https://developer.nvidia.com/blog/maximizing-openmm-molecular-dynamics-throughput-with-nvidia-multi-process-service/)，图 1–3 比较不同体系的多副本总吞吐。
- OpenMM [wrappers/python/openmm/app/data/test.pdb](https://github.com/openmm/openmm/blob/master/wrappers/python/openmm/app/data/test.pdb) 是示例输入的上游位置。实测读取 8.6.1 安装包中的文件，经 [prepare.sh](../src/prepare.sh) 生成 [warm.gro](../data/v1/warm.gro) 和 [topol.top](../data/v1/topol.top)。[SHA256SUMS](../data/v1/SHA256SUMS) 固定了实际生产输入。
- macOS 本机手册 `man 1 sample`、`man 1 malloc_history`、`man 1 time` 分别说明时间采样、存活分配和资源峰值。[归因规则](../src/profile_summary.py) 和 [复算公式](../src/summarize.py) 固定了本文统计口径。
