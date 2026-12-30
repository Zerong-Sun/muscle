# Muscle｜蛋白质性质、设计评估与分子动力学

Muscle 研究环境变化如何影响蛋白质功能、评分能否改善设计选择，以及怎样降低分子动力学模拟的计算成本。各方向的代码、数据和复算入口按项目组织。

[动态蛋白质研究进度](prd/dynamic_protein_progress.md) · [研究总计划](prd/dynamic_protein_generation.md) · [任务分工表](prd/dynamic_protein_tracks.csv) · [D2 至 D4、E2 至 E4 第二轮结果与复算](prd/dynamic_protein_progress/2026-12-30-d2-e4-v2.md)

[A1 盲测与反例](molecular_dynamics/database/frontier/a1/README.md)已封存 8 道隐藏构象题、4 道对照题和 6 道路径题。[A2 数据与物理标签](molecular_dynamics/database/frontier/a2/README.md)已核验 5,128 条记录，仅 735 个连续片段可使用段内时差。

[A3 实验约束](molecular_dynamics/database/frontier/a3/README.md)的留出观测不支持统一赋权。[A4 分层评测](molecular_dynamics/database/frontier/a4/README.md)在两域复现高置信度下误差上升，另有 4 道盲题触发近邻复核。

[B1 慢变量与状态边界](molecular_dynamics/database/frontier/b1/README.md)复核 225 条轨迹，45 个条件均保留连续坐标。[实验过程与复算](molecular_dynamics/database/frontier/b1/v2/RECORD.md)

[B2 协同开合与显式水复验](molecular_dynamics/database/frontier/b2/README.md)保留 [12 个结构起点](molecular_dynamics/database/frontier/b2/v2/results/2026-12-29_B2_002/supported.csv)。两轮模拟和显式水复验均观察到同组接触打开，尚未确认第二稳态。

[B3 未知终态搜索](molecular_dynamics/database/frontier/b3/README.md)第四轮只改候选生成。开发题 h02 直接组确认 2/6，独立新题仍未确认，补充晶体对照 a05 出现告警。

[C3 事件驱动模拟](molecular_dynamics/database/frontier/c3/README.md)在分段点未知的合成试验中检验出口与等待时间。带记忆且变化较弱时，每入口训练量从 1,536 条增至 6,144 条，新入态可同时报出口和等待时间的次数从 0/24 增至 24/24。真实蛋白仍缺少跨态计时证据。

[C4 直接求解与定向补样](molecular_dynamics/database/frontier/c4/README.md)已完成合成验证。[C5 环境对照与独立复验](molecular_dynamics/database/frontier/c5/README.md)显示，水构型会影响 Villin 在 0.2 ps 内的局部越界概率。两项研究均未确认真实状态的首达时间。

[D1 条件构象生成](molecular_dynamics/database/frontier/d1/README.md)已完成外部留出与独立盲测。新接触误差上升，暂停扩库。

[E1 GPU 单步与短任务](molecular_dynamics/database/frontier/e1/README.md)已完成两轮。五域并行复现 20 对轨迹，含核验节时 24.87%，仅 2/10 批合格。Villin 两对 1 ns 合计节时 10.88%，漂移和集合误差未过关，保留 V16。

| 研究方向 | 目前能做什么 | 从哪里开始 |
|---|---|---|
| 多环境蛋白质性质 | 整理带工况的实测记录，训练残余活性模型，比较同条件下的变体 | [数据与训练](properties/README.md) · [离线示例](#三步运行) |
| 耐碱酶设计 | 生成逐位氨基酸偏好矩阵并接入 ProteinMPNN | [耐碱专项](datasets/alkaliprotein/README.md) · [矩阵工具](datasets/alkaliprotein/mpnn_bias/README.md) |
| 设计与评分复验 | 回放历史候选，核对配对证据、评价预算、入选结果与失败案例 | [历次复验](evaluations/README.md) · [阶段结论](#evaluation) |
| 经典分子动力学（MD） | 对照 CPU 与 GPU 性能，验证短程力、邻居表、能量漂移与静电近似 | [独立项目](molecular_dynamics/README.md) · [算法路线](molecular_dynamics/ALGORITHM.md) · [运行与复算](#md) |

[分子动力学](#md) · [设计与评分复验](#evaluation) · [数据如何进入模型](#数据如何进入模型) · [数据版本](#数据版本) · [三步运行](#三步运行) · [研究沿革](#研究沿革)

<a id="md"></a>
## 分子动力学的 CPU 与 GPU 实验

模拟程序、输入、测试和版本化原始结果统一放在 [molecular_dynamics/](molecular_dynamics/)。以下为 2026 年 12 月 27–29 日 Apple M2 Pro 上 8,867 原子 Villin 体系的结果。CPU 与 GPU 各自对照不同基线，降幅不能相加。

| 实验 | 已核验的结果 | 复现入口 |
|---|---|---|
| [OpenMM CPU 保序裁剪](molecular_dynamics/short_range/screening/ordered/README.md) | 四线程、500 步、10 轮，进程耗时比固定调度的直接索引版低 31.6%。两版 1 ns 的 2,001 个采样点逐位一致 | [CPU 构建与核验](molecular_dynamics/short_range/screening/ordered/REPRODUCE.md) |
| [OpenMM GPU 运动预测与按需排序](molecular_dynamics/gpu/diagnosis/MOTION.md#speed) | OpenCL 单精度、10 ps、6 轮，V2 进程耗时比原始安装包低 11.36%。长轨迹仍有正能量漂移 | [GPU 环境](molecular_dynamics/gpu/REPRODUCE.md) · [V2 复测](molecular_dynamics/gpu/diagnosis/MOTION.md#files) |
| [分段静电完整 GPU 测试](molecular_dynamics/gpu/diagnosis/SPLIT.md) | V6 复测未见稳定加速。两条 1 ns 的平均能量漂移从 V2 的 +110.04 变为 +111.01 kJ/(mol·ns) | [V5 公式](molecular_dynamics/gpu/diagnosis/STEP_MATH.md) · [长期验证](molecular_dynamics/gpu/diagnosis/SPLIT.md#drift) · [复算](molecular_dynamics/gpu/diagnosis/SPLIT.md#files) |
| [建表时选择整轮静电公式](molecular_dynamics/gpu/diagnosis/ROUND_MASK.md) | V7 两种策略各测 20 个种子，均慢于 V2。统一回退到长公式时，相同位置的力会随建表历史变化 | [力与势能](molecular_dynamics/gpu/diagnosis/ROUND_MASK.md#force) · [四条 1 ns 轨迹](molecular_dynamics/gpu/diagnosis/ROUND_MASK.md#drift) · [复算](molecular_dynamics/gpu/diagnosis/ROUND_MASK.md#files) |
| [无分支全区间静电近似](molecular_dynamics/gpu/diagnosis/JOINT.md) | V8 联合拟合势能与力，三批进程耗时相对 V2 降低 2.23%、2.11%、1.74%。两个种子的 1 ns 平均漂移增加 1.73% | [公式与精度](molecular_dynamics/gpu/diagnosis/JOINT.md#precision) · [长期漂移](molecular_dynamics/gpu/diagnosis/JOINT.md#drift) · [复算](molecular_dynamics/gpu/diagnosis/JOINT.md#files) |
| [GPU 有限精度静电](molecular_dynamics/gpu/diagnosis/FINITE.md) | V9 力因子均方根误差比 V8 低 35.4%，进程耗时比 V2 低约 2%。五个种子中仅两个的 1 ns 漂移低于 V8 | [计时](molecular_dynamics/gpu/diagnosis/FINITE.md#speed) · [长期漂移](molecular_dynamics/gpu/diagnosis/FINITE.md#drift) · [复算](molecular_dynamics/gpu/diagnosis/FINITE.md#files) |
| [GPU 长期能量漂移](molecular_dynamics/gpu/diagnosis/ENERGY.md) | V10F 在 M2 Pro 的 Villin 测试中，八种子 1 ns 平均漂移较 V9 下降 84.33%，20 ps 进程耗时比 V2 低 2.43% | [误差分项](molecular_dynamics/gpu/diagnosis/ENERGY.md#factor) · [端到端计时](molecular_dynamics/gpu/diagnosis/ENERGY.md#speed) · [归档](molecular_dynamics/gpu/diagnosis/results/v10/) |
| [GPU 坐标写回与质心操作](molecular_dynamics/gpu/diagnosis/ORIGIN.md) | V11 相对 V10F 的 11 组 1 ns 平均绝对漂移下降 54.56%，仍有负漂移。20 ps 进程耗时降低 1.26%，限连续运行 | [分项贡献](molecular_dynamics/gpu/diagnosis/ORIGIN.md#factor) · [计时](molecular_dynamics/gpu/diagnosis/ORIGIN.md#speed) · [归档](molecular_dynamics/gpu/diagnosis/results/v11/) |
| [GPU 力坐标与积分误差](molecular_dynamics/gpu/diagnosis/PRECISION.md) | 14 组 1 ns 配对中，V12 平均绝对漂移比 V11 低 85.58%。20 ps 进程耗时比 V2 低 4.28%，与 V11 接近 | [做功分解](molecular_dynamics/gpu/diagnosis/PRECISION.md#work) · [计时](molecular_dynamics/gpu/diagnosis/PRECISION.md#speed) · [归档](molecular_dynamics/gpu/diagnosis/results/v12/) |
| [GPU 水分子分组与双截断](molecular_dynamics/gpu/diagnosis/V13.md) | M2 Pro 的 20 ps 配对中 V13 相对 V12 少用 17.45% 的进程时间，双截断组合版少用 11.89% | [速度](molecular_dynamics/gpu/diagnosis/V13.md#speed) · [力和漂移](molecular_dynamics/gpu/diagnosis/V13.md#force) · [建库评估](molecular_dynamics/database/README.md) |
| [GPU 网格电荷合并](molecular_dynamics/gpu/diagnosis/V16.md) | M2 Pro 上 V16 相对 V14 的 50 ps 进程耗时减少 3.19%，10 组全部更快。12 组 1 ns 的 24,012 个采样状态摘要相同 | [计时](molecular_dynamics/gpu/diagnosis/V16.md#time) · [逐格检查](molecular_dynamics/gpu/diagnosis/V16.md#grid) · [归档](molecular_dynamics/gpu/diagnosis/results/v16/) |
| [GPU 样条复用实验](molecular_dynamics/gpu/diagnosis/V15.md) | 在 M2 Pro 上，V15 与 V14 十组 1 ns 的 20,010 个采样状态摘要相同。50 ps 配对耗时增加 0.45%，未见稳定加速，保留 V14 | [计时](molecular_dynamics/gpu/diagnosis/V15.md#time) · [漂移](molecular_dynamics/gpu/diagnosis/V15.md#drift) · [归档](molecular_dynamics/gpu/diagnosis/results/v15/) |
| [GPU 长程静电优化](molecular_dynamics/gpu/diagnosis/V14.md) | V14 相对 V13 的 50 ps 进程耗时减少 1.91%，8 组全部更快。八组长测的 16,008 个采样状态摘要与 V13 相同 | [计时](molecular_dynamics/gpu/diagnosis/V14.md#time) · [力势与漂移](molecular_dynamics/gpu/diagnosis/V14.md#force) · [归档](molecular_dynamics/gpu/diagnosis/results/v14/) |

从仓库根目录运行 `sh molecular_dynamics/tests/verify_archives.sh` 可离线核对已有实验。需要 Python、NumPy、C++17 编译器与 shasum。完整模拟另需[运行环境与依赖](molecular_dynamics/REPRODUCE.md#rerun)。[未获得稳定提速的分组与压缩实验](molecular_dynamics/gpu/diagnosis/COMPRESSION.md#integrity)也保留了原件。

<a id="evaluation"></a>
## 设计与评分复验进展

设计评价关注等预算下最终入选的 AI 蛋白质设计能否保留更多实测功能。首批 37 对中有 2 对补齐两类环境对照，均来自同一研究。两组盲测候选核查后均有关联，独立设计收益待验证。[项目审查与阶段计划](prd/project_review.md#plan) · [首批配对证据](evaluations/2026-12-26/paired_evidence/README.md) · [设计回放与失败案例](evaluations/2026-12-26/paired_evidence/README.md#failures)

- [第一阶段扩检、机器复核与盲测预留](evaluations/2026-12-26/phase1/README.md) · [第二阶段独立性核查与设计验收](evaluations/2026-12-26/phase2/README.md)
- [第三阶段设计响应与失败案例](evaluations/2026-12-26/phase3/README.md) · [四组评价运行与评分变化分析](evaluations/2026-12-26/phase3_execution/README.md) · [六项审查与修复清单](evaluations/2026-12-26/phase3_execution/REVIEW.md)
- [1XNB 示例矩阵](datasets/alkaliprotein/mpnn_bias/example/bias_by_res.jsonl) · [九篇论文逐篇验证](evaluations/2026-12-25/alkali_weighting/README.md) · [蛋白质评分方法、指标与查询库](evaluations/retention/README.md)

[v0.10 跨研究与跨温度复验](evaluations/2026-12-19/v10/README.md)按关联来源留出后，新方法相对旧温差公式的改进仍不确定。新增 4 篇的平均绝对误差为 0.549，高于旧公式的 0.416。11 篇另有同材料跨温度测量，可检验已有低温功能信息的价值。[检索 288 篇论文及附件](evaluations/2026-12-19/v10/library.html) · [同条件比较结果](evaluations/2026-12-19/v10/scores.csv)

## 数据如何进入模型

多环境性质研究关注酸碱、温度、静水压力与暴露时间对体外蛋白质性质的影响。我们分别记录化学变化、物理完整性和功能保留，检验化学分析实测与 MD 能否帮助预测新样品的表现。

[数据库与训练指南](properties/README.md) · [研究方案](prd/conditioned_protein_properties.md) · [化学证据与验证设计](prd/chemical_evidence_research_design.md) · [历史回测](evaluations/2026-12-16/training.md)

| 层次 | 输入或监督 | 产出 |
|---|---|---|
| 证据库 | 原始观测、来源与许可、受测链、工况、复测方法、位点 | 可追溯的 DuckDB 和 Parquet 数据 |
| 训练样本 | 已核验序列、pH、温度、时长、可选静水压力 | 带单位、分母、上下界和独立分组的读数 |
| 辅助任务 | 具有样品关联证据的化学修饰比例、单体比例 | 与主任务共享信息的预测，推理时无需输入实测标签 |
| 评分与偏好 | 工况、序列组成、两者的交互和可选 MD 接触保留比例 | 端点估计、同条件序列排序与差值误差 |

v0.1.0 已实现 CPU 训练、分组留出、区间与单侧删失处理、配对排序、模型保存和推理。现有实测验证范围限于碱后和碱热联合酶残活。联合化学监督与 MD 分支已用合成数据测试，尚无实测增益结论。当前不提供跨性质总分。

## 数据版本

[私有 Hub 上的 v0.6 至 v0.10 复验表](https://huggingface.co/datasets/kongdee/muscle-properties/tree/main/evaluations)单独保存。下表列出早期训练库的记录数。

| 版本 | 原库观测 | 碱后训练记录 | 碱热训练记录 |
|---|---:|---:|---:|
| [Muscle Properties v0.2.0 · 私有 Hub](https://huggingface.co/datasets/kongdee/muscle-properties) | 3,522 | 28 | 0 |
| 本地序列复核版 | 3,942 | 62 | 25 |

两版部分重叠，不能相加。Hub 版的原库部分使用 [AlkaliProtein 已发布快照](https://huggingface.co/datasets/kongdee/alkaliprotein/tree/567938c6f27d7ef207afb2a0bc94dbe6b8d0be44)，保留逐条来源和使用条款。[无需私有权限的重建步骤](properties/README.md#从公开上游重建)可复现相同的训练行和分组。

## 三步运行

以下命令演示蛋白质性质模型的训练。MD 实验请使用[分子动力学复算入口](#md)。

在仓库根目录使用 Python 3.11–3.13。以下示例完全离线使用合成记录，安装依赖时需要包源。

```bash
python -m pip install -r properties/requirements.txt
python -m properties build --extra properties/examples/synthetic.jsonl --db outputs/demo.duckdb
python -m properties train --db outputs/demo.duckdb --task synthetic_activity --mode joint_md --out outputs/demo
```

真实数据先运行 [工况、组成、交互三组对照](properties/README.md#训练与推理)。本地碱后 62 条记录的交互模型在 5 组留出中，研究等权区间误差为 **25.25 个百分点**。51 次可判比较的研究等权排序一致率为 **76.90%**。同条件差值误差仍有 31.90 个百分点，尚不足以据此承诺改善幅度。该结果仅为开发集回顾，早期未限制外推的结果也已保留。

## 研究沿革

[过往研究](archive/README.md)收录原路线文档、文献、成本分析、研发看板和 P0 工具入口。[AlkaliProtein](datasets/alkaliprotein/README.md) 保留为数据来源与专项基准，原有复算路径继续有效。
