# Muscle · 多环境蛋白质理化性质研究

[项目审查与阶段计划](prd/project_review.md#plan) · [四组评价运行与评分变化分析](evaluations/2026-12-26/phase3_execution/README.md) · [六项审查与修复清单](evaluations/2026-12-26/phase3_execution/REVIEW.md) · [第三阶段设计响应与失败案例](evaluations/2026-12-26/phase3/README.md) · [第二阶段独立性核查与设计验收](evaluations/2026-12-26/phase2/README.md) · [第一阶段扩检、机器复核与盲测预留](evaluations/2026-12-26/phase1/README.md) · [首批配对证据](evaluations/2026-12-26/paired_evidence/README.md) · [设计回放与失败案例](evaluations/2026-12-26/paired_evidence/README.md#failures)

项目以等预算下最终入选的 AI 蛋白质设计能否保留更多实测功能为验收目标。首批 37 对中有 2 对补齐两类环境对照，均来自同一研究。两组盲测候选核查后均有关联，独立设计收益待验证。

[耐碱评分接入 ProteinMPNN](datasets/alkaliprotein/mpnn_bias/README.md) · [1XNB 示例矩阵](datasets/alkaliprotein/mpnn_bias/example/bias_by_res.jsonl) · [九篇论文逐篇验证](evaluations/2026-12-25/alkali_weighting/README.md)

[蛋白质评分方法与复算 · 2026-12-21](evaluations/retention/README.md) · 按实测差距复核已有排序，含方法与指标字典、跨库示例及 SQLite 和 DuckDB 查询库。

[v0.10 · 跨研究与跨温度复验](evaluations/2026-12-19/v10/README.md) · [检索 288 篇论文及附件](evaluations/2026-12-19/v10/library.html) · [同条件比较结果](evaluations/2026-12-19/v10/scores.csv)

按关联来源留出后，新方法相对旧温差公式的改进仍不确定。新增 4 篇的平均绝对误差为 0.549，高于旧公式的 0.416。11 篇另有同材料跨温度测量，可检验已有低温功能信息的价值。

[历次复验与研究计划](evaluations/README.md) · [数据如何进入模型](#数据如何进入模型) · [数据版本](#数据版本) · [三步运行](#三步运行) · [研究沿革](#研究沿革)

**同一对蛋白质变体，换一个环境后，功能差距会如何变化？** Muscle 研究酸碱、温度、静水压力与暴露时间对体外蛋白质性质的影响。我们分别记录化学变化、物理完整性和功能保留，检验化学分析实测与分子动力学（MD）能否帮助预测新样品的表现。

[数据库与训练指南](properties/README.md) · [研究方案](prd/conditioned_protein_properties.md) · [化学证据与验证设计](prd/chemical_evidence_research_design.md) · [历史回测](evaluations/2026-12-16/training.md) · [过往研究](archive/README.md)

## 数据如何进入模型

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

在仓库根目录使用 Python 3.11–3.13。以下示例完全离线使用合成记录，安装依赖时需要包源。

```bash
python -m pip install -r properties/requirements.txt
python -m properties build --extra properties/examples/synthetic.jsonl --db outputs/demo.duckdb
python -m properties train --db outputs/demo.duckdb --task synthetic_activity --mode joint_md --out outputs/demo
```

真实数据先运行 [工况、组成、交互三组对照](properties/README.md#训练与推理)。本地碱后 62 条记录的交互模型在 5 组留出中，研究等权区间误差为 **25.25 个百分点**。51 次可判比较的研究等权排序一致率为 **76.90%**。同条件差值误差仍有 31.90 个百分点，尚不足以据此承诺改善幅度。该结果仅为开发集回顾，早期未限制外推的结果也已保留。

## 研究沿革

[过往研究](archive/README.md)收录原路线文档、文献、成本分析、研发看板和 P0 工具入口。[AlkaliProtein](datasets/alkaliprotein/README.md) 保留为数据来源与专项基准，原有复算路径继续有效。
