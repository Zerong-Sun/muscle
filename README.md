# Muscle · 多环境蛋白质理化性质研究

[数据库 v0.5.0 · 同材料多环境三联实测](evaluations/2026-12-17/triplets/README.md)

本地 88 个工况、76 对变化，Hub 81 个工况、70 对变化。包含 32 对同一实验设计内的 pH 比较，分别报告化学修饰、SEC 完整性和结合功能。

[数据库 v0.4.0 · 多环境实测数据与配对审计](evaluations/2026-12-17/catalog/README.md)

合并四类稳定性端点后，覆盖 352 条亲本序列、6,497 对亲本与变体，另提供 522 组多 pH 检索记录。本地新增 25 组化学与功能配对，按材料和处理条件匹配。独立结构骨架数尚待核实。

[数据库 v0.3.0 · 同亲本变体、化学与功能配对、物化规则学习曲线](evaluations/2026-12-17/README.md)

新增独立 ΔTm 任务，覆盖 218 条亲本序列、178 个上游序列簇和 3,128 对亲本与变体。全量训练加规则后测试 MAE 从 6.157 降至 6.133 °C，小样本下未观察到稳定收益。

[多环境化学分析数据库 v0.2.0 · 扩充计划与验收](properties/sources/README.md)

新增分析表覆盖酸碱、温度、时间、氧化、葡萄糖、光照及压力展开中点。本地新增 4,983 条读数，Hub 版新增 4,837 条。其中 64 个实验可按编号联结化学修饰、SEC 和 SPR。新增数据单独计数，不改变原有酶残活训练集。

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
