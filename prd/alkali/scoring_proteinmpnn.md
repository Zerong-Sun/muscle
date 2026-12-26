# 耐碱评分接入 ProteinMPNN 的目标与验证方案

当前验收口径见[项目阶段计划](../project_review.md#plan)和[设计回放失败案例](../../evaluations/2026-12-26/paired_evidence/README.md#failures)。

[当前可运行版本](../../datasets/alkaliprotein/mpnn_bias/README.md)已完成全链导出及两轮采样测试。下文保留接入前的历史盘点和方案。

第一版先回答一个问题：在同一亲本、同一工况下，现有分数能否判断单个替换对目标读数的影响方向？建议先用已有实测复核整序列排序，单独验证位点偏好。只有通过验证的偏好才进入采样矩阵。当前尚未验证采样收益。

[单点复测与动态接入](../../evaluations/2026-12-16/single_substitution/README.md)已完成历史回放。M2 在 33 次比较中排对 26 次，按 17 对不同序列计排对 10 对。暂作离线对照。

[评分模型逐项对照表](scoring_inventory.md) · [评分与模型](#scores) · [测试结果](#tests) · [矩阵格式](#format) · [交付与验收](#plan) · [资料](#refs)

<a id="scores"></a>
## 哪些分数可以区分序列

建议首轮用碱处理后的酶残活作为功能目标，以同一构建体未处理时的活性为参照。若对象是亲和树脂，另立动态结合容量任务。物理完整性、化学损伤和功能保留各自报告，功能读数相近时仍可能存在不同损伤。[项目架构](alkali_model_architecture.md)

| 已有方法 | 分数含义 | 首轮用途 |
|---|---|---|
| 化学 M1–M4 | 依次为脱酰胺与异构化、肽键断裂与水解、β-消除与消旋、交联与氧化。各 0–10，越高风险越大 | 分列说明风险。C1–C4 是对应规则覆盖比例，缺证据留空 |
| simple_count、equal、fixed | 简单计数、四项风险等权、冻结联合校准 | 计数作对照，后两者并列复核。等权要求四项齐全 |
| rank_coverage、transfer | 前者用风险、计数和覆盖率共九项重新拟合，后者检验跨研究迁移 | 分开登记拟合和验证方式，防止同一证据重复计权 |
| 工况基线 M1、ESM‑2 35M 候选 | 预测碱后残活百分比，越高越好。只有后者加入序列表征 | 同工况下基线无法区分替换。35M 可用于整序列回顾验证 |
| v0.68 七种预警模型 | 根据已有早期测量等信息判断后续低活性风险 | 有前期读数时另外评价。新序列没有这些读数时不能套用 |

依据见[评分字典](../../evaluations/2026-12-21/retention/README.md)、[模型卡](mac_training_model_card.md)和预警复验（本地归档 `evaluations/2026-12-23/v68/README.md`）。化学 M1 与工况 M1 重名，建议分别登记为 `chem.M1`、`activity.M1`。

**模型数量按独立预测任务和实际权重清点。** 四条规则可以共用一个评分程序，一个模型也可输出多个端点。每次预测分别记录模型版本、端点和工况。只有同一端点的不同模型才考虑合并，先验证组合能否稳定超过单项。

<a id="tests"></a>
## 现有测试支持什么判断

- **排序是否可靠？** 2026-12-20 快照含 7 个外部来源、22 个工况、255 条观测、2,837 对有效比较。按来源等权，冻结校准和四项等权的实测差距加权一致率分别为 74.97% 和 71.66%。合并所有比较后分别为 71.74% 和 72.98%，领先者改变。保留两法。该统计跨读数，不能代表单点替换准确率。[历史汇总](../../evaluations/2026-12-21/retention/benchmark/data/overview.csv)
- **数值预测有多准？** 2026-12-09 回顾验证中，工况基线与 35M 的区间平均绝对误差在联合严格留出上为 30.02 和 28.72 个百分点（62 条），在同家族新变体上为 27.34 和 21.01 个百分点（54 条）。两种划分分别回答跨组泛化和家族内预测问题。模型卡中没有高浓度 NaOH 或循环清洗的直接验证。[训练记录](integrity_training_results_2026-12-09.md) · [适用范围](mac_training_model_card.md)
- **是否漏掉低活性？** 预警任务另报命中、漏报和误报，并固定可用读数的截止时间。v0.68 新增多温组的 17 个可预警条件没有事件，无法据此估计召回率。[复验索引](../../evaluations/README.md)

以上指标评价一批预测。单条序列的分数、实测值和整批测试成绩应分表保存。

<a id="format"></a>
## 多张评分表如何对应一张采样矩阵

建议内部保留可追溯的明细，导出时才按链展开。一个设计目标对应一个工况、一个端点和一版明确的评分策略。

| 建议文件 | 每行或每组数据的含义 |
|---|---|
| `scores.parquet` | 每个构建体 × 工况 × 端点 × 模型版本一条预测。记录亲本、原始值、单位、方向、证据来源和缺失原因 |
| `site_scores.parquet` | 每个亲本 × 链 × 解析位置 × 候选氨基酸 × 工况 × 端点 × 模型版本一行。保留原残基、结构编号与插入码、亲本分、候选分、差值、可用标记 |
| `metrics.csv` | 每个测试集 × 划分 × 方法 × 端点一行。保留样本量、可比较对数、覆盖率、指标和区间 |
| `bias_by_res.jsonl` 与 `manifest.json` | 前者只放最终数值矩阵。后者记录结构名、链长、列序、位置映射、工况、模型版本、转换规则和采样温度 |

**每个格子表示在当前亲本背景下，相对保留原残基，对某个候选氨基酸的偏好。** 同一工况下，功能保留用候选分减亲本分，风险用亲本分减候选分。亲本格为零。原始差值保留单位，转换为无量纲偏置的尺度需在训练侧另行校准。缺证据保留缺失标记，整行无法判断时导出全零，交由原模型决定。多处同时变化的实测只用于整序列评价。[既有偏好研究计划](../multienvironment_dry_plan_2026-12-17.md)

按 [ProteinMPNN 官方参数](https://github.com/dauparas/ProteinMPNN#readme)，逐位偏置用 `--bias_by_res_jsonl`。全局组成偏好用 `--bias_AA_jsonl`，固定位置用 `--fixed_positions_jsonl`。零偏置仍允许变化。

- [读取程序](https://github.com/dauparas/ProteinMPNN/blob/8907e6671bfbfc92303b5f79c4b5e6ce47cdef57/protein_mpnn_run.py#L141-L153)逐行覆盖字典。多个结构写进同一行的一个 JSON 对象，层级为结构名 → 设计链 ID → 二维数组。
- [特征代码](https://github.com/dauparas/ProteinMPNN/blob/8907e6671bfbfc92303b5f79c4b5e6ce47cdef57/protein_mpnn_utils.py#L191-L395)要求每条设计链为 **L × 21**，列序为 `ACDEFGHIKLMNPQRSTVWYX`。L 按解析后的链长计算，首行对应解析链第一个位置。保留缺口占位，X 列建议为零。结构残基号不能直接当数组下标。
- [采样代码](https://github.com/dauparas/ProteinMPNN/blob/8907e6671bfbfc92303b5f79c4b5e6ce47cdef57/protein_mpnn_utils.py#L1147-L1166)把偏置除以采样温度后加入归一化前的分数。正值提高相对偏好，负值降低。不同温度下同一偏置的影响不同。

<a id="plan"></a>
## 分三步验收，何时进入采样

1. **数据复核阶段由数据负责人交付配对清单。** 核对亲本、测量端点、参照、暴露及复测条件。统计独立亲本数、同背景单替换对数、位点覆盖和缺失原因。若缺少可留出的独立对照，停在整序列排序。
2. **离线验证阶段由建模负责人交付分组成绩表。** 按亲本和研究隔离训练与测试，单列同家族和跨研究表现。主看差距加权一致率，实测差距越大权重越高，预测并列计半分。同时报告平均选择损失、并列率和覆盖率。预先约定最低覆盖和可接受损失，若优势依赖单一来源，保留分项结果，暂缓合并。
3. **接口验证阶段由工程负责人交付映射表和回归测试。** 先用全零矩阵核对相同输入、随机种子和温度下的原始输出，再检查链、缺口、固定位置和列序。偏置有效性另用独立实测评价。生成后重新评价整条序列，避免把多个单点差值直接相加当作组合效果。

首轮待核实的是目标材料与工况、独立单替换对数量、偏置尺度和验收阈值。本方案未训练新网络或运行采样。

<a id="refs"></a>
## 原件与代码

- [alkali_model_architecture.md](alkali_model_architecture.md) · [mac_training_model_card.md](mac_training_model_card.md) · [integrity_training_results_2026-12-09.md](integrity_training_results_2026-12-09.md)
- [retention/README.md](../../evaluations/2026-12-21/retention/README.md) · [overview.csv](../../evaluations/2026-12-21/retention/benchmark/data/overview.csv) · v68/README.md（本地归档 `evaluations/2026-12-23/v68/README.md`） · [multienvironment_dry_plan_2026-12-17.md](../multienvironment_dry_plan_2026-12-17.md)
- [ProteinMPNN README.md](https://github.com/dauparas/ProteinMPNN#readme) · [protein_mpnn_run.py](https://github.com/dauparas/ProteinMPNN/blob/8907e6671bfbfc92303b5f79c4b5e6ce47cdef57/protein_mpnn_run.py) · [protein_mpnn_utils.py](https://github.com/dauparas/ProteinMPNN/blob/8907e6671bfbfc92303b5f79c4b5e6ce47cdef57/protein_mpnn_utils.py)
