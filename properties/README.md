# Muscle Properties · 数据库与训练指南

[2026-12-30 非酶蛋白耐受窗口第二批复核](../evaluations/2026-12-29/ph_window_followup/README.md) · [新增证据](../evaluations/2026-12-29/ph_window_followup/results/counts.csv) · [身份复核](../evaluations/2026-12-29/ph_window_followup/identity/README.md) · [任务验收](../evaluations/2026-12-29/ph_window_followup/checks.csv) · [共享查询库](../evaluations/2026-12-29/ph_window_followup/archive/ph_window.sqlite)

[2026-12-29 非酶蛋白酸碱耐受窗口验收](../evaluations/2026-12-29/ph_window_runs/README.md) · [八项任务记录](../evaluations/2026-12-29/ph_window_runs/task_results.csv) · [逐条验收](../evaluations/2026-12-29/ph_window_runs/acceptance.csv) · [共享 SQLite 查询库](../evaluations/2026-12-29/ph_window_runs/archive/ph_window.sqlite)

[蛋白质评分方法与复算 · 2026-12-21](../evaluations/retention/README.md) · 按实测差距复核已有排序，含方法与指标字典、跨库示例及 SQLite 和 DuckDB 查询库。

[最新复验报告](../evaluations/2026-12-19/v10/README.md) · [历次进展](../evaluations/README.md) · [文献更新手册](../properties/sources/v6_literature/README.md)

[项目首页](../README.md) · [输入样例](examples/synthetic.jsonl) · [训练代码](train.py) · [模型回测](../evaluations/2026-12-16/training.md) · [数据库卡](dataset_card.md)

所有命令在仓库根目录运行。使用 Python 3.11–3.13，执行 `python -m pip install -r properties/requirements.txt`。下列下载命令使用 Hugging Face CLI。只运行合成示例无需 Hub 账号。

## 从公开上游重建

```bash
hf download kongdee/alkaliprotein --type dataset \
  --revision 567938c6f27d7ef207afb2a0bc94dbe6b8d0be44 \
  --local-dir outputs/properties/upstream \
  manifest.json sources.csv tasks.csv constructs.csv chains.csv exposures.csv \
  protocol_steps.csv readout_protocols.csv observations.csv site_measurements.csv splits.csv
python -m properties build --source outputs/properties/upstream --db outputs/properties/rebuilt.duckdb
```

核对每个来源表的哈希和行数。只有固定的上游版本使用 [随代码发布的分组映射](release_groups.json)。它取自原联合严格切分的 40% 同源阈值测试分组，只含公开版本准入的 28 个观测编号及其组、构建体编号。请勿把其他版本手工套到此映射上。使用 `python -m properties.release outputs/properties/upstream outputs/new-release` 可生成可上传包，只接受该固定版本和全新输出目录。

有私有仓库访问权限时也可直接 [下载已验收的 DuckDB](https://huggingface.co/datasets/kongdee/muscle-properties/tree/8c89d2028baee9fb4c6d23fe0f0dbc64ddae1060)。如本地已有序列复核快照和冻结视图，可另建本地版。要同时载入本地专用的三项研究，请按上方扩充计划加入 --review 参数。

```bash
python -m properties build --source outputs/alkaliprotein/local-v0.6.2-sequence-review \
  --views outputs/alkali-mac-training/views --db outputs/properties/local/properties.duckdb
```

成功构建后原子替换指定的 .duckdb 文件。分别保存不同输入版本。DuckDB 文件字节可能因构建而异，重建比较表内容和输入哈希。

## 数据库

- 原版十张输入表保留原字段。evidence 关联观测、暴露、来源、端点、复测协议、构建体和分区，位点与步骤留在子表，避免重复计数。定性、参考链、冲突记录只用于审阅。
- assays 是独立训练表。旧库仅接入两类通过原准入及严格分组核对的单链酶残活，序列按 SHA-256 核验。coverage 按任务、单位和分母列出记录、分组及各辅助标签覆盖。provenance 保存输入摘要。
- 新增样品用 `--extra file.jsonl`。既可随原快照合并，也可单独建库。仅用新增文件时生成 assays、coverage 和 provenance，不生成旧库表。额外记录不会进入发布包。

```sql
SELECT * FROM coverage;
SELECT domain, count(*) FROM evidence GROUP BY domain;
SELECT o.study_id, o.task_id, o.source_locator, s.site_json
FROM evidence o JOIN site_measurements s USING (observation_id)
WHERE o.domain = 'chemical';
```

### 新样品合同

[Assay 的字段和校验规则](database.py) 与 [6 条合成示例](examples/synthetic.jsonl) 给出完整格式。每行是一个已审阅的主端点，重复测量先按实验协议汇总。新数据必须来自开发分区，保留独立验证集，不要输入未解盲材料。导入者负责确认来源权限、受测链、样品关联和同源簇。

| 内容 | 字段与约束 |
|---|---|
| 追溯 | observation_id 唯一。提供 study_id、source_url、source_locator、rights_basis |
| 身份与切分 | group_id 表示独立留出组。研究、家族、亲本、构建体、精确序列、样品及 MD 运行不能跨组。新增记录需先做好同源分组，程序不重新比对序列 |
| 暴露 | ph、temperature_c、duration_h、可选绝对静水压力 pressure_mpa。exposure_id 要区分配方、步骤、恢复历程。压力缺失单列。模型只使用数值工况，尚未编码任意过程曲线 |
| 端点 | task_id、unit、denominator、readout_id。lower 与 upper 相等为点值，缺一侧为删失。每次只拟合一个同尺度端点，排序按数值从大到小，风险类读数需按用途解释 |
| 化学与物理 | chemical_pct、monomer_pct 各需对应 chemical_assay、physical_assay。定义应包含可比较的分析物、区域、方法与分母。只接收有 sample_id、linkage_ref 且 linkage 为 same_sample 或 documented_split 的关联。未检出不填零 |
| MD | md_contact_fraction 为 0–1 的预计算接触保留比例，md_run_id 指向留存结构、环境、力场、重复与聚合方法的运行记录。本版不执行 MD |

## 训练与推理

```bash
for mode in condition composition interaction; do
  python -m properties train --db outputs/properties/rebuilt.duckdb \
    --mode "$mode" --out "outputs/properties/bench/$mode"
done
python -m properties build --extra properties/examples/synthetic.jsonl --db outputs/demo.duckdb
python -m properties train --db outputs/demo.duckdb --task synthetic_activity \
  --mode joint_md --out outputs/demo
python -m properties predict --model outputs/demo/model.json --input properties/examples/query.jsonl
```

默认任务为 enzyme_residual_activity_after_alkali。本地完整版还可选 `--task enzyme_residual_activity_after_alkali_heat`。其他端点通过新增样品输入。推理仅接收 [Features](database.py) 字段，每行返回主端点、单位、可用的辅助预测及超出训练单轴范围的工况。未标记不保证在域内，尤其须单独核对配方和复测协议。

| 模式 | 变化 |
|---|---|
| condition | pH、温度、时间、压力与非线性工况项 |
| composition | 加入长度和 20 种氨基酸组成，不能区分组成相同的排列 |
| interaction | 加入四个环境轴与序列组成的交互项 |
| joint | 在 interaction 上用核范数正则共享多任务系数，缺失标签不计损失。可选 `--auxiliary chemical` 或 `physical`，默认使用可得的两类辅助端点 |
| md、joint_md | 分别给 interaction、joint 添加 MD 输入。对照各方均使用 `--matched-md` 可限定相同样品 |

训练按 group_id 逐组留出。每折仅在训练行上拟合标准化参数，最小化到观测区间的平方距离、同条件配对的 logistic 损失及正则项。先切分再配对，要求研究、亲本、批次、工况、复测、任务、单位、分母相同且区间严格分离。无批次不配对。配对由主分数差产生，不能当作独立样本。默认配对权重 0.1，`--rank-weight 0` 关闭。训练按行及有效配对平均，评价按研究等权。

默认将标准化输入限制在 ±3，`--feature-limit 0` 可复算初版无限制结果。输出未经概率校准，也未强制裁剪至 0–100。report.json 为分组与留出指标，heldout.json 为逐条留出预测，model.json 是用全开发集重新拟合的参数，禁止拿它回代计算验证成绩。不同运行使用不同输出目录。

测试运行 `python -m pytest tests/test_properties.py`。数据库只读查询可以用 `duckdb.connect(path, read_only=True)`。
