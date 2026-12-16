---
language:
- zh
license: other
tags:
- protein-stability
- chemistry
- tabular
configs:
- config_name: assays
  default: true
  data_files:
  - split: development
    path: data/assays.parquet
- config_name: evidence
  data_files:
  - split: development
    path: data/evidence.parquet
- config_name: sites
  data_files:
  - split: development
    path: data/site_measurements.parquet
- config_name: analytical
  data_files:
  - split: development
    path: data/analytical.parquet
- config_name: linked_runs
  data_files:
  - split: development
    path: data/linked_runs.parquet
---

# Muscle Properties · v0.2.0

[GitHub 代码与训练指南](https://github.com/Zerong-Sun/muscle/tree/main/properties) · [上游固定版本](https://huggingface.co/datasets/kongdee/alkaliprotein/tree/567938c6f27d7ef207afb2a0bc94dbe6b8d0be44)

面向多环境蛋白质理化性质研究的数据库。新增 4 项研究的 83 组分析数据，原 AlkaliProtein v0.6.2 表保持独立。保留原始来源、单位、分母、区间、许可依据和研究分组。仅有开发数据，尚无前瞻盲测。

| 子集 | 行数 | 用途 |
|---|---:|---|
| assays | 28 | 碱处理后酶残活。3 项研究，2 个严格分组。相对于同构建体未处理对照，单位为百分比 |
| evidence | 3,522 | 含上述观测的全量证据视图，42 个任务标识、43 种任务与单位组合，包含辅助与冲突记录 |
| sites | 12 | 位点子记录，按 observation_id 关联，不能另计为独立样本 |
| analytical | 4,837 | 新增的分析读数，按 study_id 和 group_key 联结 |
| linked_runs | 64 | 上表的单抗实验宽表，包含结合、SEC、脱酰胺和复合应力 |

新增部分含 Kronsbein 等的[补充表 5](https://doi.org/10.1016/j.ijbiomac.2026.152614)、Benet 等的[图 2–4](https://doi.org/10.3390/pharmaceutics13081263)、Niu 等的[图 6](https://doi.org/10.3390/antib13030074)，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 标准化、转录或读图。另录入 Maeno 等[表 1](https://doi.org/10.2142/biophysics.5.1)的压力中点数值，15 °C 的记录标为 check_table。请按 [扩库说明](https://github.com/Zerong-Sun/muscle/tree/main/properties/sources) 区分单位、来源和检测范围。64 个实验来自同一材料，不能做跨序列验证。

下载 properties.duckdb 可直接查询原表、evidence、assays 和 coverage。assay.schema.json 定义新记录的输入格式。SHA256SUMS 用于下载校验。请勿随机逐行拆分，按 group_id 整组留出。28 条中没有合格的同样品化学、单体或 MD 辅助标签。此版不能验证耐酸、耐压或多模态效果。缺失值不可视为零。

## 复算

在 Muscle 仓库根目录安装依赖后执行。访问私有版本需要已获授权的 Hub 账号。

```bash
hf download kongdee/muscle-properties --type dataset --local-dir outputs/muscle-hub
(cd outputs/muscle-hub && shasum -a 256 -c SHA256SUMS)
python -m properties train --db outputs/muscle-hub/properties.duckdb --mode interaction --out outputs/muscle-run
```

## 来源与使用限制

继承上游逐记录条款，代码许可不覆盖所有观测。通过 observation_id 回到 evidence 核对 source_url、source_locator、rights_basis 与 terms_url，引用原论文和上游数据。该派生版将条件和来源关联、统一训练字段并附加分组，未新增独立实验。不能据此作产品放行或其他实际用途保证。
