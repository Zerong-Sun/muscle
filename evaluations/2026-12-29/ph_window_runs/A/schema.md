# A　逐读数表的字段、样例与可比条件

2026-12-29 首版。保留[原条件键](../../ph_window/groups.csv)，从两库及三份读数与处理表恢复原始值。分类仅说明适用范围，任何一项的通过都不等于蛋白完整。

[字段](#cols) · [样例](#examples) · [准入](#gate) · [来源](#refs)

<a id="cols"></a>
## 哪些字段可以连接？

| 字段 | 定义 |
|---|---|
| record_id、group_id | 前者为源路径、表名和原始行键的稳定摘要。后者来自归一化后的 study、material、arm、ph、temperature_c、hours。键使用 UTF-8 JSON 数组与 SHA-256 前 24 个十六进制字符，带类型前缀。联合检查源行和摘要唯一性 |
| study、pmcid、source_url | DOI、专利或监管资料编号，原数据库中的 PMC 标识及链接。跨版本匹配时核查表格和材料 |
| material、material_label、family、matrix、parent_id、identity、parent_status、batch | 研究内编号、原名称、家族、测量体系、亲本标识、身份等级、亲本依据和批次。产品名称和论文内亲本仅用于保守分组。同名产品的批次与链不能由名称确证 |
| arm、ph、temperature_c、hours、partition | 原处理组、无量纲 pH、摄氏度、小时和分档。ph_raw、temperature_raw、hours_raw 保留字段原义，Okuda 分钟除以 60，RT 留空数值列 |
| stage、stage_source、return_ph、post_delay_h | 阶段、判定出处、回调 pH 与回调后等待小时。处理后未明和未知单列，不能作暴露中测量 |
| reference_id、control_record_id、role、linkage | 研究内参照组标识、同一方法及指标唯一匹配的参照行、处理角色及连接范围。只有参照概念、没有对应行时后一编号留空。对照保存在 support.csv，有记录编号也要检查可用性 |
| domain、subendpoint、source_domain、endpoint、site、site_metadata | 物理、化学等大类，细分指标和原标签，作者位点及其定位范围。多位置保留为一个组合。P-chain 为整链，P-assembly 为组分，P-shape 为构象或热转变，P-soluble 为可溶浓度，C-site 为位点或肽段，C-global 为整体指标。电荷代理不进入主表 |
| method、denominator、value、raw_value、unit、relation、lower、upper | 测量方法、分母或报告基准、数值、源字段字符串、原单位及区间。SQLite 只有数值时 raw_value 是该数据库数值的字符串，不能外推原刊精度。相对百分比与百分点差分开 |
| pre、post、uncertainty、uncertainty_type | 前后值、报告误差和类型。未报告误差留空。没有明示标准差的正负号保留其原义 |
| quality、missing_fields、missing_reason、exclusion_reason | 来源标志、未解析字段、缺口类型与未入主表的原因。ND、未测、无适用位点、冲突、界限不填零 |
| context_json、readout_protocol、measurement_json、recovery_metadata | 配方和共应力、检测条件、测量补充信息和步骤。未核到的元数据不补写。只对收录源中可解析字段转录 |
| source_path、source_table、source_row_key、source_locator、source_local_id | 项目根目录下的文件、来源表、行键或原始编号、原文图表、原库内部号。TSV 按含表头的行号定位，B-Body 按行号及处理列，variant_confirmation 按研究、构型号、pH 和 N28 或 N30 来源列 |
| source_input、alternate_path、source_cell | 其他原始附件、第二份转录或表格单元格定位。处置记录中的 retained_id 可回连主表或辅助表 |
| rights、rights_note、source_scope | 源库许可描述及本表本地审查限制。空白权限维持待核 |
| method_group、series_id、comparable、evaluable、eligibility、gate_reason | 同方法组、同背景时间序列、两项准入标志、最高证据用途和受限原因。编号仍需结合原方法审查，不能作为蛋白同源性证明 |

<a id="examples"></a>
## 如何从示例找回源行？

[examples.csv（本地）](../artifacts.csv) 在写出全量之前生成。第 2 至 6 行依次为以下类型，读数保留本地。

1. Okuda 可溶浓度。按 source_row_key 取补表 3 对应行，单位 mg/mL，区分零时点和匹配温度下的正时长。
2. Yan 论文附表 S2 第 7 行的位点测量。按 observation_id 在冻结库定位，核实作者残基标识和暴露时长。
3. 第 2 项共享的零时参照。由 control_record_id 对齐同一材料同一指标，参照不重复计入处理组。
4. Kronsbein 的 HP-SEC 读数。按 source_cell 的 run 和原列名核对本地两份原始转录。该例的零是报告值。
5. B-Body 的 FD-5 未检出。原表保留 ND，数值留空，辅助表和处置表均有出处。

<a id="gate"></a>
## 本次采用什么准入条件？

首版按应用保守定义层级。所有入选点最少为 descriptive。同一来源、材料、批次、阶段、方法、指标、位点、单位、分母与回调 pH 相同，至少有两个不同条件组，且有可核材料身份和命名亲本或产品、明确阶段的，列为 within_method。跨 pH 的共应力可能变化，仅可比较同一方法的测值，不能归因于 pH。

在此基础上再固定 pH、温度和来源已记录的处理背景，至少有三个不同正时点，每时点仅一个同指标读数，列为 within_time_diagnostic。该规则用于在两个较早时点之后留一个时间点，仅能评测同材料的时间变化。全部数据均未认定为跨亲本恢复训练样本。没有数值温度、时间或只报告区间等资料按 support 存档。桶间的数量不相加。

<a id="refs"></a>
## 可复算来源

[审查与核重说明](README.md) · [字段映射](collect.py) · [逐组验收](build.py) · [旧端点定义](../../../../datasets/alkaliprotein/endpoint_registry.py) · [Okuda 原文](https://doi.org/10.1093/jb/mvag023) · [V10 补表提取](../../../../properties/panels.py) · [输入哈希](audit.json)
