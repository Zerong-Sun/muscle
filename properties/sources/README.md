# 多环境化学分析数据库扩充计划与验收 · v0.2.0

[最新复验报告](../../evaluations/2026-12-19/v10/README.md) · [历次进展](../../evaluations/README.md)

[数据室 v0.6 · 论文与附件更新手册](v6_literature/README.md) · [检索文献](../../evaluations/2026-12-18/v6/library.html)

[亲和配基碱浸后 BLI 与 SPR 方法参考](affinity_alkali/README.md) · 两份原文，六组条件，单列为方法资料。

2026-12-16 · [训练与重建](../README.md) · [导入器](../expansion.py) · [输入哈希](checksums.json) · [验收测试](../../tests/test_analytical_expansion.py)

目标是让同一处理后的化学、物理和功能结果可以一起查询，并保留无法可靠关联的独立证据。第一批优先覆盖 pH、温度、时间、氧化剂、葡萄糖、光照和静水压力。在同类材料中优先整理有处理编号的原始补充表。

| 阶段 | 验收口径 | 完成情况 |
|---|---|---|
| 1. 盘点与去重 | 按原始研究标识、来源地址对照现库。派生摘要不重复导入 | 本地选入 7 项，Hub 选入其中 4 项 |
| 2. 工况标准化 | 保留浓度、时长、温度、pH、其他应力与原始单位 | 本地 113 组，Hub 83 组 |
| 3. 实测关联 | 按研究内实验编号联结，不从同名蛋白推断样品一致 | 64 个实验具备化学、SEC 和 SPR 读数 |
| 4. 质量控制 | 唯一键、哈希、读图区间、检测限、异常值与训练隔离 | 1 个压力中点标记待核，9 个读图值保留区间 |
| 5. 版本发布 | 只从固定输入构建，检查本地专用资料未混入 | Hub 新增 4,837 条，另有 146 条限本地 |

## 来源与增量

| 研究及原始位置 | 材料 | 组数 | 读数 | 说明 |
|---|---|---:|---:|---|
| [Kronsbein 等，2026](https://doi.org/10.1016/j.ijbiomac.2026.152614) · [mmc5.csv](https://ars.els-cdn.com/content/image/1-s2.0-S0141813026025419-mmc5.csv) | 曲妥珠单抗 | 64 | 4,800 | 由原始补充表转 UTF-8。每个 run 有 72 个化学通道、两个 SEC 峰和一项 SPR。保留联合区域和原始修饰代码 |
| [Benet 等，2021](https://doi.org/10.3390/pharmaceutics13081263) 图 2–4 | 艾塞那肽 | 9 | 21 | 摘录色谱和圆二色谱结果，保留均值、SEM 和 n。缓冲液随 pH 改变 |
| [Niu 等，2024](https://doi.org/10.3390/antib13030074) 图 6 | NISTmAb | 3 | 9 | 仅转录实验栏，读图范围不代表统计置信区间 |
| [Maeno 等，2009](https://doi.org/10.2142/biophysics.5.1) 表 1 | 鸡蛋清溶菌酶 | 7 | 7 | 仅摘录数值事实。pH 2，温度 −10 至 50 °C。Pm 为展开中点压力，单位 MPa，不能作为施加压力的输入 |
| [Tesaro，表 5–16](https://patents.google.com/patent/WO2021126657A1/en) | Dostarlimab | 10 | 123 | 同批次，分样未证实。只对实际有记录的时点关联肽图 |
| [Hawe 等，表 I](https://doi.org/10.1007/s11095-009-9878-2) | 催产素 | 16 | 16 | 拟合母峰损失速率，半衰期只作为附属信息 |
| [Xiao 与 Bondarenko](https://doi.org/10.1016/j.jpba.2007.11.050) 图 2–4 | IgG2 | 4 | 7 | 酸性条件片段与异构化估计，原文一个月不强制折算为小时 |

前三项按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 归属原作者。此处做编码转换、表格摘录、读图和字段规范化。后 3 项再分发范围未确认，仅在本地显式加载。未重复计入过往六点 pH 摘要、同温度配对差、预测值和位点规则分。

## 如何读表

- 原始观测表 evidence 和模型表 assays 保持旧口径。新增 analytical 每行一个读数，用 study_id 和 group_key 连接 analytical_groups。linked_runs 是同一材料的实验宽表，不能再计为新增记录。analytical_inputs 保存输入哈希，analytical_version 为数据版号。
- 原始值看 raw_value。relation 为小于号时 magnitude 是上限。ND 对应空数值。本地有 28 条小于检测阈值的记录和 1 条 ND。单位为百分比的不同端点有不同分母，不能相加。SPR 相对标准品的结果可以超过 100%。
- 本地增量包含 4,692 条化学、179 条物理、82 条功能和 30 条电荷读数。其中 4,608 条化学读数来自一个抗体。实验编号对应处理组，不能据此声称有独立生产批次或多条可比较序列。其余样品的批次级、工况级关联不能升格为同一分样。
- 压力表按 −1000 × ΔG / ΔV 粗核，偏差超过 5 MPa 标记 check_table。15 °C 的原表值 357.3 MPa 与推算约 457.3 MPa 不符，保留原值并排除出拟合。其他行也不作为耐压功能标签。
- 本轮能分析同一材料随环境变化的响应。跨序列偏好仍需多个独立亲本下的配对变体。不能把 64 个实验随机拆分后报告为新蛋白泛化。

## 复算和查询

按[上游重建命令](../README.md#从公开上游重建)可重建 Hub 版。已有本地复核资料时执行以下命令。

```bash
python -m properties build --source outputs/alkaliprotein/local-v0.6.2-sequence-review \
  --review outputs/alkali-mac-training/optimization-v2/source-review \
  --db outputs/properties/local/expanded.duckdb
python -m pytest tests/test_analytical_expansion.py tests/test_properties.py
```

```sql
SELECT study_id, count(*) AS panels, sum(readouts) AS measurements,
       sum(chemical_n) AS chemistry
FROM analytical_groups GROUP BY study_id;

SELECT group_key, ph, temperature_c, lc_n30_pct, hmw_pct, lmw_pct, spr_pct
FROM linked_runs
WHERE (context_json->>'tbhp_pct')::DOUBLE = 0
  AND (context_json->>'glucose_m')::DOUBLE = 0
  AND (context_json->>'lux')::DOUBLE = 0
ORDER BY temperature_c, ph;
```
