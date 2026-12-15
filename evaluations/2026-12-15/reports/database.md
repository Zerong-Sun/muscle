# 研究数据库与复核路径

[返回总览](../README.md) · [下载 DuckDB 快照](../archive/ligand_stage34.duckdb) · [盘点表](../archive/inventory.json) · [核算方法](commercial_methods.md)

## 数据分层

本版 16 张表、3 个视图。只读公开库的 project_ 前缀表全部为空。数据库保存公开数值和来源、计算结果、审批草案与四个对象的证据状态。本项目实际测量必须使用独立的运行库。公开研究的测量值不能作为本项目记录。

| 数据对象 | 一行代表什么 | 连接与解释 |
|---|---|---|
| objects、endpoint_status、decisions | 一个对象的结构范围、验收状态或商业比较决定 | family 为 A、G、L 或 CH1。assessment 视图按该键汇总 |
| source_registry | 旧版商业来源的一个读数 | study、material、readout、cycle 一起解释。load_rt_min 和 assay_rt_min 分开 |
| supplement | 一个附加证据项 | evidence_id 唯一。qualifier 区分区间、下界、重复来源和定性陈述 |
| single_capture | 一项单次捕获的材料记录 | study 和 material 配对。public_capture_metrics 视图给出回收 g/L，不代表每轮重复产量 |
| public_calculation | 一版公开核算摘要 | JSON 包含差值、取整边界和缺项 |
| structure_qc | 一次合成 TPR 参考预测的汇总 | 两份预测间的 RMSD 和共享接触对在两行重复展示，只计算一次 |
| model_audit | 一个模型的历史输出核验范围 | 无本项目耐碱校准 |
| score_comparison | 一个面板、情景和方法组合 | 20 行包含缺失方法。score_check 视图复算并列计半的一致率 |
| conditional_sample_sizes | 一个假设波动情景 | 不可作为项目试点估计 |
| specification | 一对商业材料的验收草案 | 三个草案。CH1 只设[独立身份表](../archive/stage4/CH1_identity_hold.csv) |
| project_registry、project_observations、project_ledger、project_decision | 区组、观测、逐轮费用、审阅结果 | 项目库使用区组、柱号和周期联查，输入校验摘要保存在审阅表。带有失败记录的归档需先查审阅状态 |

## 可复核查询

从版本目录以 DuckDB 只读方式打开 archive/ligand_stage34.duckdb。先查是否有项目记录，再查公开研究，避免把公开数据作为确认批。

```sql
SELECT family, project_structure, pilot_blocks, confirmation_blocks, decision, reason
FROM assessment ORDER BY family;

SELECT study, material, load_g_l, yield_pct, recovered_g_l
FROM public_capture_metrics ORDER BY study, material;

SELECT panel, scenario, method, complete, n, round(100*recalculated,2) AS concordance_pct
FROM score_check WHERE method IN ('equal','other_panel','simple_count')
ORDER BY panel, scenario, method;

SELECT count(*) AS project_measurements FROM project_observations;
```

## 复现与审阅

使用 Python 3.11，在本目录的上一级，即版本根目录中运行。推荐新建独立环境。[环境版本](../requirements.txt)写明本次实际使用的主要软件。源 CSV 在 evidence，构建过程不访问外部服务。

```sh
python -m pip install -r requirements.txt
python -B methods/ligand_stage34.py --out ./local-review
python -B -m pytest -Werror methods
```

构建器读取 9 个源表并生成公开计算、未填模板和数据库。DuckDB 二进制文件可因物理布局不同而有不同摘要，复建核查比较逻辑内容和 CSV、JSON。下载件本身可按 SHA256SUMS 逐文件校验。

【审阅程序】[商业读数复算](../methods/ligand_stage3.py) · [区组与成本配对](../methods/ligand_stage3_pairs.py) · [验收](../methods/ligand_stage4.py) · [项目另库存档](../methods/ligand_stage4_archive.py) · [评分记录校验](../methods/score_audit.py)

正式审阅检查预登记清洗条件及依据、进料浓度、中期周期、上样量、币种和是否需要台账。同一工况在所有区组一起偏离预登记也会被发现。结果状态如下。

| 状态 | 处置 |
|---|---|
| feasibility_only、pilot_only | 只报告可行性或试点波动 |
| hold_incomplete_or_failed | 保留失败原因。不能用于已验证的功能判断 |
| hold_missing_ledger | 预登记要求的台账尚缺 |
| hold_quality | 质量缺项、超限或出现不合格轮。受影响的确认区组暂停提供费用比较 |
| insufficient_interval_evidence | 区间下限证据不足或无法计算 |
| meets_statistical_criteria_pending_review | 统计标准满足，需人工复核。程序没有产品放行权限 |

软件检查能验证输入一致性。实物身份、批准文件真伪、实际盲法与时间戳都需外部证据。程序拒收格式错误的输入，保留原始记录和更正历史由数据持有人负责。
