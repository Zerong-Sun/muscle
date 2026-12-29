# 非酶蛋白酸碱耐受窗口验收｜可查询实测条件，跨蛋白预测证据不足

2026-12-29，Muscle 首轮。A 至 H 已按[原任务书](../../../prd/alkali/ph_window_tasks/README.md)完成 [26 条验收](acceptance.csv)。现可查询特定材料在已测处理和回调条件下是否达标。40 组回调记录中 37 组能同时使用回收率和组分读数。本轮没有确认能计算恢复比例的固定回调三阶段数据，也没有合格的跨亲本或跨研究验证组。[回调核查](D/README.md) · [恢复证据](B/README.md) · [独立评测](H/decision.md)

[01　八项交付](#tasks) · [02　怎样查询](#query) · [03　入库与去重](#db) · [04　验收与同步](#audit) · [05　待补证据](#next) · [06　来源](#sources)

<a id="tasks"></a>
## 01　每项任务交付了什么？

[任务结果表](task_results.csv)记录分工、交接时间、产出、适用范围与文件摘要。时间是最后一份交接清单的写入时间，采用北京时间。每行的任务字母可打开对应复核报告。

| 任务 | 实际交付 | 通过验收后可以怎样使用 |
|---|---|---|
| [A　主表与去重](A/README.md) | 15 项研究、85 个研究内材料、167 个条件组。物理 194 条，化学 3,743 条 | 可查原读数和分母。80 个材料只有一个 pH。严格时间诊断限 12 个浓度读数 |
| [B　损伤与恢复](B/README.md) | 6 个入口及 3 个速率来源，337 行阶段记录。白蛋白 10 条动态处理臂有 7 条可比首末尺寸 | pH 随时间变化，没有固定回调时钟。195 个复测或候选位置中没有确认可计算恢复比例的三联 |
| [C　碱侧与非抗体](C/README.md) | 105 个碱侧组，69 个研究内材料。补查 5 个工况完整的单点候选 | 受测身份待核。相同背景下可比的纯蛋白碱侧 pH 梯度仍为 0，新增确认亲本为 0 |
| [D　质量与组成](D/README.md) | 25 酸、15 碱，17 个参照。38 组成对，2 组低回收缺组分，另 1 个超百值隔离 | 保留 37 组可用配对。14 篇扩展和 2 份历史面板另记。58 项扩展位置不进主面板 |
| [E　辅助数据](E/README.md) | 五类来源逐级筛查。裂解液严格口径 175 个候选、1,198 个相对读数。108 组跨档热力学索引分为 21、44、43 组 | 各终点分别留存。已核条件表、回调表及 A、B、C、D、F 的来源标识，未知同源性保持隔离 |
| [F　食品与制剂](F/README.md) | 7 篇 78 个位置含 16 个参照。另 5 篇 96 个位置含 73 个图读区间。72 篇完成初筛 | 174 项留在材料层，新增单链标签 0。220 个比较关系涉及共用参照 |
| [G　窗口查询](G/README.md) | 15 个案例均符合预期。原表与质量复核表共 55 次判定一致。另有 6 个内部 pH 留出点和 8 次时间预测 | 对已测条件给出通过、失败或未知。示例阈值只用于测试。预测不能改写实测值 |
| [H　独立评测](H/decision.md) | 102 个研究内身份条目。15 个构型对应 27 个链标题。人工重复、共享对照、传递关联均能检出 | 标题无法证实受测链。合格独立测试折为 0，无法评估跨亲本增益或部署风险 |

**读数高度集中。** 去掉 Kronsbein 一项研究，3,937 条读数降至 385 条，同法可比读数从 3,564 条降至 12 条。评估新模型时，优先看独立研究、材料、处理组和可比轨迹数。[敏感性分析](H/sensitivity.csv)

<a id="query"></a>
## 02　怎样判断一个实测条件是否达标？

以 [Hong 表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12736099/#pharmaceuticals-18-01846-t001) 为例。将稀释校正峰面积相对立即回调参照的回收率设为至少 90%，同时要求离心后上清中的聚集比例至多 5%。PEM 仅 pH 3.5 通过，DENO 在 3.4 和 3.5 通过。DENO 3.45 没有实测，结果为未知。以上均为该流程下的离散条件。[复核依据](D/checks.json)

在项目根目录运行以下命令。Python 3.11 及以上版本可直接查询。

```sh
r=evaluations/2026-12-29/ph_window_runs
python3 "$r/G/window.py" --query '{"study":"Hong_2025","material":"DENO","exposure_ph":3.4,"hours":1,"stage":"post_return","min_recovery_pct":90,"composition":"SEC_aggregate_pct","op":"le","composition_limit_pct":5}'
```

[Siegmund 表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12407640/#t0003) 使用吸光度回收与滤液单体比例，30 组未配置统一阈值。缺组分时，若回收已经明确不合格，返回失败并报告缺项。其余证据不足的情形返回未知。两个来源的回收、过滤和参照均按原文保留。

在相同材料内，隐藏一个内部 pH 的两项真值后，线性插值的回收和聚集平均绝对误差为 1.075 和 5.098 个百分点，最近邻为 5.900 和 10.175 个百分点。只有一个真实通过点。插值仅放行一次，误放行 0／1，最近邻未放行，误放行率不可估。独立的八次时序预测仅针对可溶浓度。[误差与范围](G/baselines.md) · [逐项指标](G/metrics.csv)

<a id="db"></a>
## 03　哪些结果已经入库？

| 副本 | 表和数据行 | 查阅范围 |
|---|---|---|
| [仓库 SQLite](archive/ph_window.sqlite) | 33 张表，1,613 行 | 八项任务、验收条目、来源、许可边界、交接摘要和允许共享的结果 |
| 本地 SQLite 与 DuckDB | 各 55 张表、29,369 行 | 上述内容和 22 份本地明细。目录为 `outputs/properties/ph_window/2026-12-29/`，文件名为 `ph_window.sqlite` 与 `ph_window.duckdb` |

表行数包含审计、排除、拆分、比较和任务记录，不能拿来当训练样本量。两库中原始字段按文本保存，空格位不代填零。数值换算集中在查询视图。原始 [SQLite 和 V10 DuckDB 的摘要](inputs.csv)已再次核对。源库没有追加记录或改写训练资格。主表、补查、回调、辅助和材料证据按 A 至 H 分表保存。

```sql
SELECT task, title, status, passed, result, limitations FROM v_progress ORDER BY task;
SELECT task, criterion, observed, evidence FROM acceptance ORDER BY criterion;
SELECT study_key, scopes, disposition FROM source_reconciliation WHERE n_scopes > 1;
SELECT task, detail FROM v_follow_up ORDER BY task;
```

本地可进一步查询 `v_return_window` 的 40 组实测判定、`v_three_stage` 的阶段缺口、`v_time_diagnostic` 的 8 次前向验证及 `v_c_to_a` 的 1,445 个原记录关联。回调表按来源、材料、参照、pH、时长和分离步骤联合匹配。时序预测的训练和测试读数通过原记录键回连。

[来源核对表](source_reconciliation.csv)按可解析的 DOI 或来源编号归一大小写，145 个标识中有 11 个出现在多个清单。它包含初筛线索，未覆盖全部外库同源关系。Hong 图和表分列，B-Body 的 34 项已有读数不新增，Çelik 8 项中 3 项重复、5 项保留室温与对照缺口。外库另看 [E 的逐源核对](E/source_matches.csv)。

<a id="audit"></a>
## 04　如何复查任务记录、数据库和仓库一致性？

本轮于 2026-12-29 23:06 启动。23:08 在独立研究分支 `research/ph-window-20261229` 提交 [H 评测预案](H/protocol.md)，提交号 `9e3396a`。从同日原始快照复算后，补查查询条件、冲突读数、热力学分终点和回调来源，再复跑 H。仓库分支仅包含本轮研究及所依赖的计划和快照，未将其他本地开发工作合入。

[交付清单](artifacts.csv)记录 90 份分组文件的 SHA-256、行数、表名和共享范围，含 8 份交接记录。仓库保留其中 68 份，另外 22 份只登记摘要。共享版任务书将本机绝对路径改为项目根目录，所需本地路径以文字标出。原交接中输入任务书的摘要按执行时的本地版本保留。库内 `task_events` 保存交接内容及未解事项，时间字段对应交接文件。

- [本地验收记录](archive/local_audit.json)包含 60 项通过、0 项跳过。另有 17 个子测试通过。SQLite、DuckDB 均对照来源逐字段复查，包含重复次数。SQLite 重建文件与原件逐字节一致。
- [仓库验收记录](archive/shared_audit.json)包含 50 项通过、10 项跳过。另有 9 个子测试通过。4 项需要本地食品读数，6 项需要本地旧模型。共享库已独立重建，实测结果及案例从仓库快照回放后与本地摘要一致。
- [数据库测试](test_database.py)另验损坏副本、清单、输入快照及自定义输入。合规范围按来源保留。任务验收没有授予额外的数据使用许可。

```sh
r=evaluations/2026-12-29/ph_window_runs
python3 "$r/database.py" --verify
.venv/bin/python "$r/verify_run.py"
# 以下命令需要完整本地证据、DuckDB 和 PyArrow
.venv/bin/python "$r/verify_run.py" --local
.venv/bin/python "$r/database.py" --local --out "$(mktemp -d)"
```

日常检查使用只读验收命令。新批次在独立目录中重建，保留前版数据库、输入和交接。各任务先完成原始核对，再更新[交接检查](record.py)和[验收台账](ledger.py)，运行[入库脚本](database.py)和[复验脚本](verify_run.py)。构建脚本读取先前交接，不会自动重新审阅文献。

<a id="next"></a>
## 05　下一批证据先补哪些缺口？

以下为后续建议，未计入本批新增样本。

1. **B 与 D 优先核实同批分装、参照和未回收部分。** Skamris 的 18 个候选位置目前仅有图注级依据。D 的 PMC6816434 须确认共享起点和流程差异。PMC6748598 的 20 个位置因正文、表格及构型存在冲突继续隔离。[B 来源](B/screening_log.csv) · [D 来源](D/source_review.csv)
2. **C 补实际暴露条件和身份。** 优先核牛乳球蛋白 B 的加样后 pH、时长和温度。5 个候选条件覆盖两个来源。7 个溶血液图读点仍需复核。部分历史论文仅查到索引或摘要，不能按无数据排除。[C 来源](C/source_review.csv)
3. **F 初筛线索按领域转交。** 72 篇中 29 篇优先复核、32 篇暂缓、11 篇排除。其中 8 条另按 B、C、D 分工登记，仍属初筛。[转交清单](routed_leads.csv)
4. **H 复评前核准独立性。** 需要受测身份明确、方法和分母一致、无共享对照的独立亲本或独立研究。获得这些证据后，才能判断物性和辅助数据是否改善迁移预测。目前不把演示阈值写入设计模型。[决策依据](H/decision.md)

<a id="sources"></a>
## 06　原始依据与许可

[原项目审查](../../../prd/alkali/protein_integrity.md) · [四周计划](../../../prd/alkali/ph_window_plan.md) · [八份任务书及输入](../../../prd/alkali/ph_window_tasks/README.md) · [初始快照与复算方法](../ph_window/README.md) · [原回调表](../ph_window/return.csv) · [来源目录](../ph_window/local_sources.csv) · [查询库校验](archive/verification.json)

回调表按原文转列并补方法、共享参照和质量标志。[Siegmund 等，表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12407640/#t0003)适用 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/)，[Hong 等，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12736099/#pharmaceuticals-18-01846-t001)和 [Del Giudice 等，白蛋白归档](https://doi.org/10.5281/zenodo.13169259)适用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。白蛋白摘列、单位及标志见 [B 说明](B/README.md)。受限附件、原图、原序列和原数据库均未上传。
