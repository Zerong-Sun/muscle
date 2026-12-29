# 非酶蛋白酸碱耐受窗口第二批复核｜新增 113 条证据，严格训练和独立验证均未增组

2026-12-29 至 30 日，按[首批待办](../ph_window_runs/README.md#next)核查恢复轨迹、同背景碱侧梯度和受测身份。以研究分支 `26042b6` 为基线，按[预先登记的规则](protocol.md)复查。**本批新增合格的定时恢复三联 0 组、同背景单蛋白碱侧梯度 0 组，可独立留出验证 0 组。** 这是本轮定向核查的结果，不能外推到全部文献。[计数](results/counts.csv) · [准入](results/admission.csv) · [验证](results/independence.csv)

本批最有用的变化是核实了 16 个旧实验实体的作者报告主链。由此可把已有数据用于限定产品或流程内的分析，分别有 48 个多应力条件和 27 个双指标齐全的处理组。两类数据各有独立的用途和限制，未训练模型，也未把结论写入设计偏好。

[净增](#net) · [恢复](#return) · [碱侧](#base) · [受测身份](#ids) · [独立验证](#holdout) · [下一步](#next) · [入库和复验](#audit) · [来源](#sources)

<a id="net"></a>
## 01　254 个待核位置里，哪些是新增证据？

| 来源 | 待核位置 | 旧库已收 | 新关联 | 去重后新证据 | 作者数值（含参照） | 可确认实体的非参照作者数值 |
|---|---:|---:|---:|---:|---:|---:|
| [恢复及静态对照](recovery/README.md) | 149 | 95 | 54 | 51 | 13 | 10 |
| [碱侧](gradient/README.md) | 53 | 16 | 37 | 37 | 30 | 8 |
| [回调流程](review/README.md) | 52 | 27 | 25 | 25 | 25 | 18 |
| [合计](results/counts.csv) | **254** | **138** | **116** | **113** | **68** | **36** |

按[原库及各层交集](results/dedup_sources.csv)逐项回查研究标识、原始图表位置、处理、材料、阶段和指标。138 个旧位置全部对回原值。新关联中，[Huang 图 8](https://pmc.ncbi.nlm.nih.gov/articles/PMC4651016/#F8)用一句话描述四种材料的共同界限，保留四条关系，合并为一条证据。13 项研究贡献了 113 条证据，包含旧研究中此前未收的 4 个白蛋白静态酸对照。仅在题名筛查出现过的来源按其实际录入位置查重。

- **68 个作者数值**中有 16 个参照，52 个为非参照位置，含原表汇总值和相互制约的组成栏。另有 42 个图读估值、1 个合并界限和 2 条定性结果。连同 1 个估读参照，共有 17 个参照和 96 个非参照位置。[汇总核数](results/integration.json)
- **52 个非参照作者数值**中，36 个能定位到研究内实验实体，其中 25 个同时标有开放使用范围。实体可包括颗粒、复合物和标记样品，不保证单链均一。即使暂时不要求完整链或开放许可，52 个位置中同时有正处理时长和温度的 16 个仍全部来自混合材料。[分层准入表](results/admission.csv)
- 在 254 个位置中进一步放宽筛查，暂不限定背景、许可和完整链，仅按研究与实体归类，仍未发现有完整时温记录的两个不同碱侧 pH，或具备回调 pH 与复测时钟的合格回调点。[检查代码](merge.py)遇到可升级的观测会中止并要求复审。

<a id="return"></a>
## 02　哪些恢复曲线能保留，哪些能算恢复比例？

**本次能补曲线，尚不能算原损伤中恢复了多少。** 三联要求暴露前、暴露中和回调后来自同一可追踪样品或分装，测法、单位和分母一致，处理与复测时间可核。要计算恢复比例，还需能区分真实损伤与测量噪声，并排除分离导致的样品流失。

| 线索 | 本次可保留的内容 | 阻止升级的缺口 |
|---|---|---|
| [GFP 图 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3155373/#f1-ijms-12-04625) | 回调后 30 个荧光变化估读点及 1 条酸中定性记录 | 缺原生基线，荧光变化不能直接折算结构恢复 |
| [白蛋白归档](https://doi.org/10.5281/zenodo.13169259) | 95 个旧位置复核，增加 4 个静态酸对照 | 动态轨迹中 pH 持续变化。零酸对照标注冲突，没有固定回调时钟 |
| [工艺表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6816434/) | 3 个臂共用一个起点，仅 7 个旧位置 | 搅拌和规模不同，逐臂复测时刻不完整 |
| [循环后测量](https://pmc.ncbi.nlm.nih.gov/articles/PMC3399096/#Tab1)和[另一组循环](https://pmc.ncbi.nlm.nih.gov/articles/PMC3502241/) | 11 个均值中有 5 对稀释后观察，另有 14 个对照和终点值 | 冷藏时长不明，稀释时钟不能当回调时钟。两项研究的样品标记和循环次数不同 |

[Skamris 的 18 个图注位置](recovery/README.md#prior)仍无可复读的数值。[表 3B 与正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6748598/)有两处冲突，相关 20 个旧位置继续隔离。[辅助曲线](recovery/README.md#evidence)中 411 个冻滴比例和 276 个粒径分箱坐标只作来源复核。两类记录均未加到净增数。

<a id="base"></a>
## 03　相同背景下，碱侧 pH 还能比较什么？

**最接近目标的是一个 I 型胶原实体的 3 组原位浊度比较。** [图 1b](https://pmc.ncbi.nlm.nih.gov/articles/PMC9967780/#ijms-24-03889-f001)中，监测第 10 分钟能对齐 pH 8、9、10，第 12 和 20 分钟能对齐 pH 9、10。7 个点均复核原图标记。监测起点与调节完成时刻的间隔未获证实，且只有估值。浊度支持组装过程描述，不能据此判断完整链留存率。

[碱侧分组](gradient/comparisons.csv)另列 6 组来自冻猪肉和紫苏分离蛋白的流程内比较。牛乳球蛋白 B 的 6 个旧点仅有原液 pH，旧 C 的其余 5 个候选连同各自参照分开保留。[溶血液图 3](review/README.md#marks)的 7 个点复读均落在原区间。旧热扫描索引的 8 组、30 个值不提供恒温处理时长。

[转交清单](results/routed.csv)的 8 项逐篇处置。另核 [F 方向 25 篇优先原文](results/f_triage.csv)，其中 9 篇混合物、3 篇提取过程和 1 篇乳液具有多档碱侧线索。冻猪肉、紫苏两项已进入本批碱侧表，未重复计数。[大麦研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC7466219/)有分装和中性对照，可另核材料内前后比较。[大豆复合体](https://pmc.ncbi.nlm.nih.gov/articles/PMC9535325/)只提供一档碱侧处理，亚基组成未核。
<a id="ids"></a>
## 04　16 项完整作者链能让哪些旧数据派上用场？

[身份复核](identity/README.md)覆盖旧 H 的 17 项研究、102 个材料键和 3,977 个记录键。16 项达到论文明确关联的完整主链层级，86 项确认到实验实体。另查 B 的 4 个配置和 C 的 5 个样品，均只到实体层。没有一项能证明实物批次的确切加工与修饰组成。旧版按参考链重建的 1 项本次按起始样品证据归为实体，历史分类保留。

| 旧数据及使用边界 | 按[重新核数表](results/reclassified.csv)可用的读数 | 适合的问题 |
|---|---|---|
| [Kronsbein 等](https://doi.org/10.1016/j.ijbiomac.2026.152614)，补图 S19 与 mmc5，1 个商品主链，CC BY 4.0 | 48 个条件 × 74 个指标，共 3,552 个旧值。其中 96 个物理、3,456 个化学读数。1,008 个多位点合并值不可拆分 | 同一产品多应力条件下按原指标比较。16 个碱侧条件中，pH 8 和 9 找不到温度、时间、光照、葡萄糖和氧化剂都相同的配对 |
| [Siegmund 等表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12407640/#t0003)，补充说明 SM1025 指向 SM1024，15 个构型，CC BY-NC 4.0 | 30 个处理组，回收率 29 个、过滤后单体比例 28 个，共 57 个旧读数。**双指标同组齐全 27 组**，酸侧 13、碱侧 14 | 仅限非商业、同流程内分别分析两个指标。室温无精确数值，回调至复测的时间不明。单体比例的分母是过滤后样品，不能代替原样总量 |

两项合计 3,609 个有明确使用边界的旧读数。完整链依据来自论文及附件，未逐批测序。旧数据补齐身份不产生新观测。朴素地把 3,609 个数当成同一预测目标，会混合样品、方法和分母。

<a id="holdout"></a>
## 05　为什么本轮不能独立验证？

[隔离检查](results/independence.csv)先按处理阶段、方法、终点、单位、分母及必要的位点区分任务。单一产品有 74 个指标，固定流程的回收率和单体比例各算 1 个。可比的 **76 个指标各至多有 1 个可用独立组**。两个来源共享免疫球蛋白相关背景，按预案保守合并。不同研究的测量口径也无法互为留出组。

[分组实现](isolation.py)把亲本、处理轨迹、共用参照、重复来源的直接和间接关系一并隔离。跨研究测试额外按来源合组。3,977 个旧键加 113 条新证据构成 4,090 行审计索引，含读数、处理组和来源陈述，不能作为训练样本总数。新亲本和新研究两种方案均无可执行的拆分，**实际分给训练 0 组、验证 0 组，性能无法估计**。合成的[14 项隔离检查](results/artificial_checks.csv)另验证了直接重合、间接重合及研究边界。

<a id="next"></a>
## 06　下一步优先追回哪些原始记录？

以下是建议的下一轮工作顺序，周期从取得对应原始材料开始计算。未向作者发信。

| 负责人 | 时限与交付 | 验收条件 |
|---|---|---|
| C 组 | 第 1 天对照胶原图 1b 整理原始浊度表、重复编号和计时说明 | 可回连七个标记，能确定暴露起点、实际 pH 和配方。先限于组装指标 |
| B、D 组 | 第 1–2 天优先核 Skamris 读数、流程分装图、过滤前后总量与复测时间 | 同臂三阶段、同分母及时间齐备方可升为候选。保留冲突值，取得更正再复判 |
| 身份与验证组 | 第 3 天核第二个同指标来源，交付逐指标的无重叠拆分表 | 证明受测链和独立亲本，不共享对照，训练与验证两侧均有整组。未达标则继续标为不可评价 |

<a id="audit"></a>
## 07　怎样查询数据库和复验结果？

[任务记录](tasks.csv)和[18 条验收](checks.csv)覆盖 8 个工作包。交接和核数通过表示复核工作已完成。每个方向的数据是否可用于训练另见[准入表](results/admission.csv)。原始训练库、上一版快照和模型均未修改。

| 查询入口 | 可查范围 |
|---|---|
| [仓库 SQLite](archive/ph_window.sqlite)与[校验记录](archive/verification.json) | 58 张表，含旧版 33 张表。查 `v2_progress`、`p2_counts`、`p2_admission`、`p2_reclassified`、`p2_independence` |
| 本地 `outputs/properties/ph_window/2026-12-30/` 的 `ph_window.sqlite` 和 `ph_window.duckdb` | 各 102 张表，含旧版 55 张表。`v2_new_evidence` 每条证据取一条代表关系。合并界限须按 `fact_id` 回查 `p2_evidence` 的四个材料。`p2_group_checks` 保留 86 组核查与排除理由 |
| 本地 `v2_within_protocol` | 仅列通过原指标质控的旧读数。查询时按 `admission` 和 `task_key` 拆开。可按 `record_id` 回到 `p2_membership`、`a_registry` 或 D 的处理组键 |
| [交付清单](manifest.csv)与[复验回执](archive/validation.json) | 52 项共享输入和产物、22 项本地明细。SHA-256 对照交接版本。库文件、报告与回执另存。原附件、序列及受限明细留在本地 |

两种本地数据库逐字段对照上一版和本轮 CSV。新表统一使用文本字段保存原始表示，数值计算前须排除空值并转换类型。以下查询可在本地两套库执行。

```sql
SELECT admission, COUNT(DISTINCT group_id) AS groups_seen,
       COUNT(DISTINCT task_key) AS indicators, COUNT(*) AS readings
FROM v2_within_protocol GROUP BY admission;

SELECT quality, stage, COUNT(*) AS facts
FROM v2_new_evidence GROUP BY quality, stage ORDER BY quality, stage;
```

本地通过 70 项测试及 17 个子测试。独立研究分支通过 58 项及 9 个子测试，跳过 2 项本批明细、4 项上批食品明细和 6 项旧模型测试。共享 SQLite 从空目录重建后与提交版逐字节相同。本地测试还比较中央重新生成的 11 份文件、核对附件摘要并验证人为篡改能被发现。

```sh
n=evaluations/2026-12-29/ph_window_followup
python3 "$n/database_followup.py" --verify
# 以下命令需要本地完整证据和项目环境
.venv/bin/python "$n/database_followup.py" --local --verify
.venv/bin/python "$n/merge.py" --out "$(mktemp -d)"
.venv/bin/python -m pytest -o addopts= -q "$n" evaluations/2026-12-29/ph_window_runs \
  tests/test_alkali_ph_tolerance_profile.py tests/test_alkali_endpoint_registry.py
```

<a id="sources"></a>
## 08　原始来源及使用范围

主要依据见[恢复来源与许可](recovery/sources.csv)、[碱侧原文及版本](gradient/xml_manifest.csv)、[流程来源](review/sources.csv)、[身份附件与定位](identity/sources.csv)和[食品优先文献](results/f_triage.csv)。部分原刊限制自动访问，可按 DOI、PMCID、表号和附件名复核。来源许可逐项保留，未核实使用范围的行继续隔离。

[原始输入库摘要](../ph_window_runs/inputs.csv) · [首批验收](../ph_window_runs/README.md) · [独立性预案](../ph_window_runs/H/protocol.md) · [汇总代码](merge.py) · [身份与旧值连接](linkage.py) · [建库与验收代码](database_followup.py) · [回归测试](test_followup.py)
