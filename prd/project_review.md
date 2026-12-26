# Muscle 项目审查与阶段计划｜用 AI 蛋白质设计的实测结果检验环境评分

2026 年 12 月 26 日修订。**在设计模型、任务和预算相同的条件下，引入环境评分后，最终入选的 AI 蛋白质设计能否在目标环境下保留更多功能？** 评分可以用于设计过程中的动态偏置，也可以与设计模型共同评价结果。两条路径采用同一套验收标准。

**第三阶段已独立运行四组评价，完整生成成本仍待核。** 320 次动态与静态配对中，159 次原始分数改变，只有 29 次影响加权方向，这些变化均未改变当步概率最高的选项。四组在相同评价预算上限下共运行 80 次。联合评价在 20 项中只改变 1 项入选，对应历史残活均值低 32 个百分点。20 项复用 5 个来源，不能当作 20 个独立实验。独立确认仍为 0 组。[本轮核查](../evaluations/2026-12-26/phase3_execution/README.md) · [六项审查与修复清单](../evaluations/2026-12-26/phase3_execution/REVIEW.md) · [成本记录](../evaluations/2026-12-26/phase3_execution/accounting.csv) · [原验收规则](../evaluations/2026-12-26/phase2/README.md#acceptance)

[创新性](#novelty) · [现有证据](#evidence) · [目标与验收](#objective) · [阶段计划](#plan) · [复算与来源](#sources)

<a id="novelty"></a>

## 哪些贡献值得写进论文

**最值得检验的贡献是把跨环境的实测差距追踪到最终设计的功能收益。** 先用同一对工业酶的多条件读数检验分数，再追查分数是否改变设计选择，以及最终入选结果在独立测量中保留了多少功能。以下是与相关研究的比较，未作首创性认定。

| 方向 | 已有工作 | 对 Muscle 的判断 |
|---|---|---|
| 数据与复核 | [FireProtDB](https://loschmidt.chemi.muni.cz/fireprotdb/help/) 可按 pH 查稳定性测量。[OrganiZymeDB](https://organizymedb.org/about) 已整理有机溶剂下的酶功能、稳定性与配对参照 | **最有潜力。** 交付物应让读者从一次误选追溯到原始表图，查清谁与谁可比，哪些比较因证据不足被排除。需证明独立来源覆盖与复用价值 |
| 条件预测 | [PON-Tm](https://pmc.ncbi.nlm.nih.gov/articles/PMC11313349/) 已把 pH 和亲本热转变温度纳入模型，预测突变引起的热转变温度变化 | **科学问题清楚，模型贡献待证。** 要在同一对材料上检验换环境后的功能差距。跨论文排序高分不能代替这项检验 |
| 偏好与生成 | [ProteinMPNN](https://github.com/dauparas/ProteinMPNN) 已提供逐位偏置接口。[ProteinDPO](https://pubmed.ncbi.nlm.nih.gov/42601461/) 已用实验偏好引导生成模型 | **工程实现有价值。** 对照回放能定位单点排序与组合选择之间的偏差。暂不主张生成算法突破或新序列性能改善 |
| 决策评测 | [Ding 等预印本](https://www.biorxiv.org/content/10.64898/2026.10.13.758966v1) 已研究等成本条件下模型与新增测量对决策的价值 | **值得检验的贡献**是把特定处理后的残活损失、读图不确定性和信息截止时间放在同一批完整对照中检验。仅提出固定预算评测，区分度有限 |

首篇研究报告可以回答一个具体问题。**为什么单点排序更准，最终选择却可能没有改善？** 例如，BacPelA 的排序一致率从核模型的 33.33% 提高到温度加权的 100%，但原版生成器的选择已经高度集中，加入偏置后 32 次回放没有一次改变选择。排序改善在这里没有转化成收益。[逐篇排序](../evaluations/2026-12-25/alkali_weighting/per_paper.csv) · [逐酶对照](../evaluations/2026-12-26/alkali_sampling/README.md#panel)

<a id="evidence"></a>

## 84.26% 的排序一致率说明了什么

**单点排序的优势取决于怎样划分研究。** 两批合计 106 次同条件单点比较，实测区间能分高低的有 81 次，覆盖 76.4%。原始比较涉及 39 对材料，其中可判记录覆盖 9 个研究编号、15 个位点、37 对序列。每轮把一篇论文留在训练集之外，只用它来评估。先算每对序列在各条件下的平均正确率，再在每篇内平均各对，最后平均九篇，得到 84.26%。[旧批纳入](../evaluations/2026-12-16/single_substitution/single.csv) · [旧批排除](../evaluations/2026-12-16/single_substitution/excluded.csv) · [新增批](../evaluations/2026-12-25/alkali_external/comparisons.csv)

本次按[原验证方案](alkali/scoring_proteinmpnn.md#plan)补查错选代价。温度加权组合了理化模型与蛋白质语言模型 ESM 的方向判断。下表复用了三种分组方式各自保存的预测，均在同样的 81 次比较上按论文等权汇总。[逐条预测](../evaluations/2026-12-25/alkali_weighting/folds.csv) · [本次复算](../evaluations/2026-12-26/project_review/summary.json)

| 留出方式与方法 | 方向一致率 | 按最小差距加权的一致率 | 平均错选损失下限 |
|---|---:|---:|---:|
| 逐篇，温度加权 | 84.26% | 85.48% | 4.80 个百分点 |
| 逐篇，理化核模型 | 78.70% | 79.40% | 5.68 个百分点 |
| 逐家族，温度加权 | 71.91% | 70.32% | 5.24 个百分点 |
| 逐家族，温度、pH 与家族联合加权 | 83.40% | 80.19% | 4.93 个百分点 |
| 合并 GH10 与 GH11 后整组留出，温度加权 | 76.85% | 75.26% | 8.23 个百分点 |
| 同上，单独使用 ESM | 76.85% | 75.26% | 8.23 个百分点 |

后两列用实测区间之间的最小间距。每篇内，排错记该间距，排对记零，并列计半。总损失除以可判次数得到平均损失下限，用 1 减总损失占总间距的比例得到加权一致率。两法的损失下限之差不能当作保证能挽回的活性。不可判的 25 次单列，未当作正确。此项为事后复核。

逐篇留出时，温度加权比核模型高 **5.56 个百分点**，分到各篇是 2 胜、6 平、1 负。删除一篇再重拟合，9 轮中只有 5 轮超过当轮最强单模型。把两个木聚糖酶家族合并隔离后，温度加权与 ESM 的 **81 次判断全部相同**。使用过这批资料挑选加权方案，结果仍属开发证据。[逐篇成绩](../evaluations/2026-12-25/alkali_weighting/per_paper.csv) · [删篇重拟合](../evaluations/2026-12-25/alkali_weighting/stress.csv)

**原排序成绩没有检验同一对材料的温度响应。** 原 81 次可判比较中，每篇只有一个暴露温度。高温分歧来自不同家族的两篇论文，温度与来源混在一起。当前偏置中的 pH 和时长在同条件相减后不改变相对排序。[模型适用范围](../datasets/alkaliprotein/mpnn_bias/README.md#limits)

原 12 对跨 pH 材料中有 3 对出现相反的实测次序，温度加权均未识别。复核后，XynA-01 和 BSP165-03 在相同缓冲体系内也出现反转。XynA-03 同时更换了缓冲体系。BSP165 的归一化仍待核实。独立代理复读也观察到 XynA-02 的次序变化，缺少旧预测，不计入旧模型漏判。BSP165-03 在 pH 9.5 的两次读数分处可辨阈值两侧。[机器复核与分歧](../evaluations/2026-12-26/phase1/README.md#open) [逐行反例](../evaluations/2026-12-26/paired_evidence/switches.csv) · [原始限制](../evaluations/2026-12-25/alkali_external/README.md#data)

**补录只扩展证据，没有重算旧成绩。** 原 37 对中跨 pH 可辨的有 21 对，跨温度可辨的有 2 对。 回查 14 个研究编号，转录 159 条图上读数。扣除旧表已有的 10 次比较，补充 123 次同条件比较，包括 78 次 pH 比较和 45 次温度比较。只有 63 次来自原任务的 XynR 和 XynA，其余 60 次为其他材料或协议不完整的记录。新的图读数按每侧 3 个百分点做敏感性检查，旧数据保留原区间口径。[来源登记](../evaluations/2026-12-26/paired_evidence/sources.csv) · [逐对读数](../evaluations/2026-12-26/paired_evidence/pairs.csv)

[原文图 2 和图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10987496/)显示，XynR-05 和 XynR-06 均有多个温度和多个 pH 下的可辨读数。两者在所录最低、最高温度之间的残活差距分别变化约 −3 和 +7 个百分点，均落在四次读数合计可能偏移的 ±12 个百分点内。两组曲线的处理协议不同。现阶段可以复核两条轴各自的变化，尚无法确认温度响应，也无法分离温度与 pH 的交互作用。[逐对覆盖](../evaluations/2026-12-26/paired_evidence/coverage.csv)

**扩检的主要限制是热处理时的 pH 记录。** 另从 9 篇归档论文摘录 98 次温度比较和 52 次 pH 比较，暂按 8 个团队组整理。15 对有多个共同温度，要求处理 pH 数值相同且至少两个温度能分出高低后仅余 3 对。仅 TaBglI 的一对也具备同等条件的跨 pH 读数。不同亲本另列，原 37 对中尚缺的 35 对仍保留缺口。两批均为开发资料。[扩检范围](../evaluations/2026-12-26/phase1/README.md#search) · [逐对覆盖](../evaluations/2026-12-26/phase1/coverage.csv) · [原来源缺口](../evaluations/2026-12-26/phase1/targets.csv)

**两组盲测候选都不能作为独立确认。** B04 的作者标识与历史筛查文献一致，尚无证据表明该旧文实际用于训练。B05 的亲本来源不同，同酶类的开发记录有 16 条，同名作者身份未确认。两组没有读出结果。公开资料将来只作有关联的外部观察，最终设计收益以事先锁定且未参与选择的独立测量为准。[来源复查](../evaluations/2026-12-26/phase2/README.md#identity)

**改变采样偏好尚未带来稳定的功能收益。** 12 月 26 日的本地修订版先限定文献已测组合。原版与偏置版在 160 对中只有 5 对选择不同，回查残活均值为 64.22% 与 64.09%。静态和动态在限定与开放两组共 320 对中选出的序列完全相同。两种酶只有一个可变位点，实际能检验动态更新的只有三种。[采样回放](../evaluations/2026-12-26/alkali_sampling/README.md#panel) · [动态结果](../evaluations/2026-12-26/alkali_dynamic/README.md#comparison)

按选择概率加权历史读数，当前权重比原版低 **0.41 个百分点**，逐篇留出后高 **0.10 个百分点**。本次固定留出预测，每次去掉一种酶重算均值，差值从 **−0.68 到 +0.94 个百分点**。去掉 GlcDH 时最低，去掉 BSP165 时最高。仅考虑读图区间，五种酶的留出差值范围为 −0.19 到 +0.39 个百分点。这两种范围分别反映样本构成和读图误差，均不能解释为统计置信区间。开放组只有 95/160 对能查全实测值，整体收益未知。[逐工况表](../evaluations/2026-12-26/alkali_dynamic/conditions.csv) · [读图边界](../evaluations/2026-12-26/alkali_sampling/aggregate.csv)

**单名额回放中，原始分数变化未转化为动态更新的额外收益。** 在允许范围内，159 次原始分数变化中有 29 次传递到加权方向，没有一次改变动态相对静态的输出。相对原版，10 个任务范围的去重输出集合均相同。限定组 5 项任务的四臂回放均指向共同编号，其中 1 项对平局处理敏感。开放组 5 项中只有 3 项能查齐单名额对应的历史读数。唯一改变入选的任务，动态对原版在 4 次删种子分析中仅 1 次仍有差异。开放组不报整体收益。[逐任务结果](../evaluations/2026-12-26/phase3/contrasts.csv) · [失败与缺测](../evaluations/2026-12-26/phase3/README.md#failures) · [跨环境复核](../evaluations/2026-12-26/phase3/README.md#axes)

**为什么改变分数仍选到同一条记录？** 128 次只有一步，33 次在最后一步之前背景不变，130 次分差改变但加权方向未变。其余 29 次发生方向变化的选项，静态概率合计每步最高约为 0.00022%。在单名额回放中，原版与动态的 20 项对照有 15 项仅凭频次领先数就能判定首选不会改变。联合评价的 20 项中，8 项只有一个编号，9 项两种偏好相容，2 项打平后仍保留原版。唯一改变入选的是原来的 H05 开放组。[评分变化路径](../evaluations/2026-12-26/phase3_execution/README.md#path) · [单名额原因](../evaluations/2026-12-26/phase3_execution/diagnosis.csv)

**等预算结论限于评价环节。** 每组每项使用 32 个位置、1 个名额、零重试和 1 毫秒 CPU 上限。10 项使用真实历史输出，10 项从两套归档平均概率中重新统计抽样。所有评价都在共同上限内，逐项与原版实耗比较时，仅 2 项的其他三组全部不超原版。没有重跑生成模型。本轮计时不能作为阶段二要求的全流程成本凭证。[预算核查](../evaluations/2026-12-26/phase3_execution/README.md#budget) · [四组对照](../evaluations/2026-12-26/phase3_execution/effects.csv)

<a id="objective"></a>

## 怎样判断环境评分确实改善了最终设计

**首个应用目标是工业酶处理后的功能保留。** 以同一材料处理前的活性为分母，实测处理后还保留多少活性。评价时把设计模型的输出、最终入选名单和独立实测结果分开保存。残活比例不能代替绝对产量、树脂寿命或其他任务的功能终点。

**最终主指标是等预算下入选设计的平均实测残活差，单位为百分点。** 每个任务在相同名额和测量预算下，计算引入评分的方案与原版设计模型各自入选结果的平均残活，再用前者减后者。先按事先约定的环境权重在任务内汇总，再在独立来源组内汇总，最后组间等权。共同入选者保留在两边，单独统计名单重合、无法测量和实测缺失。本版每臂每任务固定 32 个输出位置、1 个入选名额，同等算力和测量上限。温度与 pH 各占一半，轴内各水平等权。全体入选所需测量须 100% 齐全，否则只报告覆盖与失败原因。[响应与预算规则](../evaluations/2026-12-26/phase2/README.md#response)

| 验证环节 | 要回答的问题 | 作为证据的条件 |
|---|---|---|
| 环境评分 | 换环境后，同一对变体的实测差距变化了多少 | 在同一对内计算两次残活差的变化，比较预测误差与“差距不变”的误差。只给方向的评分单列错选损失与漏判的反转。温度和 pH 分开报告 |
| 设计响应 | 评分进入设计流程后，最终结果有没有改变 | 动态偏置指设计过程中随当前结果更新偏好。联合评价指把环境评分和设计模型结果放在一起评估。两条路径各自与原版比较，动态路径另与静态偏置比较。记录输出变化、入选名单变化和重复比例 |
| 实测功能 | 变化是否让最终设计在目标环境下有可复现的收益 | 使用未参与方法选择的独立实测结果。对相同入选名额、预算和信息截止时间报告组间差异、区间、缺失率与失败案例。设计模型自身的分数和历史回放只能解释过程 |

排序阶段仍报告平均错选损失。按同一对、同一来源组、不同来源组逐层等权，计算固定对照与候选方法的损失差。区间读数以中点汇总，再检查整个区间内改善方向能否反转。拒判沿用固定对照，另报可判率和作答率。排序改善只支持该中间环节。

| 其他研究方向 | 现有证据与处置建议 |
|---|---|
| 绝对残活与热稳定性 | 62 条碱后记录的交互模型，差值区间误差为 31.90 个百分点，工况对照为 32.10。跨 pH 热转变温度差距变化的 857 个开发比较仅来自 9 组，联合模型误差 2.189 °C，零变化为 2.181 °C。保留对照，暂不承诺改善幅度。[残活](../evaluations/2026-12-16/training.md) · [热转变](../evaluations/2026-12-18/models_v6/README.md) |
| 已测一次后的预测与预警 | v0.10 在 11 篇中预测高温下相对参照的半衰期自然对数比。沿用低温比值的平均绝对误差为 0.452，使用其他研究中位数为 0.636，差异区间跨零。v0.59 的 25 篇旧研究中，推迟测量使两温度下末次残活差的预测误差降低 4.55 个百分点，截止时间相同再加一次早期读数仅降低 0.05 个百分点。单独核算等待时间和成本。[v0.10](../evaluations/2026-12-19/v10/transport.csv) · [v0.59 本地包](../outputs/properties/v59/Muscle-v0.59-local.zip) |
| 新资料能否复现 | v0.65 新增 6 篇、19 对温度，两温度间残活差的预测误差为 9.76 个百分点，简单衰减为 9.48。v0.68 新增多温组有 17 个可预警条件、零次低活性事件，只能检查误报。预警依赖早期实测，不能外推到未测序列。[v0.65 本地包](../outputs/properties/v65/Muscle-v0.65-local.zip) · [v0.68 本地包](../outputs/properties/v68/Muscle-v0.68-local.zip) |
| 化学监督、分子动力学与压力 | 一篇研究两种材料的结合误差，加入化学监督为 16.81 个百分点，工况对照为 15.47。压力支线中分子动力学（MD）的收益随分析时段改变。保留数据，待同一批材料有配套读数时再判断独立贡献。[化学复核](../evaluations/2026-12-18/v6/README.md#chem) · [v0.33 本地包](../outputs/properties/v33/Muscle-v0.33-local.zip) |
| 亲和配基 | 七个来源中，冻结校准按来源等权领先，合并全部比较后四项等权领先。单列配基目标和参照，不与酶残活合并。[配基复核](../evaluations/2026-12-21/retention/README.md) |

<a id="plan"></a>

## 按什么条件进入下一阶段

**本计划按证据是否齐备推进，不设固定周数。** 表中岗位为建议分工。每次改变评价口径都保留旧结果并登记原因。已经查看结果的材料继续用作开发和失败复核。

| 阶段与状态 | 谁在何时交付什么 | 通过条件与未通过时的处理 |
|---|---|---|
| 一　核实配对证据，已交付 | 数据负责人已整理[来源](../evaluations/2026-12-26/paired_evidence/sources.csv)、[39 对缺口](../evaluations/2026-12-26/paired_evidence/gaps.csv)、[失败案例](../evaluations/2026-12-26/paired_evidence/README.md#failures)和[扩展配对](../evaluations/2026-12-26/phase1/paired.csv)。独立代理已复读关键图表 39 行，单列为[机器复核](../evaluations/2026-12-26/phase1/README.md#open) | 原 106 次比较、25 次不可判和 3 对反转已对账。没有第二位人类读者确认。遮挡、阈值分歧或协议不清的记录只作描述。原 35 对仍缺温度证据，后续补录单独登记 |
| 二　独立性核查及规则冻结，已交付 | 数据负责人核对两组候选的团队、亲本、同源线索与适用范围。评估负责人锁定[验证方案](../evaluations/2026-12-26/phase2/README.md)、[规则参数](../evaluations/2026-12-26/phase2/protocol.json)和[核查清单](../evaluations/2026-12-26/phase2/lock.json) | 两组均继续封存。当前可核对匿名回放，正式确认前须补齐[登记表](../evaluations/2026-12-26/phase2/registration.csv)中的实际成本、复测误差、先导波动和独立来源证明 |
| 三　四组独立评价已运行，全流程验收待核 | 已交付[原因分析](../evaluations/2026-12-26/phase3_execution/README.md#decision)、[80 次执行回执](../evaluations/2026-12-26/phase3_execution/receipts.jsonl)、[预算与缺测](../evaluations/2026-12-26/phase3_execution/accounting.csv)及[前次历史核查](../evaluations/2026-12-26/phase3/README.md) | 修复后按原输入复算，[80 次决策一致](../evaluations/2026-12-26/phase3_execution/verification/complete.json)。正式合格仍为 0 项。项目负责人核定预算，模型负责人提交同硬件、含生成及评分的逐臂成本和实测揭示前锁定的实际名单。评估负责人逐项对照[资格和预算](../evaluations/2026-12-26/phase3_execution/README.md#audit)。缺测不记零，不能用统计抽样替代实际生成 |
| 四　独立验证最终功能，未开始 | 独立评估人员在名单锁定且确认来源足够后，一次性核对独立实测结果。项目负责人据逐组差值、敏感性与失败报告决定适用范围 | 相对原版的实测收益通过下述判据，才支持对应任务的可靠性主张。若要主张动态更新本身有贡献，还需通过与静态偏置的直接对照。证据不足时保留原版作为默认对照 |

**最终判据。** 主比较固定为动态偏置对原版，使用独立组平均实测残活差的双侧 95% t 置信区间。下界严格高于最低有用收益 δ、删任一组后收益仍为正、实测完整且预算合规才通过。只有主比较通过，才按相同规则检验动态对静态是否有额外收益。联合评价对原版、静态对原版均作探索性比较。评分改善但入选不变时，入选收益为零。[验收顺序](../evaluations/2026-12-26/phase2/README.md#acceptance)

沿用[原计划第 9 节](multienvironment_dry_plan_2026-12-17.md#s9)的独立分组原则。研究下限 δ 为 3 个百分点，正式值还要取复测误差和成本换算门槛中的最大值。至少需要 34 个独立组，先导波动更大时按固定功效公式上调。下限来自读图偏差和历史回放压力测试，尚未得到实际业务价值或复测数据支持。当前不能主张设计收益已经得到验证。[门槛依据及模拟](../evaluations/2026-12-26/phase2/README.md#planning)

<a id="sources"></a>

## 如何复算，哪些材料只在本机

标为本地包或位于 `outputs/` 下的链接指向工作区历史原件，未随仓库分发。核查本轮四组决策只需仓库中的[复算材料](../evaluations/2026-12-26/phase3_execution/REVIEW.md#sources)。

本次审查以 Git 提交 `3beeb61` 为基础，另核对 12 月 26 日尚未纳入版本控制的回放结果，以及本机压缩包中的部分报告和汇总表。v0.10 以后的部分报告留在 `outputs/`。版本间复用论文和读数，不能累加样本量。未重训模型、生成新序列或进行新实验。

在仓库根目录运行 `python3 -B evaluations/2026-12-26/project_review/audit.py`，将标准输出与 [summary.json](../evaluations/2026-12-26/project_review/summary.json) 比较。只需 Python 3.11 标准库。没有本机标签快照时省略最小差距与损失，没有本地回放表时省略采样部分。统计表中的 `dynamic` 在排序部分指三变量加权，在采样部分指逐位更新。两者是不同试验。

- [修复前计划 project_review_2026-12-26_v6.md](project_review_2026-12-26_v6.md) 保留本轮软件核查前的验收状态。问题与复算结果见 [REVIEW.md](../evaluations/2026-12-26/phase3_execution/REVIEW.md)。
- [第三阶段首轮归档 project_review_2026-12-26_v5.md](project_review_2026-12-26_v5.md) 保留本轮独立评价前的计划。新增材料见 [phase3_execution/README.md](../evaluations/2026-12-26/phase3_execution/README.md)、[protocol.json](../evaluations/2026-12-26/phase3_execution/protocol.json)、[summary.json](../evaluations/2026-12-26/phase3_execution/summary.json) 和 [budget_check.csv](../evaluations/2026-12-26/phase3_execution/budget_check.csv)。
- [阶段二归档 project_review_2026-12-26_v4.md](project_review_2026-12-26_v4.md) 保留本次回放前的计划。第三阶段材料见 [phase3/README.md](../evaluations/2026-12-26/phase3/README.md)、[rules.json](../evaluations/2026-12-26/phase3/rules.json)、[summary.json](../evaluations/2026-12-26/phase3/summary.json) 和 [test_phase3.py](../evaluations/2026-12-26/phase3/test_phase3.py)。
- [阶段一归档 project_review_2026-12-26_v3.md](project_review_2026-12-26_v3.md) 保留此次身份复核前的状态。阶段二见 [phase2/README.md](../evaluations/2026-12-26/phase2/README.md#files)、[identity.json](../evaluations/2026-12-26/phase2/identity.json)、[planning.json](../evaluations/2026-12-26/phase2/planning.json) 和 [assessment.py](../evaluations/2026-12-26/phase2/assessment.py)。
- [扩检前版本 project_review_2026-12-26_v2.md](project_review_2026-12-26_v2.md) 保留扩检前的阶段计划。新增资料见 [phase1/README.md](../evaluations/2026-12-26/phase1/README.md#files)、[团队与亲本清单](../evaluations/2026-12-26/phase1/development.csv)、[保留来源](../evaluations/2026-12-26/phase1/holdout/decisions.csv)和[复读对账表](../evaluations/2026-12-26/phase1/reader_comparison.csv)。
- 本版替代[首版 project_review_2026-12-26_v1.md](project_review_2026-12-26_v1.md)中的四周安排。配对补录见 [paired_evidence/README.md](../evaluations/2026-12-26/paired_evidence/README.md#files)、[sources.csv](../evaluations/2026-12-26/paired_evidence/sources.csv) 和 [summary.json](../evaluations/2026-12-26/paired_evidence/summary.json)。在根目录运行 `python3 -B evaluations/2026-12-26/paired_evidence/audit.py` 检查派生表。
- 研究范围见[项目 README.md](../README.md)、[conditioned_protein_properties.md](conditioned_protein_properties.md)、[multienvironment_dry_plan_2026-12-17.md](multienvironment_dry_plan_2026-12-17.md) 和 [scoring_proteinmpnn.md](alkali/scoring_proteinmpnn.md)。
- 排序复算使用 [single.csv](../evaluations/2026-12-16/single_substitution/single.csv)、[excluded.csv](../evaluations/2026-12-16/single_substitution/excluded.csv)、[comparisons.csv](../evaluations/2026-12-25/alkali_external/comparisons.csv)、[folds.csv](../evaluations/2026-12-25/alkali_weighting/folds.csv)、[fig4c.csv](../evaluations/2026-12-25/alkali_external/fig4c.csv) 以及本机 [observations.csv](../outputs/alkali-mac-training/views/observations.csv) 和 [public_residual_reference.csv](../outputs/alkali-mac-training/optimization-v2/reference-catalog/public_residual_reference.csv)。分组与敏感性另见 [per_paper.csv](../evaluations/2026-12-25/alkali_weighting/per_paper.csv)、[stress.csv](../evaluations/2026-12-25/alkali_weighting/stress.csv)。
- 采样复算使用 [draws.csv](../evaluations/2026-12-26/alkali_dynamic/draws.csv)、[conditions.csv](../evaluations/2026-12-26/alkali_dynamic/conditions.csv)，交叉核对 [expected.csv](../evaluations/2026-12-26/alkali_dynamic/expected.csv)、[aggregate.csv](../evaluations/2026-12-26/alkali_sampling/aggregate.csv)。[本次复算程序 audit.py](../evaluations/2026-12-26/project_review/audit.py) 只读取已有表格。
- 其他任务见 [training.md](../evaluations/2026-12-16/training.md)、[models_v6/README.md](../evaluations/2026-12-18/models_v6/README.md)、[v6/README.md](../evaluations/2026-12-18/v6/README.md)、[transport.csv](../evaluations/2026-12-19/v10/transport.csv)、[retention/README.md](../evaluations/2026-12-21/retention/README.md)。本机归档查各包内的 README.md 与分析表，[Muscle-v0.33-local.zip](../outputs/properties/v33/Muscle-v0.33-local.zip)、[Muscle-v0.59-local.zip](../outputs/properties/v59/Muscle-v0.59-local.zip)、[Muscle-v0.65-local.zip](../outputs/properties/v65/Muscle-v0.65-local.zip)、[Muscle-v0.68-local.zip](../outputs/properties/v68/Muscle-v0.68-local.zip)。
- 外部对照见 [FireProtDB 使用指南](https://loschmidt.chemi.muni.cz/fireprotdb/help/)、[OrganiZymeDB 数据说明](https://organizymedb.org/about)、[PON-Tm 第 2 节](https://pmc.ncbi.nlm.nih.gov/articles/PMC11313349/)、[ProteinMPNN 官方仓库](https://github.com/dauparas/ProteinMPNN)、[ProteinDPO 论文摘要](https://pubmed.ncbi.nlm.nih.gov/42601461/) 和 [Ding 等的决策评测预印本](https://www.biorxiv.org/content/10.64898/2026.10.13.758966v1)。
