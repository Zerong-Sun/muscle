# Muscle 项目审查｜先检验错选损失，暂缓扩大序列设计

2026 年 12 月 26 日。同一对蛋白质变体换了环境，功能差距会怎样变化？这是 Muscle 的长期研究问题。**建议继续建设工业酶评测基准。下一轮集中检验现有评分能否在未参与开发的研究中减少选错变体造成的残余活性损失。**

温度加权在九篇论文中的排序方向一致率为 **84.26%**。这批数据没有同一对序列跨温度的可判比较。五种酶的历史回放中，逐篇留出后的平均收益只有 **+0.10 个百分点**，去掉一种酶就可能变号。建议默认沿用原版 ProteinMPNN，调整其选择概率的偏置方案只用于研究。[九篇复算](../evaluations/2026-12-26/project_review/summary.json) · [五种酶的逐项结果](../evaluations/2026-12-26/alkali_dynamic/expected.csv)

[创新性](#novelty) · [证据审查](#evidence) · [目标与取舍](#objective) · [四周计划](#plan) · [复算与来源](#sources)

<a id="novelty"></a>

## 哪些贡献值得写进论文

**最值得做的是工业酶处理后功能的跨环境评测。** 在两种环境下分别核对同一对变体的功能差距，保留处理、恢复、复测、参照和读数误差。在此基础上，衡量模型错过了多少真实变化，以及这些错误会造成多大损失。以下是与相关研究的比较，未作首创性认定。

| 方向 | 已有工作 | 对 Muscle 的判断 |
|---|---|---|
| 数据与复核 | [FireProtDB](https://loschmidt.chemi.muni.cz/fireprotdb/help/) 可按 pH 查稳定性测量。[OrganiZymeDB](https://organizymedb.org/about) 已整理有机溶剂下的酶功能、稳定性与配对参照 | **最有潜力。** 交付物应让读者从一次误选追溯到原始表图，查清谁与谁可比，哪些比较因证据不足被排除。需证明独立来源覆盖与复用价值 |
| 条件预测 | [PON-Tm](https://www.mdpi.com/1422-0067/25/15/8379) 已把 pH 和亲本热转变温度纳入模型，预测突变引起的热转变温度变化 | **科学问题清楚，模型贡献待证。** 要在同一对材料上检验换环境后的功能差距。跨论文排序高分不能代替这项检验 |
| 偏好与生成 | [ProteinMPNN](https://github.com/dauparas/ProteinMPNN) 已提供逐位偏置接口。[ProteinDPO](https://pubmed.ncbi.nlm.nih.gov/42601461/) 已用实验偏好引导生成模型 | **工程实现有价值。** 对照回放能定位单点排序与组合选择之间的偏差。暂不主张生成算法突破或新序列性能改善 |
| 决策评测 | [Ding 等预印本](https://www.biorxiv.org/content/10.64898/2026.10.13.758966v1) 已研究等成本条件下模型与新增测量对决策的价值 | **值得检验的贡献**是把特定处理后的残活损失、读图不确定性和信息截止时间放在同一批完整对照中检验。仅提出固定预算评测，区分度有限 |

首篇研究报告可以回答一个具体问题。**为什么单点排序更准，最终选择却可能没有改善？** 例如，BacPelA 的排序一致率从核模型的 33.33% 提高到温度加权的 100%，但原版生成器的选择已经高度集中，加入偏置后 32 次回放没有一次改变选择。排序改善在这里没有转化成收益。[逐篇排序](../evaluations/2026-12-25/alkali_weighting/per_paper.csv) · [逐酶对照](../evaluations/2026-12-26/alkali_sampling/README.md#panel)

<a id="evidence"></a>

## 84.26% 的排序一致率说明了什么

**单点排序的优势取决于怎样划分研究。** 两批合计 106 次同条件单点比较，实测区间能分高低的有 81 次，覆盖 76.4%。这些记录来自 9 篇论文、15 个位点、37 对序列。每轮把一篇论文留在训练集之外，只用它来评估。先算每对序列在各条件下的平均正确率，再在每篇内平均各对，最后平均九篇，得到 84.26%。[旧批纳入](../evaluations/2026-12-16/single_substitution/single.csv) · [旧批排除](../evaluations/2026-12-16/single_substitution/excluded.csv) · [新增批](../evaluations/2026-12-25/alkali_external/comparisons.csv)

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

**跨环境响应还缺直接证据。** 在上述可判记录里，每篇只覆盖一个暴露温度，**37 对序列均无跨温度对照**。高温分歧来自两篇不同家族的论文，无法单独识别温度作用。当前偏置中，pH 与时长用于记录和范围核对，同条件相减后不改变相对排序。[模型适用范围](../datasets/alkaliprotein/mpnn_bias/README.md#limits)

本次统一每对序列的比较方向后，发现 5 篇的 **12 对**在多个 pH 下有可判读数。XynA 有 2 对、BSP165 有 1 对在不同 pH 下出现相反实测次序。温度加权对 12 对都维持原次序。这 3 对可用于检查模型的局限。参考链、读图误差、缓冲体系和归一化仍有限制，无法把次序变化单独归因于 pH，也不能据此估计总体反转率。[来源限制](../evaluations/2026-12-25/alkali_external/README.md#data) · [复算方法](../evaluations/2026-12-26/project_review/audit.py)

**改变采样偏好尚未带来稳定的功能收益。** 12 月 26 日的本地修订版先限定文献已测组合。原版与偏置版在 160 对中只有 5 对选择不同，回查残活均值为 64.22% 与 64.09%。静态和动态在限定与开放两组共 320 对中选出的序列完全相同。两种酶只有一个可变位点，实际能检验动态更新的只有三种。[采样回放](../evaluations/2026-12-26/alkali_sampling/README.md#panel) · [动态结果](../evaluations/2026-12-26/alkali_dynamic/README.md#comparison)

按选择概率加权历史读数，当前权重比原版低 **0.41 个百分点**，逐篇留出后高 **0.10 个百分点**。本次固定留出预测，每次去掉一种酶重算均值，差值从 **−0.68 到 +0.94 个百分点**。去掉 GlcDH 时最低，去掉 BSP165 时最高。仅考虑读图区间，五种酶的留出差值范围为 −0.19 到 +0.39 个百分点。这两种范围分别反映样本构成和读图误差，均不能解释为统计置信区间。开放组只有 95/160 对能查全实测值，整体收益未知。[逐工况表](../evaluations/2026-12-26/alkali_dynamic/conditions.csv) · [读图边界](../evaluations/2026-12-26/alkali_sampling/aggregate.csv)

<a id="objective"></a>

## 下一轮只验收哪一个目标

**近期主目标是验证工业酶碱处理后的二选一排序。** 给定同一亲本的两个已有实测变体和同一套处理、恢复、复测条件，在看不到目标残活时判断谁保留得更多。以各自未处理活性为分母。这个目标适合检验当前评分器，不能直接推出绝对产量、树脂寿命或新序列表现。

**主指标用平均错选损失，单位为残活百分点。** 在同一批可判比较上，以开发阶段表现最好、使用相同输入信息的单模型作固定对照，报告对照损失减候选损失。先在同一序列对内平均各条件，再在独立来源组内平均各对，最后组间等权。点值直接计差，区间读数主分析取中点，再用完整区间检查改善方向能否反转。拒判时沿用固定对照，计入总体损失，另报标签可判率、模型作答率与已作答部分的损失。上节按论文汇总的历史复核不能充当新验收结果。

**跨环境是需要另行证明的科学主张。** 对同一对变体，在两个环境分别计算 A 与 B 的残活差，再计算两次差距之差。用这项变化量的平均绝对误差检验模型能否超过“差距不变”。只输出方向的方案限于评价排序。协议、参照和共同变化因素无法核实时，保留为描述性观察。若同一对材料没有跨温度复测，就不作温度响应结论。

| 其他研究方向 | 现有证据与处置建议 |
|---|---|
| 绝对残活与热稳定性 | 62 条碱后记录的交互模型，差值区间误差为 31.90 个百分点，工况对照为 32.10。跨 pH 热转变温度差距变化的 857 个开发比较仅来自 9 组，联合模型误差 2.189 °C，零变化为 2.181 °C。保留对照，暂不承诺改善幅度。[残活](../evaluations/2026-12-16/training.md) · [热转变](../evaluations/2026-12-18/models_v6/README.md) |
| 已测一次后的预测与预警 | v0.10 在 11 篇中预测高温下相对参照的半衰期自然对数比。沿用低温比值的平均绝对误差为 0.452，使用其他研究中位数为 0.636，差异区间跨零。v0.59 的 25 篇旧研究中，推迟测量使两温度下末次残活差的预测误差降低 4.55 个百分点，截止时间相同再加一次早期读数仅降低 0.05 个百分点。单独核算等待时间和成本。[v0.10](../evaluations/2026-12-19/v10/transport.csv) · [v0.59 本地包](../outputs/properties/v59/Muscle-v0.59-local.zip) |
| 新资料能否复现 | v0.65 新增 6 篇、19 对温度，两温度间残活差的预测误差为 9.76 个百分点，简单衰减为 9.48。v0.68 新增多温组有 17 个可预警条件、零次低活性事件，只能检查误报。预警依赖早期实测，不能外推到未测序列。[v0.65 本地包](../outputs/properties/v65/Muscle-v0.65-local.zip) · [v0.68 本地包](../outputs/properties/v68/Muscle-v0.68-local.zip) |
| 化学监督、分子动力学与压力 | 一篇研究两种材料的结合误差，加入化学监督为 16.81 个百分点，工况对照为 15.47。压力支线中分子动力学（MD）的收益随分析时段改变。保留数据，待同一批材料有配套读数时再判断独立贡献。[化学复核](../evaluations/2026-12-18/v6/README.md#chem) · [v0.33 本地包](../outputs/properties/v33/Muscle-v0.33-local.zip) |
| 亲和配基 | 七个来源中，冻结校准按来源等权领先，合并全部比较后四项等权领先。单列配基目标和参照，不与酶残活合并。[配基复核](../evaluations/2026-12-21/retention/README.md) |

<a id="plan"></a>

## 未来四周交付什么，何时停止扩展

[原八周计划](multienvironment_dry_plan_2026-12-17.md#s10)覆盖数据、化学、动力学和选优，已提出独立验证要求。当前缺口是新来源数量、测量误差和可接受损失尚未确定。建议用前四周完成一次继续或暂停的决策。以下周次从本轮工作启动起算，岗位为建议分工。

| 时间与负责人 | 交付物 | 验收与未通过时的处理 |
|---|---|---|
| 第 1 周，数据负责人 | 来源清单、版本索引、来源重叠核查表。分别列出已看过的研究、未看过的整批资料和无法核实的记录 | 每项比较可回到原表图、单位、分母和协议。按论文、亲本、同源与重复发表关系合并，禁止跨组重叠。把 106 次比较、25 次不可判和 3 对次序变化逐一对账 |
| 第 2 周，项目与评估负责人 | 在查看新标签前固定目标、对照、分组、损失、作答率下限、最低有用改善量 δ 和停止条件 | δ 用重复读数误差和误选成本确定。根据开发组差异估计所需独立组数。若成本或测量误差不明，或独立组不足，交付证据缺口表，保留未看数据 |
| 第 3 周，独立评估人员 | 条件满足时仅揭示一次新批次结果，交付逐组损失、区间、删组结果和失败清单。条件不足时复查已知材料 | 确认集与开发集不重叠，方法使用相同可见信息。按独立组计算不确定性。调整口径后的结果另记为探索，不能重复充当独立验证 |
| 第 4 周，项目负责人 | 决策备忘录、可分发的评测包和本地资料索引 | 通过下列标准才扩大评估。否则交付可复算的基准与失败分析，维持原版对照，暂停追加生成与模拟预算 |

**继续投入的判据。** 沿用[原计划第 9 节](multienvironment_dry_plan_2026-12-17.md#s9)，对每个独立组计算相对固定对照减少的损失。平均改善量的 95% 置信区间下界须高于 δ，删去任何单组后改善方向不变，覆盖率满足预设要求。独立组过少时逐组列数，结论为证据不足。通过后才评估固定名额下最终入选者的实测收益。

<a id="sources"></a>

## 如何复算，哪些材料只在本机

本次审查以 Git 提交 `3beeb61` 为基础，另核对 12 月 26 日尚未纳入版本控制的回放结果，以及本机压缩包中的部分报告和汇总表。项目首页标注 v0.10，后续部分报告留在 `outputs/`。版本间复用论文和读数，不能累加样本量。未重训模型、生成新序列或进行新实验。

在仓库根目录运行 `python3 -B evaluations/2026-12-26/project_review/audit.py`，将标准输出与 [summary.json](../evaluations/2026-12-26/project_review/summary.json) 比较。只需 Python 3.11 标准库。没有本机标签快照时省略最小差距与损失，没有本地回放表时省略采样部分。统计表中的 `dynamic` 在排序部分指三变量加权，在采样部分指逐位更新。两者是不同试验。

- 研究范围见[项目 README.md](../README.md)、[conditioned_protein_properties.md](conditioned_protein_properties.md)、[multienvironment_dry_plan_2026-12-17.md](multienvironment_dry_plan_2026-12-17.md) 和 [scoring_proteinmpnn.md](alkali/scoring_proteinmpnn.md)。
- 排序复算使用 [single.csv](../evaluations/2026-12-16/single_substitution/single.csv)、[excluded.csv](../evaluations/2026-12-16/single_substitution/excluded.csv)、[comparisons.csv](../evaluations/2026-12-25/alkali_external/comparisons.csv)、[folds.csv](../evaluations/2026-12-25/alkali_weighting/folds.csv)、[fig4c.csv](../evaluations/2026-12-25/alkali_external/fig4c.csv) 以及本机 [observations.csv](../outputs/alkali-mac-training/views/observations.csv) 和 [public_residual_reference.csv](../outputs/alkali-mac-training/optimization-v2/reference-catalog/public_residual_reference.csv)。分组与敏感性另见 [per_paper.csv](../evaluations/2026-12-25/alkali_weighting/per_paper.csv)、[stress.csv](../evaluations/2026-12-25/alkali_weighting/stress.csv)。
- 采样复算使用 [draws.csv](../evaluations/2026-12-26/alkali_dynamic/draws.csv)、[conditions.csv](../evaluations/2026-12-26/alkali_dynamic/conditions.csv)，交叉核对 [expected.csv](../evaluations/2026-12-26/alkali_dynamic/expected.csv)、[aggregate.csv](../evaluations/2026-12-26/alkali_sampling/aggregate.csv)。[本次复算程序 audit.py](../evaluations/2026-12-26/project_review/audit.py) 只读取已有表格。
- 其他任务见 [training.md](../evaluations/2026-12-16/training.md)、[models_v6/README.md](../evaluations/2026-12-18/models_v6/README.md)、[v6/README.md](../evaluations/2026-12-18/v6/README.md)、[transport.csv](../evaluations/2026-12-19/v10/transport.csv)、[retention/README.md](../evaluations/2026-12-21/retention/README.md)。本机归档查各包内的 README.md 与分析表，[Muscle-v0.33-local.zip](../outputs/properties/v33/Muscle-v0.33-local.zip)、[Muscle-v0.59-local.zip](../outputs/properties/v59/Muscle-v0.59-local.zip)、[Muscle-v0.65-local.zip](../outputs/properties/v65/Muscle-v0.65-local.zip)、[Muscle-v0.68-local.zip](../outputs/properties/v68/Muscle-v0.68-local.zip)。
- 外部对照见 [FireProtDB 使用指南](https://loschmidt.chemi.muni.cz/fireprotdb/help/)、[OrganiZymeDB 数据说明](https://organizymedb.org/about)、[PON-Tm 第 2 节](https://www.mdpi.com/1422-0067/25/15/8379)、[ProteinMPNN 官方仓库](https://github.com/dauparas/ProteinMPNN)、[ProteinDPO 论文摘要](https://pubmed.ncbi.nlm.nih.gov/42601461/) 和 [Ding 等的决策评测预印本](https://www.biorxiv.org/content/10.64898/2026.10.13.758966v1)。
