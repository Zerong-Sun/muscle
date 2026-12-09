# 耐碱模型八轮优化与序列负分表

2026-12-09 · 评估以 62 条碱后酶残活观测和 5 个冻结联合严格组为准。指标为按研究等权的区间 MAE，目标低于 20 个百分点。 [试验协议](optimization_v2_protocol.md)

## 验证结果

| 方案 | 严格区间 MAE | 12 条点值 MAE |
| --- | ---: | ---: |
| 纯工况基线 | 30.02 | 44.48 |
| 既有 ESM‑2 35M＋工况 | **28.72** | **41.75** |
| 第 1 轮 · 区间损失和正则选择 | 34.91 | 52.62 |
| 第 2 轮 · 复测条件补录 | 35.60 | 56.15 |
| 第 3 轮 · 暴露交互与核 | 35.29 | 56.53 |
| 第 4 轮 · 理化及序列表示 | 36.56 | 55.41 |
| 第 5 轮 · 响应变换与外推收缩 | 36.56 | 55.41 |
| 第 6 轮 · 同端点参考数据加权 | 34.98 | 49.00 |
| 第 7 轮 · 暴露匹配的参考先验 | 37.00 | 56.31 |
| 第 8 轮 · 带内层一致性条件的集成 | 31.38 | 47.31 |

八轮均高于 20。现有 35M 模型保留为开发候选。第八轮相对该基线的独立组等权配对差为 +1.82 个百分点，五组配对重采样的 95% 区间为 [−0.01, +4.09]。外层 620 条逐样本预测已与冻结数据的标签上下界逐一核对。相同模型的第 4、5 轮结果相同，是因为新增的第 5 轮候选未改变外层各折通过内层选出的模型。所有数字属于已使用过的回顾性开发评估。

62 条标签由 **12 条点值、49 条有限区间和 1 条右删失**组成，删失比例为 **1.61%**。有限区间宽 **1.60–25.00** 个百分点，中位数为 **6.00**。35M 基线按构建体等权、按联合组等权的区间 MAE 分别为 **30.15、26.06**，点值 RMSE 为 **47.75** 个百分点。按区间宽度 `≤5`、`>5 且 ≤10`、`>10` 分层，35M 的观测等权区间 MAE 分别为 **35.44、12.73、21.69**，对应 **22、18、9** 条观测。分层差异也受各层的研究和构建体组成影响。两套基线与八轮的各组误差、点值 RMSE 和分层明细均从同一冻结预测表复算。 [按标签和组别复核](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/retention_error_audit.json) · [复算脚本](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/recompute_retention_error.py)

参考训练包含 **107 条同端点、同参照的 B 层数据**、29 条参考链，以及 1,975 对留出排除关系。在外层和内层各自排除实验来源、母体、家族、精确序列、检出同源链和共同 Pfam 域相连的记录。GH10/GH11 组留出时排除了 94 条木聚糖酶参考记录，剩余 13 条各至少有一个暴露条件落在冻结 A 层资料的边际范围外。新增标签因此没有给该高误差组提供同族可比数据。另按原始记录补齐复测参数，保留 XynA 中 CAPS、甘氨酸–NaOH 和磷酸盐–NaOH 的区别。

另登记了来自独立酯酶家族的 EstSL3 参考曲线。图 3b 的 pH 9、10、11 处分别约为 100%、86%、28% 残活，处理条件为 37 °C、1 小时。标签保存为含图读偏差的区间。归档序列对应 211 残基的核心，受测的是带标签的重组产物，文中内部肽段质谱没有验证完整处理后末端。三条外部观测作为待核参考，未进入八轮拟合、模型选择或严格测试。 [EstSL3 原始研究](https://doi.org/10.1038/srep19494) · [归档序列](https://www.ebi.ac.uk/ena/browser/view/KT225466.1)

PCL、rXynAHJ3 和 XynA4 的 **26 条公开残活观测**已作为 B 层参考登记至 SQLite。该登记保留 3 项研究、4 个参考构建体、8 条曲线和链序列指纹，可按来源复算或审查纳入资格。三个论文均只有参考核心或插入片段的序列证据，缺受测链全长核验。严格残活开发数据仍按 62 条评估。 [观测与入库核对](../../outputs/alkali-mac-training/optimization-v2/reference-catalog/README.md)

两个查询入口可用 `--evidence-catalog` 直接读取上述参考表。同工况且序列吻合时，结果带 `reference_only`，表示命中来源登记的序列片段。rXynAHJ3 的 50% 和 80% 实测跨越均在 pH 11–12。XynA4 五个格点均达到 50%，在 pH 11.2 和 12 的 80% 实测状态未判定。PCL 的非单调实测形状保留两个方向的跨越。冻结模型的预测与校准状态单独输出。 [实测阈值与负分](../../outputs/alkali-mac-training/optimization-v2/reference-catalog/README.md)

### 20 个百分点误差复核

35M 的 62 条严格留出观测中，**23 条**在整个实测区间内的绝对误差都低于 20 个百分点，**33 条**的最小绝对误差已达到 20 个百分点（22 条高估、11 条低估），其余 **6 条**由读数区间只能界定误差范围。14 条同协议曲线中，5 条全部实测格点的误差都低于 20，6 条至少有一处确定超标，3 条遇到无法判定的实测区间。三项误差最大的研究占研究等权 MAE 的 **69.70%**。即使消除误差最大的一项研究的所有误差，其余六项固定时总体仍为 **21.04** 个百分点。 [带输入哈希的分组结果](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/retention_error_audit.json) · [62 条逐条核对表](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/retention_error_by_observation.tsv)

只重配现有两个基线和八轮的预测权重，理论上也达不到目标。允许每条观测用自己的实测区间选择最有利的非负权重，权重和为 1，此时预测只能落在十套预测的最小值与最大值之间。计算每条区间的最短距离，再按研究等权汇总，MAE 下界为 **26.26 个百分点**。该计算使用留出实测，只用于诊断冻结模型的改进空间。 [误差下界复算脚本](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/recompute_retention_error.py)

对十套冻结分数分别允许任意全局非递减换算后，仍没有一套能在这 62 条实测上把按研究等权的区间 MAE 降到 20 以下。35M 的最小可能误差为 **20.11**，第 8 轮为 **20.15** 个百分点。公开曲线中，35M 若保留分数排序，即使把 50% 和 80% 的两个分界放在最有利位置，也最多定位 **2/10** 处实测跨越。该复算使用已有实测计算理论界限，新的结构、序列和工况特征须在独立数据上验证能否改善条件间和构建体间的排序。 [排序约束的误差与跨越复算](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/order-preserving-limit/README.md)

### 冻结曲线的水平偏差与 pH 响应

62 条历史留出记录中，38 条构成 3 项研究的 14 条同协议曲线。让每条曲线独立使用自己的全部实测读数求最佳常数偏移，其他 24 条记录保留冻结预测，35M 的研究等权区间 MAE 从 **28.72** 降到理论下界 **15.69** 个百分点。即使把这 14 条曲线的误差全部消除，剩余记录仍贡献 **14.98** 个百分点。偏移后误差最大的两项研究分别为 **45.69** 和 **40.67** 个百分点，均没有可做同协议曲线的观测。优化第 8 轮的相应下界为 **17.92**。各条曲线的偏移量只用于分解误差，由留出标签推导。 [冻结曲线及逐研究分解](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/retention_error_audit.json)

再把每条曲线最低 pH 的一个实测区间当作起点，评估剩余 **24 个格点**。35M 只提供相对起点的残活变化。以每条曲线共享同一个未知起点值传播原读数区间，35M 的观测等权 MAE 可在 **5.30–19.86** 个百分点之间。沿用起点残活作常数的对照为 **5.66–20.12**。对同一组区间内真值，35M 的变化量最多让这个 MAE 相对常数对照改变 **0.55** 个百分点。两者均有 **18** 个确定低于 20、**2** 个确定达到或超过 20、**4** 个未能判定。35M 的两个确定超标点均为 GlcDH E170K。在 pH 10 和 10.5 的最小误差分别为 **38.31** 和 **48.96** 个百分点。这项检查使用已有起点实测，结果适用于历史曲线的变化量复核。 [逐条起点及误差界](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/retention_error_audit.json) · [复算脚本](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/recompute_retention_error.py)

同协议的 GlcDH 面板显示了构建体间的误差。pH 10.5、25 °C、1 小时后，四个构建体的 35M 预测集中在 **56.31–56.59%**，原图读数分别为 **0–4%、0–4%、17–35%、84–103%**，都以各自未处理样本为参照。即使给四条预测加上同一个最有利的偏移，至少一条的最小绝对误差也会达到 **40.07 个百分点**。相同工况下的构建体差异需要独立观测支撑。 [GlcDH 原始研究图 1](https://doi.org/10.1128/AEM.71.6.3285-3293.2005) · [逐条误差与共同偏移下界](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/retention_error_audit.json)

继续复核这四条曲线，在同一磷酸盐配方、25 °C、1 小时内从 pH 9 升至 10.5，E170K 与 Q252L/E170K 的实测残活降幅相差 **31–104 个百分点**。两套基线和 8 轮模型对该差值都预测为 0（浮点误差以内）。同一 pH 下有 19 对构建体的实测区间可确定排序，35M 与第 8 轮均正确 **7 对**、反向 **12 对**。这些比较来自同一研究、同一个严格组。另一独立的木聚糖酶研究中，两组相同协议的降幅差区间均含 0。GlcDH 的盐辅助纯化历史和 pH 8 酶活复测可能影响解读，装配实验来自另一份样品。 [原始论文图 1–3](https://doi.org/10.1128/AEM.71.6.3285-3293.2005) · [构建体配对审计](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/sequence-ph-interaction/README.md)

新增同研究的 **PCL 野生型和 N157F** 公开对照，共 9 个同配方、同复测工况和 18 个残活读数。50 mM 甘氨酸–NaOH、30 °C、120 分钟后，pH 9、10、11 的原文均值分别为 **54% 对 72%、61% 对 82%、47% 对 70%**。九个工况实测配对差平均为 **15.59** 个百分点，工况模型预测为 **0**，冻结 35M 预测为 **0.28**。两者区间 MAE 为 **9.46、11.10** 个百分点。三个时长的 pH 9 到 11 配对差变化区间均含 0，当前证据支持构建体间残活不同，差值随 pH 的变化尚不确定。受测重组链端未直接测定，回放使用专利交叉核验的成熟核心。公开参考与严格留出分别汇总。 [Huang 等原始研究图 3](https://doi.org/10.1016/j.ejbt.2019.04.002) · [成对误差与阈值复算](../../outputs/alkali-mac-training/optimization-v2/source-review/huang2019-pcl-paired/README.md)

## 负分表与 pH 曲线

| 维度 | 默认总分权重 | 输出 |
| --- | ---: | --- |
| 物理构象 | 14.4% | 明确定义的构象保留或单独原读数 |
| 物理链完整性 | 14.4% | 完整链比例或明确断裂测量 |
| 装配与分散 | 7.2% | 原装配保留或另外报告的聚集代理读数 |
| 整体化学完整性 | 24.0% | 覆盖范围明确的整体验证读数 |
| 功能 | 40.0% | 蛋白的酶活或结合读数 |

理化项合计 60%，功能项 40%。应用可修改权重。`0` 表示某项没有已量化的惩罚，`−100` 表示该项的惩罚上限。只有同一受测条件下、量纲和定义可比较的测量或校准结果参与汇总。位点表另列链、起止位置、序列片段、证据、风险类型和实测原始单位。序列规则的负值只用于排列人工复核优先级。

负分表第 2 版增加实测上下限、边界是否包含、定性观察、构建体名称和实验定位。具有共同暴露与参照的实测保留比例可输出负分区间，原始数值和统计不确定性保留在各自字段。图读区间没有填入中点。不同对照来源或互相冲突的暴露记录不会合并计分。仅测到定性构象变化或报告一个原始损伤终点时，表格保留原读数。 [负分表实现](../../datasets/alkaliprotein/alkali_risk_score.py)

实测酶活或结合可超过共同对照的 100%，这部分映射为零功能惩罚，并保留原始区间及分母。GlcDH Q252L/E170K 在 pH 10.5 的实测残活为 **84–103%**，功能负分区间为 **[−16, 0]**。默认功能权重为 40%，理化分量缺失时，该读数把总分限定在 **[−66.4, 0]**。此规则适用于合格的实测功能读数，物理链的保留比例仍使用其原有区间定义。 [逐项读数与区间](../../outputs/alkali-mac-training/optimization-v2/risk/glcdh_observed_risk_table.tsv)

有匹配对照的局部化学读数可另列 `negative_site_damage_pp`。当实验报告的局部损伤超过对照时，取该增量的负值，单位仍为百分点。0 表示该次比较未测得额外损伤。若局部增量只能定界，取负时反转上下限及其开闭，点分保持空白。字段不进入构建体级化学、理化或总体指数。实测表包含 **176 个材料／条件案例、495 条端点展示记录**及其来源，包括绝对值和同批次对照差值。同一质谱峰支持多个候选位置时共用一个原始观测编号。 [统一实测负分表](../../outputs/alkali-mac-training/optimization-v2/risk/evidence_signed_risk_table.tsv)

按现有评分资格逐行复算，176 个案例中 **38 个**有功能负分或区间。可量化的完整母体负分只有 **3 条短肽高温读数**，可量化的局部化学损伤有 **33 条**。这批公开记录中有 **0 个**案例的全部理化分量或总分齐备。另有 **40 个未关联受测序列的案例、96 条原始读数**，按材料和工况查询，序列定位与加权分留空。 [带输入哈希的分轴统计](../../outputs/alkali-mac-training/optimization-v2/risk/endpoint_coverage.json)

评分汇总和联合 pH 阈值会核对已登记的测量状态与恢复流程。用同批样品在中和后立即测得的整链比例和在恢复 24 小时后测得的功能比例，可各自展示，汇总栏保留 `mixed_recovery_context`。实测 pH 端点可按已登记的恢复条件查询。完整报告肽若在受测序列模板中有多个匹配，原始读数和 `candidate_sites_json` 可查，单个位点负分与位点阈值留空。 [负分和位点逻辑](../../datasets/alkaliprotein/alkali_risk_score.py) · [实测 pH 匹配](../../datasets/alkaliprotein/ph_tolerance_profile.py)

其中 **22 个案例**并列登记了链相关端点和功能端点，**0 个案例**的两项读数都满足构建体负分的条件。链相关记录包括局部片段、候选断点和条带等原始观察，整链保留比例需有对应的样品回收和定量对照。 [链与功能覆盖复算](../../outputs/alkali-mac-training/optimization-v2/risk/endpoint_coverage.json)

负分表现在为有合格实测分量的部分缺失案例输出 `partial_score_bounds`。已测分量使用原读数计算的负分或开闭区间，未知分量取评分定义的完整范围 **[−100, 0]**，其原权重全部保留。区间同时列出已覆盖权重、所用端点和缺失分量。多项实测须有共同的试验、样品、批次或原始观测标识，并通过暴露、评分语义、对照及来源核对。该范围只表示给定已登记实测读数后，加权评分在缺失量取不同值时的上下界。完全没有合格端点的查询保留空白。

复算得到 **38 个总分上下界**和 **3 个理化分上下界**。总分的这 38 个案例均只有功能实测，覆盖默认总权重的 40%。例如 Pel‑15 在 pH 12、30 °C、1 小时后的功能负分为 **[−90.860, −87.860]**，综合分只能界定在 **[−96.344, −35.144]**。该案例的综合分点值为空。全 Asp 样例仍只有 D1–D24 的序列复核标注。 [统一实测负分表](../../outputs/alkali-mac-training/optimization-v2/risk/evidence_signed_risk_table.tsv) · [带原报告哈希的覆盖统计](../../outputs/alkali-mac-training/optimization-v2/risk/endpoint_coverage.json)

TSV 的端点行现在直接带有链名、起止坐标、`scope` 和 `measurement_kind`。例如 GQNHH 的 A 链 **N3–H4** 端点行保留原始降解产物占比 **<5%** 的开区间上界及原分母，整链负分栏为空。 [带位点和端点的查询结果](../../outputs/alkali-mac-training/optimization-v2/risk/chain-cleavage-query/signed_risk_table.tsv)

Dostarlimab 的重链 N380、N385 位点在 pH 9、40 °C、7 天后的原始读数为 27.8% 和 27.2%。即使两数均可当作同一肽群体中的真实边际比例，两处均未修饰也只能界定为 **45.0%–72.2%**。两端分别对应两种修饰完全分开和较少的一种全部重叠。原始肽图没有披露双修饰峰或摩尔响应，当前仅保留这个条件计算。整体化学、链完整性和总分继续留空。 [位点共修饰边界复算](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/site-co-occurrence/README.md)

另核对了一组把热转变和链完整性分开的卵清蛋白对照。Yamamoto 等报告完整链、预切口和预缺段三种样品经 pH 9.9、55 °C、16 小时处理后，DSC 转变温度分别从 **77.7、76.1、76.0 °C** 升至 **85.5、85.1、85.1 °C**。三组均有相近热转变，预处理造成的主链状态不同。已纳入冻结开发集的 Yamasaki 研究中，1UHG 晶体解析出完整的 385 残基链，原处理液的完整链回收率缺少测量。两项证据用于核查物理端点，已有开发观测仅引用一次。 [独立热转变对照](https://doi.org/10.1271/bbb.67.830) · [1UHG 晶体](https://www.rcsb.org/structure/1UHG) · [原始读数及重叠核对](../../outputs/alkali-mac-training/optimization-v2/source-review/ovalbumin-fold-and-chain/README.md)

全 Asp 合成样例的 D1–D24 标为高酸性低复杂度区，功能、整体完整性、断裂率和总分均为空。Lu 已核验的 38 个实测阳性位点可精确对到变区序列。现有 NG 提示覆盖其中 13 个（34.21%）。例如 crenezumab 研究材料 VH 第 54 位 Asn 在 pH 8.5、40 °C、168 小时后脱酰胺增加 8.6 个百分点，作为实测位点叠加。阳性子集用于验证定位和覆盖，精确率和误报率需要相同实验覆盖下的阴性位点。 [Lu 原始研究](https://doi.org/10.1080/19420862.2018.1548233)

新增 NISTmAb 的 9 组实测对照。pH 8、40 °C、5 天时，作者归于重链 N387 的脱酰胺读数为 32%，平行水对照为 10%，局部负值为 **−22 个百分点**。该离子差值也覆盖 Q389，保留归属限制。重链 N392–N393 的联合读数为 7% 对 5%，保留联合区域和 −2 个百分点。7 天时轻链 N137 为 6.5% 对 7.5%，局部额外损伤记为 0，保留两项原读数。九组数据来自一个参考材料，部分离子区域重叠，无法据此估计跨构建体的位点预测性能。 [NISTmAb 原始研究](https://doi.org/10.1021/jasms.5c00457) · [实测位点对照](../../outputs/alkali-mac-training/optimization-v2/source-review/nistmab-deamidation/matched_site_observations.tsv)

在独立的 Niu 等 NISTmAb 实验中，逐位核对 **51 个作者位点分类**，其中 23 个是 Asn。按作者早期脱酰胺增量判据，Asn 有 2 个热点和 21 个非热点标签。当前 NG 提示命中重链 **N387**、漏掉 **N392**，并标出了一个非热点 **N318**。论文比较的 NG／NS／NN 规则命中两个热点，同时标出五个非热点。在 Lu 的 38 个已确定位点的阳性记录里，两套提示分别覆盖 13 和 23 条。Lu 的未报告位置保持无标签，Niu 的非热点标签保留实际检测范围的限制。 [Niu 原始研究](https://doi.org/10.3390/antib13030074) · [NISTmAb 位点核对及实测曲线](../../outputs/alkali-mac-training/optimization-v2/source-review/niu2024-nistmab/README.md)

另用 Yan 等的 pH 8.5、37 °C 独立来源复核两套提示。第 10 天相对未处理冻存基线有三个单 Asn 读数增加超过 5 个百分点，NG 均未命中。筛除作者指出有肽图制备干扰的三条 Fc N315 记录后，NG 标出低增量位点 **0/5**。NG／NS／NN 命中高增量位点 **2/3**，标出低增量位点 **1/5**，漏掉后继 Ile 的轻链 **N28**。主文汇总的 29 个 Fv 位点中，仅 4 个公开了此工况的位点数值，另外 25 个的碱性标签留空。 [原始研究及补表](https://doi.org/10.1080/19420862.2018.1478646) · [已测位点与覆盖审计](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/yan-site-coverage/README.md)

Niu 的图 6d 另给出 3 个位点在 2、4、8 周的实测比例。按原图，在 pH 8、40 °C、8 周的 N328 约为 **7.50–8.91%**，该位点的早期类别仍为非热点。九条实测比例纳入位点表，原图缺少匹配的第 0 周位点读数，局部损伤增量及负分留空。 [原图与位点读数](../../outputs/alkali-mac-training/optimization-v2/source-review/niu2024-nistmab/figure6_experimental_site_readouts.tsv)

将这 51 个作者位点标签对到 NISTmAb 自身的 Fab 和 Fc 晶体结构，50 个有完整残基的溶剂可及表面积，23 个 Asn 有可用的 Cγ 到下一位主链 N 的距离。两个实测热点 **N387、N392** 的表面积均超过 123 Å²，几何距离在 **4.82–4.97 Å**。按文献 3.4 Å 界线单独使用静态距离会漏掉两处热点，并在任一晶体副本中标出两个 `F` 位点。溶剂可及程度较高的位点中同样有 `F` 标签。结构来自 pH 7 结晶，化学端点来自 pH 8 处理。观测来自一个抗体，结构参数作为带坐标的解释信息，不换算为断裂率。 [逐位点结构核对](../../outputs/alkali-mac-training/optimization-v2/source-review/nistmab-crystal-site-audit/README.md) · [Fab 构造](https://www.rcsb.org/structure/5K8A) · [Fc 构造](https://www.rcsb.org/structure/5VGP)

牛 RNase A 的独立质谱实验为分子内的局部比较提供了实测读数。pH 9.6、78 °C、还原条件处理 1 小时，一组分离样品的主要脱酰胺位点为 **N67**，其已测 N 端和 C 端亚区的化学读数接近零。另一项 pH 8、37 °C 实验报道同一位点在原生构象中比不可逆还原构象慢超过 30 倍。保留这些实验各自的分相和构象，位点读数不可外推到原生蛋白的整链断裂率。 [原始质谱研究](https://doi.org/10.1021/bi0517584) · [对照与分相记录](../../outputs/alkali-mac-training/optimization-v2/source-review/zabrouskov-rnase-a/README.md)

pH 扫描固定温度、时长、复测和未处理对照。示例的 pH 9–13 是受限的开发期原读数，pH 8 和 14 返回空值。该示例在 pH 12 的实测残活为 1.0%，历史留出预测约为 61.85%，因此不能从此曲线签发耐受阈值。

### 按序列查询公开实测

负分表支持 `--evidence-library`。自动查询要求库内登记的每条链与查询逐字匹配，并比对来源报告的全部暴露字段。默认要求温度、时长，以及 pH 与缓冲液或明确 NaOH 浓度。缺少字段或条件不同只返回可查的实验条件。可以用 `evidence_case_id` 打开一项指定的原始实验，已填条件仍必须一致。多链别名在映射唯一时可互换，位点保留原报告的链名和坐标。若来源只登记了片段，序列匹配只覆盖该片段。

链输入的可选 `copy` 表示查询材料中该链的拷贝数。填写后，来源须给出相同的拷贝数，才能将实测用于负分查询或 pH 格点。省略该字段时可按完整链序列查阅来源实测，报告显示来源已登记的拷贝数。PFTA 的回归例保留了序列查询的六个实测点，给查询指定两个拷贝后，因来源拷贝数未核实而返回零个匹配点。曲妥珠单抗的实测阈值也通过了相同检查。 [三个查询入口的回归核对](../../outputs/alkali-mac-training/optimization-v2/risk/sequence-evidence-query/chain_copy_regression.json)

末端修饰可在每条链的 `termini` 中用 `n`、`c` 指定。负分查询和 pH 实测扫描把该字段与原始资料已登记的端基归一后比较。Yi 等的 **Ac–YADDFK–NH₂** 查询保留母峰和 **D3、D4** 的实测色谱读数。用相同字母明确指定游离端时，来源读数不匹配。端基未知时可通过来源编号浏览其原始条件，相应材料的阈值留空。冻结模型的链签名缺少端基信息，明确指定端基的查询会返回适用范围说明。 [原始研究](https://doi.org/10.1002/jps.23423) · [实际查询回放](../../outputs/alkali-mac-training/optimization-v2/source-review/yi2013-yaddfk-isoasp/terminal_chemistry_regression.json)

复算样例包含 15 项查询。NISTmAb 精确匹配返回重链 N328、N387 和 N392 的原始位置和比例，改为 pH 8.1、漏填缓冲液或仅输入轻链时均不返回该实验读数。T3-3AP 与两条 GH5 链分别匹配各自登记工况后，返回相应的功能实测。Dostarlimab 的缓冲液组成未公开，需指定原始案例后才能打开读数。白蛋白的 NaOH 泳道及 13 个化学位点按同工况检索，改为 KOH 时查看原报道工况。GSS 的 pH 8 磷酸盐实验按带标签序列命中 **N490–P491** 的两个原始质谱信号，换用硼酸盐或输入未带标签的天然序列时该实验不匹配。全 Asp 的 D1–D24 继续标为序列复核区间。源实验在 JSON 的 `matching_source_reports` 和 TSV 的 `evidence:` 行中保留各自协议及对照，样品批次、装配和完整性仍以原实验信息为准。 [查询输入](../../outputs/alkali-mac-training/optimization-v2/risk/sequence-evidence-query/examples.json) · [查询报告](../../outputs/alkali-mac-training/optimization-v2/risk/sequence-evidence-query/query_report.json) · [负分表](../../outputs/alkali-mac-training/optimization-v2/risk/sequence-evidence-query/signed_risk_table.tsv)

直接端点查询与 pH 扫描现在使用同一项序列组成检查。全 Asp 样例此前在直接入口能取得 **44.70%** 的工况回退值，修正后只返回 D1–D24 的复核定位及适用性状态，残活和断裂率留空。独立评分器保留利妥昔单抗 **N93–P94** 的 9,964.66 Da 片段记录，片段不会充当整链完整性分量。总分遇到互相冲突或只有部分分量填报的实验来源、样品批次或对照标识时留空。 [直接查询复算](../../outputs/alkali-mac-training/optimization-v2/risk/measured-ph-profile/native_poly_asp_result.json)

手工填写温度、暴露时长或循环次数时，推理入口校验上下限顺序及单值与范围的一致性。以 GlcDH 的 25 °C、1 小时查询复算，另填 35–40 °C、倒置的温度范围或 24 小时的时长范围，均返回工况矛盾并留空预测。合法对照的原有 **83.93%** 留作开发期回退值。 [输入校验与回归](../../datasets/alkaliprotein/predict_integrity_endpoints.py)

`ph_tolerance_profile.py --evidence-library` 核对查询的暴露条件、复测协议、对照和明确指定的构建体。来源的结构化复测参数逐项匹配。只有文字方法的旧记录可用来源原文精确查询。面板的 `registered_grid_ph` 保留全部已登记 pH 格点，端点的同名字段只列与请求的读数、分母和复测相符的格点。若两个查询点之间有另一已登记格点，跨越区间保留为待核实。序列查询仍可查阅来源报告。 [pH 实测查询入口](../../datasets/alkaliprotein/ph_tolerance_profile.py)

T3-3AP 在 50 mM 甘氨酸、25 °C、24 小时下，pH 10.4 的读数达到 80%，pH 11.6 低于 80%，请求的 pH 11.0 缺匹配实测。报告在 `brackets_with_unresolved_points` 保留 **pH 10.4–11.6** 及其中的未测点。删去缓冲液字段时来源不匹配。Pel‑15 的 **80% 实测相邻跨越在 pH 10.5–11**。更换复测温度或受测构建体时来源不匹配。只查 pH 9 和 12 时，Pel‑15 两端仍在阈值两侧，跳过的登记点均列在未决区间。LAMY 的 90% 和 75% 相邻跨越分别为 pH 10–10.5 和 10.5–11，80% 在 pH 10 和 11 两侧，pH 10.5 的读数跨过阈值。 [可复算输入](../../outputs/alkali-mac-training/optimization-v2/risk/measured-ph-profile/profile_inputs.json) · [十项查询结果](../../outputs/alkali-mac-training/optimization-v2/risk/measured-ph-profile/profile_report.json) · [T3-3AP 原始图 2A](https://doi.org/10.1080/09168451.2017.1356217)

单端点、联合端点、总分及已校准模型的 pH 查询都输出 `grid_evidence`，分别列出达标、未达标、实测区间跨过阈值和请求但缺可判读数的格点。`highest_evaluated_ph_meeting_threshold` 仅指已评估达标的最右格点。跨越逐段列方向，未测或未判格点阻断相邻跨越，两侧确定的宽区间单列。 [格点判定代码](../../datasets/alkaliprotein/ph_tolerance_profile.py) · [目录查询样例](../../outputs/alkali-mac-training/optimization-v2/reference-catalog/queries/observed_thresholds.json)

实测扫描新增 `--measured-only`。它使用指定来源和同设计组的 pH 格点，对各个端点按自身单位和方向判断阈值。曲妥珠单抗在 25 °C、336 小时的同组 pH 5.5 与 8 对照中，HER2 结合由 **106.6% 降至 98.4%**，SEC 高分子峰由 **0.1% 升至 0.3%**，均在示例限值内。轻链 **N30** 的脱酰胺肽峰由 **3.7% 升至 20.3%**，跨过 10% 的示例上限。40 °C 同组的 pH 5.5 与 9 两点之间，三个端点分别跨过各自限值。两组均保留分母、复测和格点来源。其他设计组的 pH 7.5 点留在原始表中。 [原始研究与补表](https://doi.org/10.1016/j.ijbiomac.2026.152614) · [多端点实测扫描](../../outputs/alkali-mac-training/optimization-v2/risk/measured-endpoint-thresholds/README.md)

实测扫描也接受 `joint_required_endpoints`。在每个 pH，所有指定读数须有共同的试验、样品、批次或原始观测编号，并且配对记录相容，才能判定是否同时过线。25 °C 示例的合并阈值夹在 **pH 5.5–8**，限制项是 **轻链 N30**。40 °C 示例的合并阈值夹在 **pH 5.5–9**，三个读数均越限。回归对照在保留所有单项读数时移除了共同试验编号，复算后两个联合阈值均待判定。跳过已登记的暴露格点时，相邻合并跨越也保持未知。 [按试验编号核对的合并结果](../../outputs/alkali-mac-training/optimization-v2/risk/measured-endpoint-thresholds/profile_report.json) · [配对检查测试](../../tests/test_alkali_ph_tolerance_profile.py)

还可用 `minimum_total_negative_score` 核对已测 pH 的加权总分限值。Pel‑15 在 30 °C、1 小时、40 mM Britton–Robinson 缓冲液中，若要求总分至少 **−30**，pH **12** 的上界 **−35.144** 已低于限值。pH 9–11 的区间均夹住限值，pH 13 缺少实测，综合分跨越留空。该面板的功能读数仍独立给出 **pH 10.5–11** 的 80% 残活跨越。新增校验要求完整总分也有跨端点的实验关联，且各查询独立使用指定权重。 [Pel‑15 原始图 2B](https://doi.org/10.1271/bbb.63.65) · [总分 pH 查询及复算](../../outputs/alkali-mac-training/optimization-v2/risk/measured-total-threshold/README.md)

## 留出 pH 曲线复核

按原文核实试验面板后，62 条留出记录中有 38 条可组成 14 条同构建体、同缓冲配方、同温度与时长、同复测和同对照定义的 pH 曲线，涉及 3 项研究、3 个联合严格组。其余 24 条在相同协议下只有一个 pH。曲线组内保留来源读数的区间或删失界，只在两个实测 pH 的区间能够确定阈值两侧时报告跨越范围。诊断使用 50% 和 80% 残活两个示例阈值。 [GlcDH 原文图 1](https://journals.asm.org/doi/full/10.1128/aem.71.6.3285-3293.2005) · [Xyn11A-LC 原文图 2b](https://doi.org/10.1186/s12896-016-0310-9)

| 残活阈值 | 实测可判格点 | 35M 格点判断正确 | 实测跨越区间 | 35M 正确定位 |
| --- | ---: | ---: | --- | ---: |
| 50% | 38 | 22 | pH 9.5–10 | 0/1 |
| 80% | 37 | 27 | pH 9–9.5 | 0/1 |

两个跨越来自同一构建体 GlcDH E170K，计为一个独立案例。第 8 轮同样漏掉两处跨越。第 1–3 轮各匹配到 50% 的唯一实测跨越，但各预测了四处跨越，也漏掉 80% 跨越。按研究分组的严格残活区间 MAE 仍为 28.72 个百分点，无法据此签发耐受阈值。运行仅复核已有外层预测，八轮训练及冻结参数保持原样。 [可复算曲线审核](../../datasets/alkaliprotein/audit_alkali_ph_thresholds.py) · [面板审核登记](../../datasets/alkaliprotein/alkali_ph_curve_panels.json)

用最终验收的相邻格点规则复算这 14 条历史曲线。80% 阈值下，35M 在 **13 条实测格点均可判定的曲线中完全匹配 10 条**，其中所有曲线均可判定的 **2 个严格组中完整匹配 1 组**。35M 漏掉唯一实测跨越，另有 6 个相邻格点对的预测与实测分别稳定在阈值的两侧。50% 阈值下，第 1 轮的 4 个预测跨越中 **1 个方向与实测一致、3 个误报**。这些数字使用历史留出的冻结点预测，正式留出联合区间仍缺合格校准样本。 [相邻格点复算和输入哈希](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/adjacent_threshold_validation.json)

### 公开参考曲线的冻结预测

新增天然果胶酸裂解酶 Pel‑15 的五个碱性格点。197 残基的受测成熟链有原文肽段和同菌株天然晶体链支持。30 °C、1 小时、40 mM Britton–Robinson 缓冲液、暴露不外加钙的这条曲线，实测 **80% 残活阈值夹在 pH 10.5–11**，**90% 夹在 pH 9–10**。35M 五点参考区间 MAE 为 **18.96 个百分点**，两处阈值均漏检。pH 12 的图读残活为 **9.14–12.14%**，预测为 **81.85%**。五个实测功能负分已入表，定量完整性仍留空。在冻结监督训练数据中未检出研究、家族或序列重叠。五个格点来自同一项公开研究和同一受测制备，计为一个回顾性参考组。 [原始图 2B](https://www.jstage.jst.go.jp/article/bbb/63/1/63_1_65/_pdf) · [天然结构 1EE6](https://www.rcsb.org/structure/1EE6) · [来源核查与冻结回放](../../outputs/alkali-mac-training/optimization-v2/source-review/pel15-native/source_review.md)

EstSL3 在 37 °C 暴露 1 小时后，pH 10 和 11 的图读残活分别为 **84.12–87.50%** 和 **26.01–29.39%**。35M 冻结模型在这两点预测 **69.52%** 和 **69.00%**，区间 MAE 为 **27.10 个百分点**，漏掉实测 80% 阈值跨越。按方法两点为甘氨酸–NaOH。按图中符号将 pH 9 单独记为 Tris–HCl，其结果按不同缓冲液记录。该比较使用参考核心和新复测底物，保留在外部参考分析。冻结线性模型将工况和序列表征相加，在固定的其他特征下，各序列共享 pH 斜率，无法从该架构获得序列特异的 pH 响应曲线。 [EstSL3 原始图 3b](https://doi.org/10.1038/srep19494) · [冻结预测实现](../../datasets/alkaliprotein/mac_training_lock.py)

MLipA 新增 pH 10、35 °C、1 小时的明确未预处理对照点，残活 **51%**。冻结工况模型给出 38.19%，用公开质粒图和论文引物推定的编码链运行 35M 得到 45.21%，单点差 5.79 个百分点。完整受测蛋白末端尚无直接核验。pH 9 和 11 的图读与文字不一致，保留两种记录供复核。MLipA 的单点属于外部参考，无法检验阈值跨越。 [原始论文结果、图 5a 与补表 S1](https://doi.org/10.1371/journal.pone.0314556)

原生 GH26 甘露聚糖酶 AmA 的 9 个图读点已登记，在其中 4 个符合模型边际工况范围的点上运行冻结模型。相同 10 mM Britton–Robinson 缓冲液、40 °C、30 分钟下，从约 pH 8.96 到 11.53，实测残活下降 **85.14–92.38 个百分点**，35M 预测下降 **1.34 个百分点**，参考区间 MAE 为 29.59 个百分点。原生链 N 端有直接测序，C 端仍来自编码序列推定，复测协议未出现在训练队列。严格验证新增 0 条。 [AmA 原始图 2b](https://www.jsb.gr.jp/jbm/2004/0402_3.pdf#page=5) · [冻结回放](../../outputs/alkali-mac-training/optimization-v2/source-review/ama-mannanase/README.md)

独立来源的酵母羰基还原酶 KaCR1 在 30 °C 暴露 30 分钟，以同一未处理酶为对照。pH 11 至 12 的图读残活下降 **94.78–99.83 个百分点**，35M 预测下降 **0.52 个百分点**，pH 9–12 四点的参考区间 MAE 为 **49.14 个百分点**。同温且同时长的冻结训练记录为 0。原生蛋白有局部测序证据，成熟两端未确认，且属于训练已出现的 SDR 家族。该曲线保留为参考。 [原始专利图 4](https://patents.google.com/patent/US6312933B1/en) · [序列原始研究](https://doi.org/10.1271/bbb.68.638) · [冻结回放](../../outputs/alkali-mac-training/optimization-v2/source-review/kacr1-carbonyl-reductase/README.md)

独立 PadC 家族的 BJ6PAD 野生型在 37 °C、1 小时、同一 Tris 缓冲液里，pH 8.5 和 9.0 的残活分别为 **59.17–61.10%** 和 **41.45%**。35M 给出 **47.45%** 和 **47.19%**，两点参考区间 MAE 为 **8.73 个百分点**，实测穿过 50% 而预测均低于 50%。两种可能的克隆接头相差约 0.50 个百分点，回放保留两条翻译链。公开记录未给出受测克隆接头读序，严格验证计数为 0。 [Li 等原始研究图 2B](https://doi.org/10.1186/s12896-025-01064-3) · [读图和冻结回放](../../outputs/alkali-mac-training/optimization-v2/source-review/bj6pad-wt/README.md)

新增一个不同家族的公开回顾性残活面板 T3-3AP。成熟链 419 残基，表达插入序列公开，原文直接测序确认成熟 N 端，C 端按天然终止密码子重建。25 °C、24 小时、50 mM 甘氨酸下，pH 10.4 和 11.6 的实测残活分别为 **86.78–89.19%** 和 **0–1.89%**，对应功能负分 **[−13.22, −10.81]** 和 **[−100, −98.11]**。35M 分别预测残活 **22.61%** 和 **21.99%**，未检出 50% 和 80% 的跨越，6 点参考区间 MAE 为 **61.93 个百分点**。pH 值按原始方法与关联专利原图交叉核查，区间来自原始趋势图。冻结训练无同温同时长的条件。这组证据属于一个新构建体和一项独立来源的公开回顾性验证。 [原始论文图 2A](https://doi.org/10.1080/09168451.2017.1356217) · [条件核对与回放](../../outputs/alkali-mac-training/optimization-v2/source-review/t3-3ap-phosphatase/README.md)

新增 GH5 家族 Egl‑237 和 Egl‑Kt 的同工况对照。pH 9.5、0.1 M 甘氨酸–NaOH、40 °C、30 分钟的图读残活约为 **96.4% 和 25.5%**。图读区间给出的差距为 **68.18–73.53 个百分点**，35M 的预测差距为 **1.27 个百分点**。只计三个可单独辨认的图读点时，35M 区间 MAE 为 **35.85 个百分点**。30 °C 的 Egl‑Kt 标记重叠。按公开构建重算的 Egl‑Kt 理论质量与论文所报相差 128 Da，保留为链复核差异。该对照属于一个独立家族的公开参考验证，用于检查固定 pH 下模型能否区分两个受测构建体及其温度响应。 [原始论文图 4](https://doi.org/10.1271/bbb.64.2281) · [序列核对与冻结回放](../../outputs/alkali-mac-training/optimization-v2/source-review/egl237-eglkt/README.md)

新增天然淀粉酶 LAMY 在 10 mM Britton–Robinson 缓冲液、40 °C、30 分钟下的七个碱性格点。实测从 pH 9 到 12 下降 **36.81–39.97 个百分点**，冻结 35M 只下降 **1.56**，七点区间 MAE 为 **36.39 个百分点**。90% 实测阈值夹在 pH 10–10.5，75% 夹在 pH 10.5–11。pH 10.5 的图读区间跨过 80%，80% 阈值缺少相邻确认。从冻结训练找到约 67% 序列一致性的同家族 K38，因此本例用于同家族的新研究回放。天然链 N 端有实测，C 端按同菌株编码序列推定。 [原始论文图 2B](https://doi.org/10.1128/AEM.64.9.3282-3289.1998) · [原始条件和冻结回放](../../outputs/alkali-mac-training/optimization-v2/source-review/lamy-native/README.md)

GH49 的 DexKQ 论文报告 pH 9–13 的残活至少为初始活性的 90%。方法写 25 °C，结果写 30 °C，受测重组链也无法由存档全链与文中表达信息唯一确认。两种温度的工况回放作为来源敏感性分析保存，在独立严格验证中增加 0 条。 [原始论文 §2.3、§4.5 与图 5a](https://doi.org/10.3390/md17080479) · [候选样品核对](../../outputs/alkali-mac-training/optimization-v2/source-review/dexkq-gh49/candidate_manifest.json)

另核对了食品果寡糖加工酶 FopA 的天然链和 Fig. 5B。其 pH 9–11 的读数来自同一 Kolthoff 配方。原图在另一温度试验面板给出初始活性，pH 面板的对照分母仍缺明确交代。FopA 本轮增加 0 条严格留出标签。 [原始研究图 5](https://doi.org/10.1080/00021369.1989.10869350) · [链和分母核查](../../outputs/alkali-mac-training/optimization-v2/source-review/fopa-native/source_review.md)

另查到天然食品加工酶 PG9670 的固定缓冲液残活曲线。其存档成熟链在冻结训练链中无显著同源命中，但蛋白测序在第 17 位同时观察到 Gln 与 Glu，原图也只取得近似读值。按实测混合制备保存来源，严格计分新增 0 条。 [Yamaguchi 等原始实验](https://doi.org/10.1046/j.1432-1327.2001.02019.x) · [制备与读数核查](../../outputs/alkali-mac-training/optimization-v2/source-review/pg9670-native/README.md)

另登记了低温保存下的 GH97 家族 QsGH97a。4 °C、同一甘氨酸–NaOH 缓冲液中，pH 10 的残活图读约为 46.29%（2 小时）及 31.44%（24 小时），pH 11 两项读数均接近零。pH 9 的缓冲配方有两个相交的范围，按来源留档。暴露温度低于冻结模型的 25–40 °C 范围，重组链末端亦待核对，因而作为低温原始参考。 [原始论文图 4D](https://www.nature.com/articles/s41598-023-32161-y/figures/4) · [工况与原始曲线核查](../../outputs/alkali-mac-training/optimization-v2/source-review/qsgh97a-cold/README.md)

Long 等的 GH51 和 GH62 两种酶提供 **16 个**碱后残活图读区间。均以各自未处理酶为参照，在甘氨酸–NaOH 下处理 24 小时。4 °C 的 pH 8–11 两条曲线均接近起始活性。55 °C 时，EpABF62C 由 pH 8 的 **67.60–70.25%** 降至 pH 9 的 **7.11–9.75%**，50% 和 60% 残活跨越都落在 pH 8–9。两种温度均超出冻结主模型的 25–40 °C 范围，重组受测全链末端及缓冲液终浓度仍缺确认。两条链归于同一公开来源，只计作回顾性参考。 [原始图 6](https://link.springer.com/article/10.1007/s00253-020-10867-7/figures/6) · [四条曲线及链复核](../../outputs/alkali-mac-training/optimization-v2/source-review/long-epabf62c-ttabf51a/README.md)

Eggert 等的两条脂肪酶曲线补齐 16 个图示读数和一条成熟链参考。LipA 的活性研究与独立的 1I6W 晶体结构使用同一个表达菌株 BCL1051，参考成熟链为 181 个残基。正文概述 LipA 和 LipB 在 pH 11–12 暴露 48 小时后残活约 80%–95%，但未给室温的具体值或归一化对照定义。另有 45 °C 的短时面板，超出冻结模型温度范围。不同制备的结构资料和活性分开保留，未得到碱后同条件完整性观测。 [原始活性图 3](https://doi.org/10.1046/j.1432-1327.2000.01736.x) · [链和对照复核](../../outputs/alkali-mac-training/optimization-v2/source-review/eggert-bacillus-lipa-lipb/README.md)

### 同 pH 的缓冲液对照

同一 EstSIT01 制备在 pH 9、30 °C、1 小时后，图 2D 中 Tris–HCl 的残活为 **86.78–90.08%**，甘氨酸–NaOH 为 **66.12–69.42%**，两区间至少相隔 **17.36 个百分点**。35M 对载体编码全链在两种缓冲液都给出 **69.17%**，漏掉 80% 示例阈值两侧的区别。该两点使用同一未处理参照。构建体编码链可由公开载体与引物还原，纯化产物的完整末端仍未直接测序；其他甘氨酸–NaOH 高 pH 格点因图文分歧另列。 [Li 等原始研究图 2D](https://bioresourcesbioprocessing.springeropen.com/counter/pdf/10.1186/s40643-024-00776-2#page=7) · [EstSIT01 冻结回放](../../outputs/alkali-mac-training/optimization-v2/source-review/estsit01/README.md)

冻结训练的 62 条酶残活观测里，现有文本编码将 Tris 与甘氨酸指示列各编码为 45 个零和 17 个缺失，缓冲液摩尔浓度字段全部为空。转换因此未保留上述缓冲组分列。规范化 EstSIT01 两个暴露的名称并填入原文共同浓度后，原始指示列能区分两种缓冲液，模型实际接收的向量仍完全一样。 [特征转换定义](../../datasets/alkaliprotein/mac_training_baselines.py) · [冻结回放记录](../../outputs/alkali-mac-training/optimization-v2/source-review/estsit01/frozen-replay/replay_report.json)

已逐条补齐这 **62 条观测的暴露缓冲液**。暴露缓冲液名称覆盖从 45 条增至 62 条，独立浓度字段从 0 条增至 **57 条**。XynR 另外 5 条明确使用 100 mM 储液与酶液混合，保留储液浓度与混合条件，独立暴露浓度留空。Xyn11A-LC 按原文区分 pH 8.5–9 的硼酸／硼酸盐与 pH 9.5–10 的硼酸盐／NaOH。补录表可按 `observation_id` 和 `exposure_id` 追溯，冻结快照、标签和模型保持原样。补齐旧记录仍需搭配 EstSIT01 这类同一构建体、同 pH 的缓冲液对照，才能直接检验模型能否区分配方。 [补录表](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/native-buffer-metadata/native_buffer_overlay.tsv) · [复算脚本](../../datasets/alkaliprotein/audit_native_buffer_metadata.py) · [Xyn11A-LC 原始方法](https://doi.org/10.1186/s12896-016-0310-9) · [XynR 原始方法](https://doi.org/10.1038/s41598-024-57819-z)

### 同温、同时长的工况覆盖

对三个外部参考的 8 个格点，逐点查找冻结训练中的相同暴露温度和时长。EstSL3 对应 16 条训练观测，均来自同一研究，pH 上限为 10。MLipA 对应 0 条。AmA 对应 1 条，只有 pH 11。8 个格点在同温、同时长下均无完全一致的复测协议。该核查展示边际范围之内的工况覆盖，训练分组和预测值仍按原冻结记录。 [逐点工况支持](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/reference_protocol_support.json)

直接查询与 pH 扫描现在同时给出同温、同时长的实测 pH 格点，以及进一步匹配缓冲液名称、浓度、复测协议和分母的观测数。GlcDH 的 10 mM 磷酸盐、25 °C、1 小时查询有 16 条记录符合这些条件，其中 4 条在 pH 10。EstSIT01 的两项 pH 9 查询各有 6 条同温、同时长的记录，原报 Tris–HCl 或甘氨酸–NaOH 配方均无匹配，复测也超出冻结模型支持范围。覆盖计数用于解释工况，预测仍带原有适用性及校准状态。 [逐点支持表](../../outputs/alkali-mac-training/optimization-v2/risk/inference-formulation-support/model_points.tsv) · [直接查询报告](../../outputs/alkali-mac-training/optimization-v2/risk/inference-formulation-support/native_report.json)

将缓冲液补录接入回放的工况核查后，九项公开实验的 33 个代表条件中，**20** 个至少有一个同温、同时长的训练点，**11** 个还匹配原报缓冲液名称及浓度，**1** 个再匹配 pH，**0** 个同时匹配完整复测与对照分母。4 个 AmA 条件和 7 个 LAMY 条件共用同一条 40 °C、30 分钟、10 mM Britton–Robinson 训练记录，只有 LAMY 的 pH 11 点匹配该记录的 pH。公开回放结果可用于检查跨协议误差。 [逐点配方核查与复算](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/reference-formulation-support/README.md)

九项研究的 32 个可辨读数按研究等权汇总时，冻结工况模型和 35M 的公开参考区间 MAE 分别为 **36.19** 和 **29.30 个百分点**。Egl‑Kt 的重叠标记留在工况覆盖表。该汇总仅用于公开外部参考，包含部分受测链边界推定、协议差异和已知同家族来源。严格联合留出指标沿用开头的冻结结果。 [逐研究误差及输入哈希](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/reference-formulation-support/reference_mae_summary.json)

### 公开曲线的同缓冲液阈值复核

七项公开研究有八条可回放的同工况曲线，覆盖 30 个实测点和 22 对相邻 pH 格点。实测在 50% 和 80% 残活处分别确认五次跨越。冻结 35M 分别定位 **0/5** 和 **0/5**，按研究等权的区间 MAE 为 **33.12 个百分点**。剔除训练中有已知同家族或超家族序列的两项研究后，35M 的 MAE 为 **29.26 个百分点**，两档分别仍是 **0/4**。Pel‑15 的 MAE 为 **18.96**，却漏掉 pH 10.5–11 的 80% 阈值及 pH 11–12 的 50% 阈值。BJ6PAD 的 MAE 为 **8.73**，也漏掉 pH 8.5–9 的 50% 阈值。后续验收须同时记录分组 MAE 和相邻格点的跨越定位。这里采用既有冻结点预测，前瞻阈值区间仍待独立校准。 [按研究复核、原始格点及哈希](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/external-threshold-replay/README.md)

允许各曲线独立平移，35M 仍有 **5/8** 条无法同时符合 50% 和 80% 两档已知实测状态。Pel‑15 的 pH 10.5 与 12 两点要求下降超过 30 个百分点，35M 只下降 **0.78**。以后收集同一制备在多个 pH 的曲线，才能直接检验序列与工况交互是否改善这一误差。 [偏移可行范围及限制格点](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/external-threshold-replay/report.json)

另整理了 TCCC41684 野生型脂肪酶 I 的 **9 个**残活读数。30 °C、50 mM 甘氨酸–NaOH、120 分钟下，pH 9、10、11 的图读值分别为 **55%、66%、52%**，各带 ±2.5 个百分点图读范围。中间 pH 的残活较高，说明这些工况下的公开曲线也有局部非单调形状，可在后续设计中保留这一变化。受测成熟链及其末端仍待核实，九个点登记为工况参考。 [Liu 等原始图 2B–D](https://pubs.rsc.org/en/content/articlehtml/2017/ra/c7ra06307e) · [原读数和序列审查](../../outputs/alkali-mac-training/optimization-v2/source-review/liu2017-pcl-wt/README.md)

原生内切葡聚糖酶 **Egl‑252** 有同株 CDS 和实测 N 端支持的成熟参考链。原文图 2B 记录 30 °C、30 分钟后相对未处理对照的残活，pH 11 为甘氨酸–NaOH 与磷酸盐交界。成熟 C 端按 CDS 重构，当前缺可复算的逐点图读结果，保留为后续残活回放的来源线索。 [Endo 等原始研究](https://pubmed.ncbi.nlm.nih.gov/11693906/) · [序列与测定复核](../../outputs/alkali-mac-training/optimization-v2/source-review/endo2001-egl252/README.md)

多结构域木聚糖酶 **rXynSL3** 在同一 0.1 M 甘氨酸–NaOH 缓冲液、37 °C、1 小时后，pH 9、10、11、12 的图读残活约为 **100%、99%、96%、94%**，均相对初始酶活。记录保留 ±2 个百分点的图读范围。其插入核心为 1,320 残基，超过冻结训练链的 244–480 残基，实际标签及链端仅有部分实验证据。四点作为长链外部参考，严格冻结验证新增 0 条。 [原始图 5C](https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2016.02120/pdf#page=5) · [读数及构建体证据](../../outputs/alkali-mac-training/optimization-v2/source-review/wang2017-xynsl3/README.md)

海藻酸裂解酶 **Alg2A** 在 50 mM Tris–HCl、30 °C 暴露 24 小时后，pH 8.5、9、10 的实测残活约为 **73.8%、73.3%、70.7%**，依原图以该制备的初始活性为 100%。在这三个冻结暴露范围内的 pH 点，35M 的回顾性区间 MAE 为 **14.08** 个百分点，工况模型为 **33.58** 个百分点。两种链末端解释下的 35M 预测最多相差 **0.29** 个百分点。三个图读区间都在 50% 与 80% 之间。作者的成熟重组构建由引物和载体重建，受测蛋白末端未直接测定。训练中同温同时长的三个点使用硼酸盐并覆盖 pH 11–13，无同配方与同复测。这项研究为一个外部回顾性参考，严格最终测试仍为 0 条。 [原始图 2b 与方法](https://zjubiolab.zju.edu.cn/shiji/userfiles/lab-paper/000585-20130315184244.pdf#page=6) · [冻结回放与支持审查](../../outputs/alkali-mac-training/optimization-v2/source-review/huang2013-alg2a/README.md)

木聚糖酶 **rXynAHJ3** 在同一 0.1 M 甘氨酸–NaOH、37 °C、1 小时下，pH 10、11、12 的残活约为 **93.5%、91.0% 和图基线附近**。50% 与 80% 阈值均夹在 **pH 11–12**。35M 的三点回放为 **34.01%、33.49%、32.96%**，区间 MAE 为 **47.96** 个百分点，两档跨越均漏检。工况模型的 MAE 为 **50.74** 个百分点。同温同时长有 16 条训练记录，均用硼酸盐，pH 最高为 10，复测协议均不同。回放使用引物确认的 344 残基插入序列，未确认受测末端，冻结训练另有同家族同源链。该面板归入公开回顾性参考，严格最终测试新增 0 条。实测查询能查到两个阈值区间和相应功能负分，理化点分及总点分留空。 [原始图 5a](https://doi.org/10.1007/s10295-012-1113-1) · [冻结回放](../../outputs/alkali-mac-training/optimization-v2/source-review/zhou2012-xynahj3/README.md) · [实测查询](../../outputs/alkali-mac-training/optimization-v2/risk/inference-formulation-support/profile_report.json) · [本面板的负分表](../../outputs/alkali-mac-training/optimization-v2/risk/inference-formulation-support/signed_risk_table.tsv)

PCL 的 120 分钟实测均值扫描显示，野生型从 pH 10 到 11 下降并跨过 50%。N157F 只在 pH 10 的均值和图读取值范围达到 80%，两侧实测格点均低于 80%，其中 pH 10 的实验标准差仍覆盖 80%。同一曲线可出现上穿和下穿，数据无需单调。对应 18 条功能负分保留各自实测区间，理化分和总点分缺直接读数。 [原始图 3B–D](https://doi.org/10.1016/j.ejbt.2019.04.002) · [实测格点输出](../../outputs/alkali-mac-training/optimization-v2/source-review/huang2019-pcl-paired/observed_profile_report.json) · [逐读数功能负分](../../outputs/alkali-mac-training/optimization-v2/source-review/huang2019-pcl-paired/observed_risk_table.tsv)

新增 Bai 等 **XynA4** 的五个甘氨酸–NaOH 图读点。以同一 0.1 M 缓冲液、37 °C、1 小时处理后，pH 12 的残活为 **78.51–82.51%**，超过 50%，80% 处未能判定。冻结 35M 预测 **18.66%**，五点区间 MAE 为 **62.52** 个百分点。同一名义暴露下，另外两份文献的 rXynSL3 与 rXynAHJ3 在 pH 12 分别为 **91.9–95.9%** 与 **0–2.1%**。三项各用自己的初始酶活为参照，复测 pH、温度或底物有差异。这些结果用于审查暴露相同而复测不同的误差，构建体与复测的独立贡献仍待同一试验验证。XynA4 回放使用天然核心，冻结合格最终测试新增 0 条。 [Bai 等原始图 3b](https://doi.org/10.1007/s10295-009-0662-4) · [三项暴露对照及冻结回放](../../outputs/alkali-mac-training/optimization-v2/source-review/bai2010-xyna4/README.md)

天然 APC9451 β-淀粉酶在同一 Britton–Robinson 缓冲液、30 °C、3 小时暴露后，pH 9、10、11 的活性为原文处理系列峰值的 **88.9%、72.1%、24.7%**。按该分母，80% 在 pH **9–10** 下穿，50% 在 **10–11** 下穿。加入请求但未测的 pH 9.5 后，80% 的两端证据保留为带未测点的区间，50% 相邻跨越仍成立。参考成熟链有同株基因、实测 N 端和两个内部肽支持，C 端未经核实，来源也缺未处理 T0。结果保留原始相对活性，严格最终验证和功能负分均未新增。 [原始专利图 4](https://patentimages.storage.googleapis.com/a0/7f/ea/d58fc2b620c8e1/EP2454942A1.pdf#page=34) · [来源与端点](../../outputs/alkali-mac-training/optimization-v2/source-review/flexus-apc9451-baf/README.md) · [加入未测格点的查询结果](../../outputs/alkali-mac-training/optimization-v2/source-review/flexus-apc9451-baf/measured_profile_report.json)

另复核了两份工业酶的 pH 资料。SAPHM 的报告完整质量与 N 端锚定的候选成熟链质量差约 10%，部分 pH 格点的缓冲液归属不明确。另一项专利报告可辨的残活跨越，但对照为另一温度和 pH 的同时长样品，受测链的 C 端记录也与质量核对不一致。两项均保留原始证据，严格验证新增 0 条。 [候选数据准入审计](../../outputs/alkali-mac-training/optimization-v2/source-review/industrial-m4-saphm-2026-12-09/README.md)

蜂蜜 α-淀粉酶 AMA 的公开冷藏实验中，4 °C、24 小时的同配方碱性三点残活为 **41.6%、16.2%、9.6%**，均低于 50%。相邻的 pH 8.1 点使用另一种缓冲液，同配方的 50% 或 80% 跨越仍未知。论文有可见链覆盖 474 残基的晶体结构，结构与溶液受测样品缺共同批号和溶液末端确认。4 °C 低于冻结开发模型的温度范围，本面板保留为来源实测。 [原始论文图 2b](https://www.mdpi.com/1420-3049/31/15/2615) · [读数与结构端点核查](../../outputs/alkali-mac-training/optimization-v2/source-review/saburi2026-honeybee-ama/README.md) · [分配方实测查询](../../outputs/alkali-mac-training/optimization-v2/source-review/saburi2026-honeybee-ama/measured_profile_report.json)

Yang 等 PFTA 的同配方残活曲线提供了一个有完整质量支持的重组构建体。pH 9、10、11 的读数为初始酶活的 **95.8%、94.0%、91.8%**，图读容差各为 ±2 个百分点，六个登记格点均达到 80%。原报重组构建为 653 残基，高于冻结训练的 244–480 残基范围，同暴露配方及复测无匹配训练记录。直接运行冻结回放时，35M 的三个原始输出约为 **−28% 至 −29%**，即便按物理范围截到 0%，区间 MAE 仍为 **91.87** 个百分点。常规入口展示来源实测，模型预测和校准阈值留空。此面板归入外部适用性诊断。 [原始图 3B](https://doi.org/10.1128/AEM.70.10.5988-5995.2004) · [冻结回放](../../outputs/alkali-mac-training/optimization-v2/source-review/yang2004-pfta/frozen-reference-replay/replay_report.json) · [常规查询](../../outputs/alkali-mac-training/optimization-v2/source-review/yang2004-pfta/model_profile_report.json)

残活入口从已校验的冻结队列读取实测链长范围，逐链比较查询长度。PFTA 在软件对照中换用训练复测协议后，旧入口在 pH 11 曾返回 **42.79%** 的工况估计。直接入口和 pH 扫描只在链长位于训练的 **244–480** 残基范围且工况符合支持条件时给出残活估计。按 PFTA 实际复测协议查询，六条原文读数和最高已测达标 pH 11 均正常返回。链长范围属于适用性门槛，联合校准仍需独立资料。 [受控回归报告](../../outputs/alkali-mac-training/optimization-v2/source-review/yang2004-pfta/chain_length_gate_regression.json)

大豆异黄酮加工用 AsBG1 在 37 °C 暴露 1 小时后，pH 9、10、11、12 的初始活性归一化图读分别约为 **109.7%、106.9%、48.8%、5.2%**。80% 的图读两端落在 pH 10–11，pH 11 的读图区间仍跨 50%。预期受测构建为 460 残基，原文给出约 52 kDa 的凝胶表观质量。pH 9–12 的暴露配方未逐点确认，因此同配方阈值和严格外测资格留空。 [原文图 2c](https://link.springer.com/article/10.1007/s10295-018-2040-6) · [图读及构建、缓冲审计](../../outputs/alkali-mac-training/optimization-v2/source-review/cao2018-asbg1/README.md)

ELBn12 脂酶在同一 50 mM 甘氨酸–NaOH、30 °C 暴露 1 小时后，pH 9、10、11 的残活图读约为初始活性的 **98.7%、99.2%、88.3%**。pH 11 的原图误差棒下界约在 80%，误差定义未注明。克隆 DNA 核实了 292 残基插入，受测产物全链仅有约 30 kDa 的活性凝胶支持，因此保留为来源参照。 [原文图 7 及方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC4166299/) · [三点图读和受测链核查](../../outputs/alkali-mac-training/optimization-v2/source-review/farrokh2014-elbn12/README.md)

王棕叶过氧化物酶 RPTP 有独立研究建立的 323 残基整链序列和天然蛋白完整质谱，晶体 3HDL 建模范围为 304 残基。另一项 25 °C、3.5 小时后的残活实验将各系列峰值设为 100%，缺自身初始活性的可用分母。同一酶的早期 pH 暴露面板使用 70 °C，超出冻结残活开发队列的温度范围。不同研究的受测批次没有共同标识，本次严格外测未新增。 [整链研究](https://doi.org/10.1016/j.jsb.2009.10.009) · [晶体记录](https://www.rcsb.org/structure/3HDL) · [25 °C 曲线](https://doi.org/10.1016/j.bios.2005.01.008) · [70 °C 曲线](https://doi.org/10.1016/S0168-9452(01)00466-6)

另找到两条有完整受测材料证据的 Thermococcus 生物加工用 S8 蛋白酶曲线。两份公开专利各自通过 Edman 和完整质谱核对了纯化制备，成熟链分别为 **318、321 残基**。37 °C 暴露 2 小时后，pH 9、10、11 在第一条曲线中为 **102%、98%、99%**，第二条为 **100%、99%、98%**。两个分母都是 5 °C 放置 2 小时的样品，且各自使用不同的复测 pH。原文缺冷藏样品相对未处理初始酶活的定量关系。22 条读数按各自试验参照归档，严格初始归一验证没有新增。 [S8A 原表](https://patentimages.storage.googleapis.com/07/fc/05/6bd9fc829adec4/WO2016196202A1.pdf#page=69) · [S8 原始实验](https://patents.google.com/patent/WO2018098124A1/en) · [受测材料及冷藏参照](../../outputs/alkali-mac-training/optimization-v2/source-review/thermococcus-s8-cold-controls/README.md)

从 WIPO 原始序列表恢复了上述两条成熟链，并按原报告的末端和质量校验。在各自实验内部用 pH 9 当分母，冷藏对照因子会相消。冻结预测也各自以 pH 9 为分母。pH 10 和 11 共四个比较点的相对形状差异，M1 平均 **0.84**，35M 平均 **1.11** 个百分点。两条曲线接近水平。S8A 的发表读数在 pH 10 到 11 有小幅回升，两个冻结模型均下降。常规入口对六个查询均报告冷藏分母超出冻结模型支持范围。这个回放只检查同一 S8 家族两条短曲线的相对形状，逐构建体初始残活检验仍缺该数据。 [四点相对变化](../../outputs/alkali-mac-training/optimization-v2/source-review/thermococcus-s8-cold-controls/frozen-shape-replay/shape_comparison.tsv) · [冻结回放校验](../../outputs/alkali-mac-training/optimization-v2/source-review/thermococcus-s8-cold-controls/frozen-shape-replay/shape_replay_report.json)

两条 S8 曲线的 20 个暴露格点与 2 个冷藏对照已进入统一证据表。pH 9–11 在 37 °C 暴露 2 小时后均达到各自冷藏对照的 80%。按原表公布的点值换算，若要确认三点均达到未处理初始活性的 80%，每份冷藏样品至少需要保有自身初始活性的 **81.63%**。原文缺少这项测量，初始活性阈值查询没有匹配格点。本批无碱后完整母体回收资料。 [实测阈值查询](../../outputs/alkali-mac-training/optimization-v2/source-review/thermococcus-s8-cold-controls/measured_profile_report.json) · [分母与换算核查](../../outputs/alkali-mac-training/optimization-v2/source-review/thermococcus-s8-cold-controls/README.md)

Chen 等的 GH168 原始补表提供 9 种海藻多糖酶的三次重复读数。已核对 108 条原表记录，并把 pH 9–11 的 36 个材料／条件案例接入证据表。每个工况保留绝对 U/mg 与相对原表 `CON` 的百分比，共 72 条展示记录。25 °C、1 小时的 pH 9 暴露中，碳酸盐相对 PBS 的读数差异为 **−10.46 至 +9.58 个百分点**。Pb41GH168_IV 的碳酸盐面板在 pH 9、10、11 分别为 **99.88%、77.75%、61.59%**，按原表均值在 **pH 9–10** 跨过该 `CON` 对照的 80% 阈值。9JOS 的 409 残基序列可用于查询相应参考构建体。对照处理史和溶液受测链末端待核，严格外测新增 0 条。 [原文与补表](https://doi.org/10.1038/s41467-025-63891-4) · [配方比较与读数](../../outputs/alkali-mac-training/optimization-v2/source-review/chen2025-gh168/README.md)

复核两项食品蛋白酶资料。Prince 甜瓜天然蛋白酶在 20 °C 暴露 24 小时后用固定的酪蛋白活性复测，图 6B 以各暴露样品中的最大值归一，缺同批未处理初始读数。同一研究的另一项实验在 pH 7.2 观察到 67 kDa 母体自切，同时报告酪蛋白活性保持。这条观察支持分别测母体和功能，碱后分数仍缺配对读数。菠萝皮资料有各 pH 的零时点，读数来自粗提物在各自 pH 下的脱胶时间，无法定位单条受测成熟链或统一到同一固定复测。本次严格外测新增 0 条。 [Prince 甜瓜原文](https://www.jstage.jst.go.jp/article/bbb1961/53/4/53_4_1009/_pdf) · [菠萝皮原文表 2](https://doi.org/10.1155/2021/9964337)

另核对商品鸡蛋清溶菌酶 L6876 的五个图读点，pH 8–12 的相对读数约为 **78.5%、67.5%、65.3%、62.1%、53.6%**。厂家给出 P00698 的成熟链关联。论文方法明确描述 pH 8–11 的 25 °C、20 分钟暴露，图中的 pH 12 超出方法列明范围。暴露缓冲液、归一化分母及碱处理后的整链回收均缺原始数据。五个点保存为文献参照。 [原始方法及图 3B](https://www.mdpi.com/2072-6643/17/23/3730) · [厂家与图读复核](../../outputs/alkali-mac-training/optimization-v2/source-review/liu2025-hewl-ph/README.md)

pH 阈值输出要求同一冻结模型和同一登记验证组提供覆盖整条 pH 网格的联合预测区间。只有相邻两点的区间分别完全达到阈值及完全低于阈值时，才输出两个实测格点之间的范围。区间跨过阈值的点保留为未判定。当前冻结模型缺少合格的联合校准数据，阈值范围留空。 [pH 曲线实现](../../datasets/alkaliprotein/ph_tolerance_profile.py)

现已接通锁定校准到 pH 网格的入口。它从已审计的预测输入、模型锁和前瞻回执生成同一组的联合区间。校准和最终队列使用同一个预登记网格和固定暴露、复测及对照。每个组须覆盖全部格点，缺点、改配方或多阶段条件均无法出具区间。端到端测试覆盖有实测和待实测两种状态，在独立实测中出现未覆盖时会如实呈现。 [登记与复现命令](mac_training_external.md#登记-ph-网格的联合区间和阈值)

复核 62 条严格留出观测后，五个独立联合组中仅四个组的最大误差有有限上界，另一个组含右删失读数。现有 90% 组级校准规则至少需要 **9 个独立且误差上界有限的组**。14 条同配方曲线只有 3 个联合组，9 种精确配方和复测协议组合均没有跨组重复。历史数据用于诊断，正式独立校准的合格组数为 0。 [组级校准资格与复算](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/calibration_feasibility/README.md)

正式校准和独立最终验证现在要求登记锁定预测输入回执。回执绑定实际评分工况表、链序列、表征文件、冻结模型及预测结果哈希。旧批次仍可审计。正式校准半宽和最终覆盖率只对具有已验证回执的批次生成。真实受测材料、测量条件、对照、来源独立性和时间仍依据原始记录复核。 [前瞻与回执验收](mac_training_external.md)

另计算了固定预测曲线形状、允许整条曲线上下移动时能达到的最低区间 MAE。对 35M，EstSL3 两个同缓冲格点的下界为 **27.10 个百分点**，AmA 四点的下界为 **29.59 个百分点**。平移量由当前已公开的结果直接求理论下界，仅用于检验曲线形状误差。 [曲线形状误差复算](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/reference_curve_shape/README.md)

### 同一酶的装配和复测活性

GlcDH 原文补录 9 条凝胶过滤峰指认、1 条二聚体比例右删失标签和 2 条圆二色谱构象代理读数。E170K 在 pH 10.5、25 °C、1 小时后，凝胶过滤报告超过 90% 解离为二聚体，同条件的活性复测约为 26%。凝胶过滤与活性试验的蛋白用量与读数条件不同，作者提出 pH 8 的复测可能使一部分酶重新组装。两项记录保留各自原始端点。链断裂在该面板中没有直接测量。 [GlcDH 原文方法、图 1–3、讨论](https://journals.asm.org/doi/full/10.1128/aem.71.6.3285-3293.2005)

用三条 GlcDH 构建体的 12 条实测残活区间和 12 条结构读数验证了新版负分表。E170K 在 pH 10.5 的原始残活区间为 17–35%，给出功能负分 **[−83, −65]**。二聚体比例保留为 **>90%**，pH 9.5 圆二色谱保留“α 螺旋代理读数无显著改变”，两者均没有直接的理化保留分和总分。 [负分表输入与结果](../../outputs/alkali-mac-training/optimization-v2/risk/glcdh_observed_risk_table.tsv)

KLK8 在 pH 8.5、37 °C 孵育 24 和 34 小时后，银染的 31 kDa 全长条带消失，仍测得 **18% 和 9%** 残活。酶谱另显示一个约 21 kDa 的片段仍有活性。该面板包含自催化断裂，银染也缺少量化检测限，整链保留百分比留空。XT6 木聚糖酶在 pH 10 和 11 的碱洗脱流程中，色谱峰回收分别为 **90%、100%**，酶活回收为 **85%、83%**。两者是不同分母的工艺读数，完整链回收未定量。 [KLK8 原始图 2](https://doi.org/10.1074/jbc.M110.125310) · [KLK8 读数](../../outputs/alkali-mac-training/optimization-v2/source-review/eissa-klk8-autolysis/README.md) · [XT6 原始研究](https://doi.org/10.1007/BF00164485) · [XT6 读数](../../outputs/alkali-mac-training/optimization-v2/source-review/fishman-xylanase-t6-elution/README.md)

新增 Florence 的 19 条二硫桥损伤参考记录，保留每分子的读数、检测限、重复数和桥键基数。实验为 25 °C、0.2 mol/L NaOH，持续读到平台，样本缺少统一终点时间及直接的受损桥定位。单独的 Asp–Gly 六肽试验在所测 pH 大于 6 的条件下只观察到异构化产物，支持在负分表中把化学改变、链断裂和序列组成提示独立记录。全 Asp 样例的断裂率继续留空。 [Florence 原文表 1](https://doi.org/10.1042/bj1890507) · [Oliyai 和 Borchardt 原始试验](https://doi.org/10.1023/A:1018981231468)

另一项 Asp–Asp 原始研究在 pH 3.6–9 测量模型肽的位点异构化速率。同一 `DIDDDM` 片段在 Fab 结构中的异构化快于游离合成肽。该受测端点是异构化，不能用来定量 pH 10 下全 Asp 主链的断裂率。 [Yi 等原始研究](https://doi.org/10.1002/jps.23423)

同一研究的双端封闭六肽 **Ac–YADDFK–NH₂** 在 pH 8 暴露 63 天后，原构型母峰约占 **82%**，D3 和 D4 的异构化产物组各约 **8%**。低位图标交叠，保留约 ±2 个百分点的图读容差。实测查询核对两端封闭状态，保留 D3、D4 的原始峰面积。作者把早出水解片段排除在动力学积分之外，pH 8 条件缺短片段检测限和回收率，整链负分留空。 [来源数据及分母](../../outputs/alkali-mac-training/optimization-v2/source-review/yi2013-yaddfk-isoasp/README.md) · [带位点的原始读数表](../../outputs/alkali-mac-training/optimization-v2/source-review/yi2013-yaddfk-isoasp/source_score_table.tsv)

### 配对的物理、化学和功能证据

谷胱甘肽在 pH 9.69、60 °C 约 51 小时的两项原文图读中，**还原态母体剩 59–62%，溶液还原力剩 78–81%**。两项各自相对起始值，断链后的半胱氨酰甘氨酸也可贡献还原力。近时样品的共同工况可核对，原文未给同安瓿分样。母体含 γ‑Glu–Cys 异肽键，记录保留母体与溶液读数，标准 α 肽链完整性字段留空。 [原始母体曲线](https://doi.org/10.1248/cpb.28.514) · [原始还原力曲线](https://doi.org/10.1248/cpb.28.521) · [图读和分母核查](../../outputs/alkali-mac-training/optimization-v2/source-review/aruga-glutathione-parent-reducing-power/README.md)

药用猪胰酶的公开应力试验提供了峰面积与独立酶活的对照。同一原料编号在室温、0.05 N NaOH 处理 60 分钟后，胰蛋白酶 P2+P3 峰面积和胰蛋白酶活性分别为各自未处理参照的 **89.1% 和 64.8%**，两项均由原表校正损失取补数。色谱检测离心上清，活性另行制样。整链回收率和逐样品配对未报告。 [原始专利碱处理及表 12](https://patents.google.com/patent/US9677114B1/en) · [峰面积、活性与参照](../../outputs/alkali-mac-training/optimization-v2/source-review/akula-wang-pancreatin-alkali/README.md)

天然食品防腐肽 nisin A 的同批试验给出了母体色谱与功能双读数。pH 8 暴露后，两项图读均约 **10%**，各自的图读区间为 **9–11%**。色谱识别的是原生母体峰，受修饰的全长肽可能落在该峰之外。原文也缺样品级外标积分和全链质量平衡，整链绝对回收仍留空。 [原始研究图 6](https://doi.org/10.1128/aem.61.8.2873-2878.1995) · [同批读数及分母核对](../../outputs/alkali-mac-training/optimization-v2/source-review/rollema-native-nisin-a/README.md)

牛乳铁蛋白研究有外标色谱方法，正文初试报告约一半降解。另一个暴露时程的图 A6、A9 有对照但存在峰重叠，原始积分、完整质量和同份样品功能读数缺失。卵转铁蛋白的 pH 8 和 9 提取样品均有约 **79%** 的铁结合读数，电泳纯度和提取率来自回收沉淀，其他组分和起始完整链缺定量。两套数据可分别审查色谱与功能读数，均缺同批全长共价链回收和功能双标签。 [乳铁蛋白外标与原图](../../outputs/alkali-mac-training/optimization-v2/source-review/osel-lactoferrin-alkaline/README.md) · [卵转铁蛋白原图读数](../../outputs/alkali-mac-training/optimization-v2/source-review/su-ovotransferrin-extraction/README.md)

FDA 原始质审新增四个贝伐珠单抗批次的 pH 7.5、40 °C、14 天读数。还原 CGE 全尺寸重、轻链的合计信号下降 **6.3–8.7 个百分点**。细胞相对效价在三个批次下降，另一批由 **84% 变为 92%**，FDA 复核认为该升高最可能来自测定变异。按批次和时间把 SEC 单体、CGE 主峰和碎片、效价的 **32 条原始读数**加入序列查询。审评没有说明第 0 天取样与换液的先后，也未给原始投入归一化的完整链回收率，相关负分留空。 [FDA 原始审评表 3.2.R.3-21](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2019/761099Orig1s000ChemR.pdf#page=110) · [批次和序列来源](../../outputs/alkali-mac-training/optimization-v2/source-review/zirabev-fda-ph75/README.md)

人源 decorin S34A 的原文给出了 329 残基成熟参考链和 pH 10、5 天应力后的 SEC 结果。相对另一组室温 5 天样品，SEC 主峰从 **99.3% 到 94.1%**，高分子峰从 **0.7% 到 5.9%**。碱组的确切温度与缓冲液没有报告，胶原结合在另外的试验中测量。数据按 SEC 峰面积留档，完整链保留和配对功能缺失。 [原始研究图 1F、1H](https://pmc.ncbi.nlm.nih.gov/articles/PMC13175769/figure/fig1/) · [成熟链与 SEC 读数](../../outputs/alkali-mac-training/optimization-v2/source-review/decorin-s34a-sec-ph10/README.md)

牛肝过氧化氢酶在同来源滴定面板中孵育 2 小时。pH 10 的活性和 222 nm 圆二色谱信号分别为各自 pH 7 参照的约 **58% 和 95%**；pH 11 活性接近图基线，光谱仍约 **76%**。另一批分样的凝胶过滤在 pH 11.5 指认单体，加入 3 M KCl 后指认四聚体样峰。恢复实验另有时温协议，未与图 1 的活动和光谱合并。未记录图 1 两种测量的共同暴露温度、等分样关系和完整受测链末端，原读数单独留档。 [原始论文](https://doi.org/10.1046/j.1432-1327.1998.2550178.x) · [活性、光谱及装配的原读数](../../outputs/alkali-mac-training/optimization-v2/source-review/prajapati-bovine-catalase/README.md)

牛乳清蛋白的 15 组条件提供了完整质量峰和还原胶的同工况对比。在初始 pH 9 和 11、90 °C、3 小时后，α‑乳白蛋白和 β‑乳球蛋白 A/B 的完整质量峰未检出，另制的还原胶样仍见全尺寸条带。两种方法的取样和上清处理不同，且来源缺少质量回收分母与未检出上限。另一项独立原位滴定在 β‑乳球蛋白 A/B 混合物观察到约 pH 11 的光学构象转变，在 pH 12.35 仍估计约 20% β 折叠和 10% α 螺旋成分。两组研究分别保留全长检测和二级结构读数。 [乳清原文图 1–2](https://doi.org/10.1016/j.foodchem.2022.132884) · [全长信号](../../outputs/alkali-mac-training/optimization-v2/source-review/accardo-whey-intact-signals/README.md) · [构象滴定](../../outputs/alkali-mac-training/optimization-v2/source-review/taulier-chalikian-lactoglobulin/README.md)

同标称 pH 11 的牛 B 型与混合猪奶 β‑乳球蛋白也显示了读数差异。按作者根据质谱电荷态面积估算，类天然折叠组分约为 **32% 和 77%**。远紫外 CD 解卷积的无序二级结构比例约为 **51% 和 50%**。质谱换算假定各构象的离子化效率相同，测量时长与液滴温度未报告。12 条原始观测保留各自分母和测量条件。 [原始论文图 1–3](https://doi.org/10.1002/jms.1019) · [逐方法与 pH 读数](../../outputs/alkali-mac-training/optimization-v2/source-review/bovine-porcine-lactoglobulin/README.md)

人血清白蛋白在含抗坏血酸的 NaOH 工况中处理 4 小时后，全尺寸胶带减弱，LC–MS/MS 报告 **13 个**脱氢丙氨酸位置。用 P02768 成熟链拓扑复核，13 个位置归入 **8 对**天然二硫键，5 对的两个端点均有报告。Cys53 有公开代表串联谱。全尺寸带保留为定性实测，完整主链回收率和二硫键损伤比例缺少校准。图 9 肽段的 **N44–E45、N61–C62** 两个边界保留为候选，源实验尚未排除进样后的碎裂。 [Ogasawara 等原始图 5–9](https://www.mdpi.com/2076-3921/15/11/1379) · [UniProt P02768](https://www.uniprot.org/uniprotkb/P02768/entry) · [可复核的序列和桥对](../../outputs/alkali-mac-training/optimization-v2/source-review/ogasawara-hsa/README.md)

艾塞那肽的公开稳定性实验在 pH 8.5、37 °C、4 周测得 RP-LC 母峰 **20.3 ± 1.1%**、脱酰胺峰组 **77.8 ± 1.9%**，SEC 总面积为自身第 0 天面积的 **61.1 ± 12.1%**，CD 螺旋比例从 **73.7 ± 3.4%** 降到 **18.8 ± 4.0%**。原文报告的是均值和 SEM，母峰百分比的换算公式未披露。质谱使用另一组温度和时长。此次登记四种 pH 下的 **21 条**原读数，母峰、总信号和构象分开报告，完整主链保留率缺少直接测量。 [Benet 等原始研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC8398870/) · [端点与分母核对](../../outputs/alkali-mac-training/optimization-v2/source-review/benet-exenatide-orthogonal/README.md) · [原始读数 TSV](../../outputs/alkali-mac-training/optimization-v2/source-review/benet-exenatide-orthogonal/readouts.tsv)

催产素在 pH 9、40 °C 和 70 °C 的未修饰母峰消失速率分别为 **0.096 和 2.212 日⁻¹**。补录表 I 的 16 个工况及碱处理图中的产物归属。可定位到 **Gly9 末端酰胺**及 **Cys1–Cys6 硫桥**的化学变化。原文一处 Asn 编号与源序列冲突，受影响的两个峰按 **Gln4／Asn5** 候选区域保留。修饰产物仍有九肽形式，母峰速率不能计算全部完整主链的保留率。 [Hawe 等原始研究](https://doi.org/10.1007/s11095-009-9878-2) · [母峰速率和产物核对](../../outputs/alkali-mac-training/optimization-v2/source-review/hawe-oxytocin/README.md)

复查冻结快照的 3,942 条观测。证据等级 A 共 118 条，其中功能 114 条、物理 2 条、化学 2 条。6 个明确登记的桥接组包含 49 条观测。严格要求确认受测全链身份、共享暴露、同一受测材料的等分样，以及三类可定量的原生测量。满足条件的三联共有 **0** 组。相同残活端点的 62 条 A 层观测已全部纳入冻结视图。 [可复算快照审核](../../outputs/alkali-mac-training/optimization-v2/source-review/evans-igg4/snapshot_gap_audit.json)

新增 Kronsbein 等的曲妥珠单抗数据。受测产品和成熟轻重链序列见原文与补图 S19。补表按同一个试验编号报告 SEC 大小分布、LC-MS 位点变化和 HER2 结合。两个入表的碱处理均未添加氧化剂和葡萄糖、无光照，各配同温、336 小时的 pH 5.5 对照。按相同试验制备编号可配成 **2 组定量三联**，来自 **1 项研究、1 种构建体**。原文未报告盲测、试验批号和三个检测是否源于同一等分样。 [原始研究](https://doi.org/10.1016/j.ijbiomac.2026.152614) · [公开原始补表](https://ars.els-cdn.com/content/image/1-s2.0-S0141813026025419-mmc5.csv) · [配对数据与方法](../../outputs/alkali-mac-training/optimization-v2/source-review/kronsbein-trastuzumab/README.md)

| 碱处理 | SEC 高分子峰面积，对照 → 处理 | 轻链 N30 脱酰胺，对照 → 处理 | N30 局部负分 | HER2 结合相对匹配对照 | 功能负分 |
| --- | ---: | ---: | ---: | ---: | ---: |
| pH 8、25 °C | 0.10% → 0.30% | 3.70% → 20.30% | −16.60 pp | 92.31% | −7.69 pp |
| pH 9、40 °C | 0.10% → 1.10% | 4.20% → 95.90% | −91.70 pp | 60.79% | −39.21 pp |

两组条件同时改变了 pH 和温度，各自与同温对照比较。HER2 比例按试验与对照的 SPR 信号计算，原文各自相对独立标准的读数仍可追溯。六组脱酰胺端点保留单个位点或联合质谱区域。SEC 峰面积属于物理读数，整链保留比例、全局化学分与总分留空。新增公开试验用于验证读数配对和负分计算，八轮酶活误差与两类完整性预测的校准状态按冻结报告。 [统一实测负分表](../../outputs/alkali-mac-training/optimization-v2/risk/evidence_signed_risk_table.tsv)

补入两个 pH 7.5 条件后，40 °C、336 小时的 HER2 结合读数在 pH 5.5、7.5、9 分别为同温对照的 **100%、86.19%、60.79%**。pH 7.5 和 9 的格点夹住 80% 示例读数，原文两点属于不同试验组，当前用于描述性对照。25 °C 下的 pH 5.5、7.5、8 三点均高于 80%。 [六点读数和工况](../../outputs/alkali-mac-training/optimization-v2/source-review/kronsbein-trastuzumab/ph_profile_readouts.tsv)

在四个有温度匹配对照的比较中，轻链 N30 都是六个测量位点或联合区域中变化最大的一个，碱处理后脱酰胺增量为 **11.5–91.7 个百分点**。N30 的序列上下文为 Asn–Thr，当前 Asn–Gly 提示四次均漏标。以 5 个百分点为描述性分界时，NG 覆盖六条高于或等于分界的读数中的两条。联合质谱区域只算一个测量，结果限定在这一个抗体的六个测量区域。 [位点复核](../../outputs/alkali-mac-training/optimization-v2/source-review/kronsbein-trastuzumab/covered_site_agreement.tsv) · [可复算脚本](../../datasets/alkaliprotein/audit_kronsbein_trastuzumab.py)

- 原生 subtilisin 在 pH 12、30 °C 处理 10 分钟后，ALP I 的完整大小主带和残活信号均消失，NAT 两项均约为各自 pH 7 对照的 30%，Sendai 在同面板稳定。此处使用论文的定量或定性原读数，主带保留独立于整链完整分。 [原始研究图 1](https://www.jstage.jst.go.jp/article/biochemistry1922/129/5/129_5_675/_pdf#page=3) · [配对登记](../../outputs/alkali-mac-training/optimization-v2/source-review/subtilisin-pair/README.md)
- Evans 等的匿名双特异性抗体在碱处理样品组中测得 **98.5% SEC 单体、7.8% 非还原 CE-SDS 低分子组分、76.5% CDR 脱酰胺和 32% 相对效价**。表 2 写 pH 8.6，方法写标称 pH 8.5，保留两处记录。序列和等分样关系未公开。 [原始论文表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11042060/#t0002) · [11 条原读数及工况](../../outputs/alkali-mac-training/optimization-v2/source-review/evans-igg4/README.md)
- Tesaro 的 dostarlimab 第 1 批用 NaOH 滴定至 pH 9 后在 40 °C 暴露 7 天。未处理、滴定后立即取样、7 天的 SEC 单体峰面积分别为 **99.1%、91.7%、90.4%**，同一批的细胞相对效价为 **98%、99%、96%**。重链 **N380** 的脱酰胺由 **8.4% 升至 27.8%**，局部负分为 **−19.4 个百分点**。**N385** 由 **<1.0% 升至 27.2%**，局部负分区间为 **[−27.2, −26.2) 个百分点**。两种 CE-SDS 方法的片段汇总范围为 **2.0–4.2%**，未处理为 **0.6–1.0%**。来源说明滴加时局部经历了更高 pH。峰面积、片段范围和效价保留各自的原始分母。分样标识及整链完整比例未报告。 [原始专利表 13、15、16、30](https://patents.google.com/patent/WO2021126657A1/en) · [批次配对与链定位](../../outputs/alkali-mac-training/optimization-v2/source-review/dostarlimab-batch1/README.md)
- B-Body 双特异性抗体的 FD-6 在标称 pH 9.0、37 °C 处理 168 小时。非还原 CE-SDS 片段由 **0.9% 升至 2.7%**，一个联合肽段脱酰胺读数由未检出升至 **21.8%**，两种结合读数为 **94±9% 和 97±3%**。按论文样品编号保留三类结果，补充方法给出 Tris–HCl 储液标称 pH，受测全序列未公开。 [B-Body 原始研究](https://doi.org/10.1016/j.jpba.2026.117716) · [配对样品与原读数](../../outputs/alkali-mac-training/optimization-v2/source-review/bbody-paired-panel/README.md)
- FDA 曲妥珠单抗面板中，四批同序列制剂在 pH 9、25 °C 处理 10 天。Ogivri 420 mg 的 IEX 酸性峰由 **26.6% 升至 88.7%**，HER2 结合保留为加应力剂后初始指数的 **93.4%**。四批共用的非还原 CE-SDS 单体下降上限为 **2%**。该面板的 IEX 是电荷表型，位点级化学变化未公布。 [FDA 原始审评印刷页 223–226](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2017/761074Orig1s000ChemR.pdf) · [批次配对](../../outputs/alkali-mac-training/optimization-v2/source-review/ogivri-fda-p9/README.md)
- 原研 Soliris 的成熟链按监管登记核对。用 Tris 滴定至 pH 9、室温处理 72 小时后，非还原 CE-SDS IgG 主峰面积由未处理的 **98.6% 降到 97.8%**，还原 CE-SDS 的轻重链合计峰面积从 **98.5% 降到 96.6%**，SEC 单体峰面积由 **98.1% 降到 97.0%**。表格保留各自的峰面积分母和论文所报标准差。论文只报告室温、按原研组汇总两个批次、缺少同温同时长的模拟处理对照和绝对整链回收率。 [原始表 2](https://www.mdpi.com/1424-8247/18/4/579) · [链登记、读数和对照](../../outputs/alkali-mac-training/optimization-v2/source-review/soliris-eculizumab-celik-2025/README.md)
- 天然乳化蛋白 HFBI 在 pH 9、4 °C 储存 5 周后检出 **7445.9 和 7331.8 Da** 的质量峰，与若干末端截短候选相符。pH 9 乳化指数从新鲜样品的 **394.7±15.4** 变为 **452.5±8.0 m²/g**，两点同属一个 Tukey 统计组。完整质量峰没有丰度或唯一断点证据，化学肽图未报告修饰占比，研究样品按条件对应。保留独立于活性和抗体研究的完整性验证参考。 [原始实验](https://doi.org/10.1016/j.procbio.2023.05.008) · [分子量和乳化读数](../../outputs/alkali-mac-training/optimization-v2/source-review/vereman-hfbi/README.md)
- 天然序列人胰高血糖素在 37 °C 储存 7 天后，pH 9 的高分子截留质谱信号高于 pH 10，pH 10 的脱酰胺特征更明显。两组细胞效价的 EC50 分别升至同 pH 新鲜对照的 1.6–3.9 倍和 1.6–4.7 倍。高分子信号保留为离子强度，修饰占比和断裂比例留空。 [原始研究](https://doi.org/10.1016/j.peptides.2013.04.005) · [条件与读数](../../outputs/alkali-mac-training/optimization-v2/source-review/caputo-glucagon/README.md)
- 面包酵母 Gdh3p 在 pH 9、37 °C 碱处理 48 小时后释放 **0.91 mol 氨/mol 酶亚基**。同研究的天然凝胶约 **80%** 条带迁移发生变化，SDS-PAGE 未检出相应的分子大小变化。释放氨与凝胶读数使用不同蛋白浓度。Asn54 为作者推定的修饰位置，局部修饰比例未直接测量。 [原始研究](https://doi.org/10.1016/j.bbrc.2005.01.057) · [对照与端点登记](../../outputs/alkali-mac-training/optimization-v2/source-review/deluna-yeast-nadp-gdh/README.md)
- 结晶牛胰蛋白酶在 pH 13、0 °C 处理 15 分钟后，三氯乙酸可沉淀氮仍为零时对照的 **99.0%**，即时水解活性降至 **0.12%**，酸性回置后的活性为 **2.45%**。原始制备的蛋白形式比例未测，沉淀氮可包含蛋白片段和聚集体。新增 22 条来源观测用于核对质量读数与功能的分别变化。 [原始研究表 II、III、VII](https://doi.org/10.1085/jgp.17.4.591) · [配对观测与归一化基准](../../outputs/alkali-mac-training/optimization-v2/source-review/kunitz-crystalline-trypsin/README.md)
- 鸡蛋清溶菌酶的同批工艺研究在 pH 8、9 两组分别测得水解比活 **4,530、5,000 U/mg 蛋白**，回收制备物的 SDS–PAGE 单体占比 **65.5%、54.9%**。样品经历 50 °C 超滤和喷雾干燥，单体占比以回收料为分母。研究未给起始样品的绝对全链回收或总活性留存，按工艺参照登记。 [原始表 1](https://wpsa.fr/images/publications/eggmeat_2003_proceeding.pdf#page=1145) · [读数及分母](../../outputs/alkali-mac-training/optimization-v2/source-review/cegielska2003-hewl-ultrafiltration/README.md)
- Leśnierowski 等的另一份鸡蛋清溶菌酶研究给出 2 小时超滤后同一制备物的单体条带占比和比活。35 °C 组从 pH 7 到 10，单体占比由 **58.1% 升至 61.5%**，比活由 **6,960 降至 4,550 U/mg**。50 °C 组两项读数分别由 **46.7% 升至 54.7%**、**5,940 降至 4,095 U/mg**。分母分别取回收物的条带密度与单位质量，两组都缺起始投料归一的绝对完整链回收及初始总活性。全部八个案例已作为未核实序列的原始端点进入实测表。 [原始表 1](https://academic.oup.com/ijfst/article/44/2/305/7864820) · [分母与逐样品记录](../../outputs/alkali-mac-training/optimization-v2/source-review/lesnierowski2009-hewl-ultrafiltration/README.md)
- 牛心葡萄糖-6-磷酸异构酶在含盐和还原剂的硼酸盐反应中，于 pH 9、37 °C 处理 72 小时后释放 **37.8 nmol 氨**，约 **30%** 的蛋白沉淀。沉淀中仍测到约 **59 kDa** 的 SDS-PAGE 条带，酶活未检出。上清液仍可检测到活性。样品所报告的 C 端与公开参考序列不一致，整瓶残活和完整链比例没有定量。 [同瓶分相读数与来源](../../outputs/alkali-mac-training/optimization-v2/source-review/cini-bovine-gpi/README.md)
- FcγRIIIa 结合蛋白 PT 在 pH 12.5 的应力试验后，ELISA 结合读数约为未处理对照的 **11.50±2.48%**，独立的可溶性试验中蛋白浓度仍为 **0.989±0.008 mg/mL**。两种分析的蛋白浓度不同，泛化学修饰率与完整受测标签链未确认。该例展示不同完整性读数和功能可保留不同程度的变化。 [原始研究](https://doi.org/10.1093/jb/mvag023) · [分端点的工况与读数](../../outputs/alkali-mac-training/optimization-v2/source-review/okuda-fcgriia-p12/README.md)

### 主链断裂位置

新增 Arii 等的 L‑Ala–L‑Gln 未修饰母体 HPLC 图读面板，包含硼酸盐体系下 pH 7–11 的 23 个点。100 °C、约 12 小时后，pH 9 与 pH 10 的未修饰母体分别约为起始浓度的 **78.7%** 和 **62.4%**。同文核实了保留二肽链的 L‑Ala–L‑Glu 脱酰胺产物和游离氨基酸。图读按原始母体浓度归一化，pH 是从较低温度外推的值。母体、各化学产物和主链总留存按各自分母解释。 [原始图 2](https://ars.els-cdn.com/content/image/1-s2.0-S0928098798000128-gr2.gif) · [原始图读和产物表](../../outputs/alkali-mac-training/optimization-v2/source-review/arii-glutamine-dipeptide/README.md)

Xu 等在 **37 °C、48 小时**的磷酸盐 pH 面板中，用质谱分开积分短肽母体和位点断裂产物。pH 5.5 到 8 时，ACTB **N111–P112** 的开环片段／母体峰面积比从 **0.007%** 升至 **0.659%**，ACTB **N252–E253** 从 **0.036%** 升至 **2.440%**。同文的纯化全长 GSS 测到天然编号 **N470–P471**，带标签受测链坐标为 **N490–P491**。pH 8 下环状与开环片段相对跨位点母体报告肽的峰面积分别为 **0.138%** 和 **0.085%**。六条原始信号已输出带坐标和原分母的端点表，全长骨架回收和功能负分仍缺直接实测。 [原始研究图 3、6](https://pubmed.ncbi.nlm.nih.gov/39793072/) · [原始峰面积、对照与标签坐标](../../outputs/alkali-mac-training/optimization-v2/source-review/xu-phosphate-chain-cleavage/README.md) · [GSS 位点端点表](../../outputs/alkali-mac-training/optimization-v2/source-review/xu-phosphate-chain-cleavage/gss_site_risk.tsv)

GSS 六条实测局部读数已加入原文质谱报告肽锚点。校验同时核对受测链 473–494 位的肽段和肽内第 18–19 位，防止同样是 Asn–Pro 的 **N203–P204** 接收 **N490–P491** 的读数。短基序重复时可用已发表报告肽及其肽内坐标确认定位，两个断键的测量资格各自保留。 [原始跨位点报告肽](../../outputs/alkali-mac-training/optimization-v2/source-review/xu-phosphate-chain-cleavage/README.md) · [带锚点的端点输入](../../outputs/alkali-mac-training/optimization-v2/source-review/xu-phosphate-chain-cleavage/gss_risk_inputs.json)

TSV 现在导出 `source_observation_id`，端点和序列位置行均可追溯到同一次原始测量。以 Gourbatsi 的一条 **1774 Da** 峰为例，**S1–D2** 和 **G19–M20** 两条候选断键共享同一编号，统计来源证据时按一次原始测量计数。 [原始研究补表 9–10](https://doi.org/10.1007/s10529-015-2014-y) · [统一实测负分表](../../outputs/alkali-mac-training/optimization-v2/risk/evidence_signed_risk_table.tsv)

查询和导出的 `site_localization_basis` 区分了 **19 条候选断点读数**和 **6 条经报告肽坐标核验的 GSS 读数**。候选保留原始片段信号、坐标和观测编号，位点负分留空，精确位点阈值只能使用满足定位要求的实测证据。复算中，同一个 1774 Da 峰支持的两个候选键均为阈值未判定。GSS 的两种报告信号仍按 N490–P491 定位，整链断裂比例未测。 [候选及实测的统一 TSV](../../outputs/alkali-mac-training/optimization-v2/risk/evidence_signed_risk_table.tsv) · [GSS 定位表](../../outputs/alkali-mac-training/optimization-v2/source-review/xu-phosphate-chain-cleavage/gss_site_risk.tsv)

新增奥曲肽的 HPLC 母体浓度时间序列。在磷酸盐缓冲液、70 °C、69 小时下，pH 8 的母体浓度为同组零时点的 **14.69%**，pH 7 为各自零时点的 **51.59%**。另一项研究中，碱处理后的司美格鲁肽和替尔泊肽母体峰分别保留 **87.00%** 和 **81.03%**，报告了各自相邻降解峰的分离度。两类实验均保留化学状态明确的母体信号及其对照，降解产物骨架与功能未定量，主链断裂和位点负分留空。 [奥曲肽原始实施例和表 5](https://patents.google.com/patent/CA2565296C/en) · [司美格鲁肽与替尔泊肽原始研究](https://doi.org/10.1186/s13065-025-01716-7) · [配对浓度和方法](../../outputs/alkali-mac-training/optimization-v2/source-review/octreotide-ph8-hplc/README.md) · [母体峰核对](../../outputs/alkali-mac-training/optimization-v2/source-review/khalil-semaglutide-tirzepatide/README.md)

菜籽蛋白分离物的混合物水解度提供了六个碱浓度点。20 °C、24 小时后，在 0.25、1.5、2、2.5、3、4 M NaOH 下按论文方法估算的水解度依次为 **0.5%、2.3%、2.9%、3.2%、4.1%、5.8%**，参照原分离物列为 0%。该读数的分母为混合物总肽键。缺少各蛋白完整链回收率、断点及原分离物是否同步孵育的信息。 [原始表 1–2](https://doi.org/10.1016/j.colsurfb.2006.02.009) · [原始数值和分母](../../outputs/alkali-mac-training/optimization-v2/source-review/larre-rapeseed-dh/README.md)

记录了 ALP I 成熟链的实测断点 **Q18–G19**。在独立的 pH 12、5 °C、10 分钟实验中，26.7 和 25.6 kDa 两条带的片段 N 端均从成熟链 Gly19 开始。该点属于这条酶的自切读数，两条带支持一个断点。表中断裂比例及位点负分留空。 [原始研究图 3–4](https://doi.org/10.1271/bbb.65.1255) · [片段及定位表](../../outputs/alkali-mac-training/optimization-v2/source-review/subtilisin-pair/cleavage_observations.tsv)

Gourbatsi 等的溶菌酶模型 20 肽在碱性配方 1、55 °C、7 天后，观察到与末端截短相符的 1774 和 1791 Da 峰。表中按来源登记候选键 **S1–D2、D2–P3、G19–M20**，并注明证据为片段质量归属。模型肽第 3 位为 Pro，天然溶菌酶对应位点为 Ile。质谱峰强保留为相对读数，整链断裂率留空。 [原始研究与补表 9–10](https://doi.org/10.1007/s10529-015-2014-y) · [片段质量与定位](../../outputs/alkali-mac-training/optimization-v2/source-review/hewl-formulation/README.md)

依据早期氨处理实验，显式声明氨处理的序列检查可将 **Asn–Pro 肽键**标为主链断裂候选。该项使用独立于实测分数的复核优先级，通用碱暴露和 NaOH 条件不继承该提示。 [Tarelli 和 Corran 原始实验](https://doi.org/10.1046/j.1399-3011.2003.00089.x)

在后发表的利妥昔单抗公开实验中，该提示定位到 213 残基轻链的 **N93–P94**。CZE-MS 的 9964.66 Da 实测片段支持该位置归属。另保留氨处理约 pH 10、4 °C、24 小时和 4 °C 未处理对照的电泳信号。图中绿色曲线的图例与图注给出冲突的温度和时间，数值仅作留档。该验证包含一个定位正例，断裂率、通用误报率和构建体总分留空。 [原始研究图 3](https://www.nature.com/articles/s41598-024-70914-5/figures/3) · [来源与序列复算](../../outputs/alkali-mac-training/optimization-v2/source-review/rituximab-cze-clip/README.md)

另一项研究在 pH 4、40 °C、138 小时后检出同一轻链断点的互补片段 **P94–C213，13,083.6 Da**。该样品、暴露和读数作为独立酸处理案例记录。两套实验的断裂证据可映射到同一键，断裂率没有可比定量。 [Hinterholzer 等原始研究](https://doi.org/10.1007/s10858-020-00356-4) · [补表 S3](https://static-content.springer.com/esm/art:10.1007%2Fs10858-020-00356-4/MediaObjects/10858_2020_356_MOESM1_ESM.pdf#page=11)

同序列合成五肽 **GQNHH** 在 37 °C 的同配方磷酸盐实验中，pH 5 只报告了全长转化物，pH 8 报告 **N3–H4** 断裂产物，占全部降解产物 **低于 5%**。原文缺少对应暴露时点和片段检测限。另一合成肽 **APM** 的 **P2–M3** 环化裂解路径速率在 pH 5 与 pH 8 分别为 **1.475 和 7.633 × 10⁻⁴ h⁻¹**。保留产物份额、路径速率和定性对照各自的原单位。 [原始论文表 2–3](https://doi.org/10.1208/ps020105) · [配对源数据](../../outputs/alkali-mac-training/optimization-v2/source-review/goolcharran-2000-model-peptides/README.md)

上述短肽的 4 个案例和 11 条端点也进入了序列查询。选中 pH 8 的来源案例可看到 **N3–H4**、开区间上限 **5%** 及降解产物分母。省略来源编号或添加论文没有报告的 24 小时暴露时长时，查询不给出该断裂读数。APM 的环化裂解、起始物消失、全长氧化速率与 SD 可分别查看。四个案例的断裂负分留空。 [短肽查询回放](../../outputs/alkali-mac-training/optimization-v2/risk/chain-cleavage-query/query_report.json)

两项质谱研究补充了不同层级的定位证据。固相磷酸化模型肽的 **168.2 Da** 峰差最符合 **P2–R3** 末端截短，候选位点的质量残差为 **0.11 Da**。同研究的血管紧张素 I 完整肽洗脱回收从 **85.3% 降至 72.4%**，原文另有 pH 与差值冲突。重组 IgG 的质谱图列出 **6 个铰链断点**，其中 **5 个**有互补片段质量。其独立五周暴露图在 pH 8 的两条曲线约为 **3.67% 和 4.47%** SEC 片段峰，质谱面板与 pH 曲线无法逐一对应。 [模型肽质量复算](../../outputs/alkali-mac-training/optimization-v2/source-review/nika-alkaline-support/README.md) · [IgG 原图和互补片段](../../outputs/alkali-mac-training/optimization-v2/source-review/gaza-bulseco-liu-igg-hinge/README.md)

完整蛋白的新增定量证据来自兔肌醛缩酶。在 pH 12.5、30 °C 下，作者按新 N 端读数估计，每个 **159 kDa 天然四聚体当量**在 24 小时出现约 **2–3 次断键**，120 小时约 **9–11 次**。表 III 的未处理读数、可核实的 Edman 端基计数和缺失单元格都已登记。端基测量没有唯一位点定位、链级占比或配对残活，因此仅作为原始断裂读数验证。 [原始研究表 III](https://doi.org/10.1016/S0021-9258(18)94448-0) · [端基读数与实验条件](../../outputs/alkali-mac-training/optimization-v2/source-review/sine-hass-aldolase/README.md)

短肽 NMR 数据补足了有定量参照的母体读数。初始 pH 10、95 °C、120 小时后，线性 **GG、GGG、AAA** 的完整母体量分别为各自零时点的 **65.42%、43.79%、82.80%**，对应单项损失 **−34.58、−56.21、−17.20 个百分点**。初始 pH 在室温设定，实验中有漂移。线性 GG 只含一个肽键，游离 Gly 支持在 G1–G2 发生断裂。母体损失还可包含环化等反应，逐键断裂比例留空。 [Sun 等原始实验](https://doi.org/10.1039/C9CP05240B) · [NMR 原读数和母体比例](../../outputs/alkali-mac-training/optimization-v2/source-review/sun-homooligomer-scission/README.md)

用相同初始 pH 下的零时点独立重复为参照，复算了这三种短肽的 **24 个母体时间点**。GGG 的 80% 母体量跨越落在 **24–36 小时**。GG 在 48 小时的实测重复比值范围为 **79.05–87.00%**，无法确认相邻点跨越 80%。AAA 的 120 小时比值范围为 **80.65–87.10%**。此处比值范围由已测重复的最大与最小比值给出，用于描述这批样品。 [时间序列 TSV](../../outputs/alkali-mac-training/optimization-v2/source-review/sun-homooligomer-scission/parent_retention_timecourse.tsv) · [可复算阈值结果](../../outputs/alkali-mac-training/optimization-v2/source-review/sun-homooligomer-scission/parent_retention_timecourse.json)

Rapi 的原始表 2 给出 L‑肌肽在磷酸盐 pH 10 暴露 **3、12、30 天**后的校准母体读数，分别为初始投料的 **99.1 ± 0.4%、63.8 ± 0.3%、63.5 ± 0.5%**，误差为三次测量的标准差。该组的温度和缓冲液浓度未报告，受处理样品也缺同质量异构体分离的验证。肌肽含 β‑丙氨酸，归档按化学实体保存数值。同表一并归档了 Ala–Gln 与阿斯巴甜的母体读数。阿斯巴甜保留的是带甲酯母体的测得含量，Asp–Phe 键的断裂比例仍未知。 [原始表 2](https://real-phd.mtak.hu/1430/1/Rapi_Sandor_ertekezes_DOI.pdf#page=64) · [试验条件与读数核对](../../outputs/alkali-mac-training/optimization-v2/source-review/rapi-carnosine-parent/README.md)

另补了苯乙酰基封端 Gly–D‑Val 的水解时间序列。37 °C、D₂O 中 1 M NaOD 时，母体半量跨越落在约 **1.08–2.01 天**。约第 7.86 天，图读母体为 **0.36 mM**，中间二肽和游离 D‑Val 分别约 **2.03 和 7.46 mM**。D‑Val 可直接来自母体断链，也可从中间二肽继续水解生成。图读浓度分别保存，强碱条件以试剂浓度和作者标称 pH 表示。 [原始论文图 1、图 4](https://doi.org/10.1021/ja9804565) · [母体和产物的原图转录](../../outputs/alkali-mac-training/optimization-v2/source-review/smith-hansen-gly-dvaline/README.md)

同一合成五肽 VANSV 在 pH 10、60 °C、20 mM CAPS、72 小时后可从 HPLC 级分定位 **N3–S4** 主链断点，原文另鉴定了保留五肽长度的 **N3** 脱酰胺产物。两项分别进入负分表的实测位置栏。原文约 10% 的分母是脱酰胺肽峰面积，主链断裂负分留空。来源匹配回放能够查得两项位置，改用硼酸盐后无法匹配。 [原始论文](https://pubmed.ncbi.nlm.nih.gov/1939272/) · [来源和分母](../../outputs/alkali-mac-training/optimization-v2/source-review/tyler-cross-asn-ser/README.md) · [短肽查询复算](../../outputs/alkali-mac-training/optimization-v2/risk/chain-cleavage-query/query_report.json)

Kouda 等对两种匿名双特异性抗体进行了同胶检测。经 1% CIP 100、70 °C、1 分钟清洗后，两份样品均未见与各自未处理对照同位置的条带。按实测可见阈值 2.5 ng 和名义上样量 50 ng，可回收同位置条带的比例上限为 **5%**。原文未公开受测序列和处理 pH，条带结果包含样品回收的影响。两条数据登记为工艺对照，整链断裂比例留空。 [原始凝胶和数据表](https://www.bioprocessintl.com/facility-design-engineering/degradation-of-biopharmaceuticals-during-cleaning-processes-comparing-two-different-analytical-methods-for-assessment-with-bispecific-antibodies) · [检测限和同胶对照](../../outputs/alkali-mac-training/optimization-v2/source-review/kouda-bite-cip/README.md)

特利加压素的公开补充材料在碱处理轨道支持 **G2–G3、K11–G12** 两处截短，并记录四种保持 12 残基骨架的化学形式。补充图注写 2 小时，原始采集标签写 1 小时。保留定性归属及冲突，暴露时长、位点断裂比例和完整主链保留率均不赋值。 [原始论文与补充材料](https://doi.org/10.1007/s00216-025-05944-7) · [六个碱处理产物的交叉核对](../../outputs/alkali-mac-training/optimization-v2/source-review/terlipressin-chawathe-2025/README.md)

C 端酰胺化的 **GDF** 在 pH 10、80 °C、24 小时后报告少量产物，支持复核 **G1–D2** 与 **D2–F3** 两个键，定位保留产物归属的限制。同一研究的 **FDG** 主要报告 Asp 异构化及末端酰胺水解。原始片段检测无校准，FDG 的未检出留为定性记录。以上处理条件和化学末端均按原实验登记。 [De Boni 等原始实验](https://doi.org/10.1002/elps.200390110) · [短肽与全 Asp 序列查询样例](../../outputs/alkali-mac-training/optimization-v2/risk/chain-cleavage-query/query_report.json)

两端游离的 **GFDG** 四肽在 pH 10、25 °C 下，图中最早清楚的母体实测点约为 **2.18 µmol/mL**，5208 小时读数约为 **1.55 µmol/mL**。终点已进入统一实测表，按带图读容差的校准浓度保存。原图的零时拟合截距单列，实测 T0、短片段回收和全部产物质量平衡均缺。该四肽只有一个 Asp，D1–D24 的断裂比例仍留空。 [原始研究](https://doi.org/10.1016/j.jpba.2012.12.012) · [出版社图 3](https://ars.els-cdn.com/content/image/1-s2.0-S073170851200684X-gr3.jpg) · [图读取值与分母](../../outputs/alkali-mac-training/optimization-v2/source-review/brueckner-gfdg-ph10/README.md)

最接近全 Asp 示例的公开实验是游离末端、α 键连接的 Asp₄。pH 8.445 的人工海水试验中，六条观测的回收文石沉淀里，游离 Asp 占酸水解后总 Asp 的 **0.68%–1.66%**。该检测覆盖沉淀中的 Asp，水相完整肽比例及长度分布未测，不能为 D1–D24 赋断裂分。另一项 pH 10 的聚 α‑Asp 核磁实验可鉴别键型，未报告起始链长、暴露时长或完整链比例。相关数据用于限定全 Asp 例子的解释。 [Asp₄ 原始研究补表 S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC11583211.1/cg4c00766_si_001.pdf#page=9) · [聚 Asp 证据表](../../outputs/alkali-mac-training/optimization-v2/source-review/polyasp-chain-evidence/README.md)

另一项游离末端 **α‑Asp₂** 实验在 25 ± 2 °C、20 小时后测得，含锐钛矿的悬液在终点 pH 约 10 时，滤液 Asp–Asp 色谱信号接近初始投料的 **100%**。含 γ‑氧化铝、终点 pH 约 9.5 的点也接近 100%。研究未给出无矿物对照或异构体分离验证，滤液信号与矿物吸附共同影响结果。该读数保留为二肽在所报基质中的旁证，D1–D24 的断裂负分继续留空。 [原始论文第 2.2 节及图 2](https://doi.org/10.3390/min11030234) · [分母与逐点观测](../../outputs/alkali-mac-training/optimization-v2/source-review/kitadai-aspasp-mineral/README.md)

复核了同一 **VYPDGA** 六肽的酸碱对照全文。pH 10、37 °C 下，三个硼酸盐浓度的平均 **Asp／isoAsp 可逆转化表观速率为 (4.6 ± 0.8) × 10⁻⁴ h⁻¹**。在同一检测方法下，pH 1.1 的 **D4–G5** 断裂四肽生成速率为 **(13.0 ± 0.4) × 10⁻⁴ h⁻¹**。碱性四肽生成速率在原表留空，原文缺少定量限。相关的六肽研究报告 Asp 后接 Ser 或 Val 时，碱性条件下可观察到水解。这些结果支持按具体序列和暴露登记端点，Asp–Asp 和 D1–D24 仍缺可移用的碱性断裂比例。 [VYPDGA 原始全文](https://s3-us-west-1.amazonaws.com/ptab-filings%2FIPR2016-00348%2F1033#page=7) · [Ser／Val 原始摘要](https://pubmed.ncbi.nlm.nih.gov/8058648/) · [逐工况速率表](../../outputs/alkali-mac-training/optimization-v2/source-review/oliyai-1993-asp-gly/kinetic_readouts.tsv)

另登记两个 Asp–Asp 键的直接酸性断裂证据。重组 IgG2 的重链局部 `DDXXDD` 在 pH 5.2 储存后出现四个候选片段终点，其中包括该模体两个 Asp–Asp 内键。原文在 25 和 45 °C 储存 1 个月后给出 **1.0% 和 4.4%** 的合计剪切估计，冻存参照为 0.7%。该估计按片段合计峰面积和近似分子量换算，逐键比例和完整受测序列未公开。酸性对照作为独立来源保存。 [原始研究](https://pubmed.ncbi.nlm.nih.gov/18201853/) · [对照、分母与定位](../../outputs/alkali-mac-training/optimization-v2/source-review/xiao-bondarenko-dd-acidic/README.md)

阿斯巴甜是一条带甲酯的 Asp–Phe 短肽。pH 10、60 °C、5 天实验的主要可见产物是 Asp–Phe 类和环状二肽，均仍含两个残基。原图也有一项小的游离 Asp 信号，与正文描述有出入。定量母体曲线来自另一温度条件，保留原比较而未赋断裂比例。 [原始图 2](https://html.rhhz.net/zghxkb/20140912.htm) · [来源、冲突和 20 条图读记录](../../outputs/alkali-mac-training/optimization-v2/source-review/aspartame-peptide-fate/README.md)

历史资料另找到环状 Asp–Asp 的 6 条滴定读数，并核对 3 条同时间的环状 Gly–Glu 对照。Asp–Asp 的氨基氮增加是开环信号。线性二肽碱处理含有同条件下接近滴定基线的对照，原文没有分别定量游离断链产物。游离末端 α-Asp–Asp 和 D1–D24 的断裂负分仍留空。 [Oda 原始开环实验](https://www.jstage.jst.go.jp/article/biochemistry1922/23/2/23_2_241/_pdf/-char/en#page=6) · [历史读数、分母及对照](../../outputs/alkali-mac-training/optimization-v2/source-review/oda-levene-dipeptide-diagnostics/README.md)

另一个 Asp–Asp 工艺对照的起始混合物含 **1.05–2.84 wt%** 的 N 端保护二肽。85 °C 保温 30 分钟后，在酸化前的碱性水相中 LC 未检出该二肽。引用的 **pH 10.86–11.70** 来自冷却后的样品。起始物可能混有 α／β 连键，来源没有定量检测限、同一水相的起始读数或断链产物质量守恒，游离 α‑Asp₂ 和 D1–D24 的断裂比例继续保留为空。 [原始专利实例 III](https://patents.google.com/patent/US4450284A/en#description) · [读数与化学形式核对](../../outputs/alkali-mac-training/optimization-v2/source-review/sathe-protected-asp-asp/README.md)

新核对的 cyanophycin 定量实验使用带 Arg／Lys 侧链支化的 α‑L‑Asp 主链。1 M NaOH 处理 24 小时，90 °C 和 110 °C 分别释放约 **29.0% 和 48.2%** 的原先结合 Asp，表观平均分子量从约 **26.7 kDa** 降至约 **7.0 和 6.4 kDa**。游离 Asp 支持该聚合物主链发生水解，GPC 还受侧链损失和检测回收影响。受测底物带支化且工况为高温强碱，游离末端 D1–D24 的完整链比例和断点未测。 [原始研究](https://doi.org/10.1166/jbmb.2011.1126) · [UHPLC 和 GPC 源数据](../../outputs/alkali-mac-training/optimization-v2/source-review/konst-cyanophycin-alkali/README.md)

电位滴定给出全 Asp 三肽至六肽的独立理化参照。25 °C、0.1 M KNO₃ 下，四条短肽的 N 端质子结合 `log Kb` 为 **8.34–8.99**。按原论文平衡常数复算，pH 10 完全去质子化比例为 **91.1–97.9%**。该比例用于解释已测短肽的电荷状态。滴定未测量碱暴露后的母体回收或断裂产物，D1–D24 的断裂率和完整性负分仍留空。 [原始电位滴定](https://doi.org/10.2306/scienceasia1513-1874.2003.29.045) · [原值与平衡复算](../../outputs/alkali-mac-training/optimization-v2/source-review/ruangpornvisuti-asp-titration/README.md)

连续六个 Asp 的双荧光标记肽在 25 °C 的 pH <2 与 >11 两档中，C 端酰胺化构建体的光学有效距离分别为 **10.9 和 11.0 Å**，端到端碰撞速率均约 **22 × 10⁶ s⁻¹**。这些值来自仍产生信号的构建体，未测母肽回收或断裂产物。另一个只有一个 Asp 的自由端四肽 RGDF 在 50 °C、实测 pH 12 下的 HPLC 母肽消失速率为 **(2.22 ± 0.14) × 10⁻⁴ h⁻¹**，保留为总体消失速率。两项资料都没有未修饰的全 Asp 肽在相同工况的断链量。 [Asp₆ 构象与碰撞](../../outputs/alkali-mac-training/optimization-v2/source-review/norouzy-asp6-optical/README.md) · [RGDF 原始表 1](../../outputs/alkali-mac-training/optimization-v2/source-review/bogdanowich-knipp-rgdf-alkali/README.md)

主链断裂按具体暴露和断键记录，重复条件的同一位置在序列计数中合并。整条蛋白链证据可定位 ALP I 的 **Q18–G19**、利妥昔单抗轻链的 **N93–P94** 和带标签 GSS 的 **N490–P491**。证据分别来自直接 N 端测序、片段质量及消化后位点报告肽。GSS 同链另一个 Asn–Pro 键 **N203–P204** 仍为未知。氨处理提示仅在其对应暴露下核对，GSS 的磷酸盐实验和 ALP I 的自切属于另外的处理机制。原始氨处理多肽摘要另报告八类未见断裂、三类部分断裂及一类明确的 NP 断裂，未逐位给出检测覆盖。整链位点误报率、召回率及逐键断裂占比仍缺数据。 [Tarelli 和 Corran 原始摘要](https://pubmed.ncbi.nlm.nih.gov/14632927/) · [整条蛋白链断裂验证分母](../../outputs/alkali-mac-training/optimization-v2/threshold-audit/scission_denominator/README.md)

新增四组已测的模型五肽断裂检出对照。pH 7.4 的 MOPS、60 °C、25 天条件下，同一 HPLC 梯度检出 `Ac-FAQAA` 的 **Q3–A4** 片段，但 `Ac-FAQPA` 的 **Q3–P4** 未检出。pH 7.0 有同样的配对。pH 6.7 的 `Ac-FAQPA` 在原文图注与正文中不一致，保持未判定。定性对照的范围最高为 pH 7.4，数值检测限及整链强碱位点的阴性分母仍未知。 [Friedrich 等原始研究](https://pubmed.ncbi.nlm.nih.gov/34677941/) · [逐工况和同梯度对照](../../outputs/alkali-mac-training/optimization-v2/source-review/friedrich-glu-gln-cleavage-controls/README.md)

## 本地交付与复现

`outputs/alkali-mac-training/optimization-v2/` 保存严格逐条验证 `rounds/heldout_predictions.csv`、聚合报告 `rounds/report.json`、分组参考包 `reference/`、来源复核 `source-review/` 和真实示例 `risk/`。

- [参考包生成脚本](../../datasets/alkaliprotein/prepare_alkali_reference_training.py) · [最多八轮优化](../../datasets/alkaliprotein/optimize_alkali_tolerance.py)
- [负分表](../../datasets/alkaliprotein/alkali_risk_score.py) · [pH 压力扫描](../../datasets/alkaliprotein/ph_tolerance_profile.py) · [实测位点覆盖复核](../../datasets/alkaliprotein/audit_alkali_risk_sites.py)

在含 NumPy 和 SciPy 的既有环境复算八轮。下列路径以仓库根目录为准。

```sh
work=outputs/alkali-mac-training
run="$work/optimization-v2"

python datasets/alkaliprotein/audit_native_buffer_metadata.py \
  "$work/views" "$run/threshold-audit/native-buffer-metadata"

python datasets/alkaliprotein/optimize_alkali_tolerance.py \
  --views "$work/views" --auxiliary "$work/ephod-training/transfer-features" \
  --embedding "M3=$work/embeddings/esm2_150m.npz" \
  --embedding "M3_35M=$work/embeddings/esm2_35m.npz" \
  --reference-directory "$run/reference" \
  --reference-embedding "$run/reference/esm2_35m.npz" \
  --max-round 8 --output "$run/replay-rounds"

python datasets/alkaliprotein/alkali_risk_score.py \
  "$run/risk/example_inputs.json" "$run/risk/replay_scores.json" \
  --tsv "$run/risk/replay_scores.tsv"

python datasets/alkaliprotein/alkali_risk_score.py \
  "$run/risk/glcdh_observed_risk_inputs.json" "$run/risk/replay_glcdh.json" \
  --tsv "$run/risk/replay_glcdh.tsv"

python datasets/alkaliprotein/alkali_risk_score.py \
  "$run/risk/evidence_risk_inputs.json" "$run/risk/replay_evidence.json" \
  --tsv "$run/risk/replay_evidence.tsv"

python datasets/alkaliprotein/alkali_risk_score.py \
  "$run/risk/sequence-evidence-query/examples.json" "$run/risk/replay_query.json" \
  --evidence-library "$run/risk/evidence_risk_inputs.json" \
  --tsv "$run/risk/replay_query.tsv"

python datasets/alkaliprotein/ph_tolerance_profile.py \
  --cases "$run/risk/ph_profile_inputs.json" --output "$run/risk/replay_profiles.json" \
  --embedding "M3_35M=$work/embeddings/esm2_35m.npz" \
  --points-tsv "$run/risk/replay_ph_points.tsv" --risk-tsv "$run/risk/replay_ph_risks.tsv"

python datasets/alkaliprotein/ph_tolerance_profile.py \
  --cases "$run/risk/measured-ph-profile/profile_inputs.json" \
  --evidence-library "$run/risk/evidence_risk_inputs.json" \
  --output "$run/risk/replay_measured_profile.json" \
  --risk-tsv "$run/risk/replay_measured_risks.tsv"

python datasets/alkaliprotein/predict_integrity_endpoints.py \
  --cases "$run/risk/measured-ph-profile/native_poly_asp_input.json" \
  --output "$run/risk/replay_native_poly_asp.json"

python datasets/alkaliprotein/audit_alkali_ph_thresholds.py \
  --views "$work/views" --rounds "$run/rounds" \
  --output "$run/threshold-audit/replay_crossings.json"

PYTHONPATH=datasets/alkaliprotein python "$run/threshold-audit/recompute_retention_error.py"
```
