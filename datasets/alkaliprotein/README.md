# 耐碱蛋白观测数据

[蛋白质评分方法与复算 · 2026-12-21](../../evaluations/retention/README.md) · 按实测差距复核已有排序，含方法与指标字典、跨库示例及 SQLite 和 DuckDB 查询库。

数据结构对应训练蓝图的 S0 阶段。每行观测对应一个原始实验读数或一条明确标注的证据。构建、暴露、复测协议和数据来源均通过键连接。

[理化计算使用说明](alkali_physchem.md)包含单点和 pH 扫描命令，可计算电荷和结构特征、定位化学与断裂候选位点，并按原始实验范围回放登记的速率。

## 给定碱暴露下的完整性评估

一次查询只评价一个构建体在一组写明的碱暴露和复测条件下的表现。输出三块，互不替代：

| 分量 | 包含什么 | 当前可用结果 |
| --- | --- | --- |
| 物理完整性 | 构象、肽链断裂、装配或聚集 | 探索性原读数；缺整链实测时总分留空 |
| 化学完整性 | 整体电荷变体，以及脱酰胺、异构化等位点变化 | 位点规则与少数原读数；位点不能冒充整链 |
| 功能保留 | 酶残活、结合、柱载量、细胞效力 | 碱后酶残活可冻结；功能不代替完整性 |

评分轴见 [评分规则](integrity_scores.py)：`physical_shape`、`physical_chain`、`physical_assembly`，`chemical_global_or_site`，`function_binding_or_activity`。同一工况下缺任何一块，应用总分留空。工况不同或量纲混用时，聚合返回 `incomparable_conditions` 或 `mixed_score_semantics`。

计算分三条：

1. **无训练计算**：[理化编排](alkali_physchem.py) 按本次暴露算电荷、位点候选和已登记动力学。标准库路径不导入 NumPy。
2. **已登记读数**：SQLite 参考目录按构建体和暴露精确匹配；参考序列命中标为 `reference_only`。
3. **冻结端点头**：只有同一端点、同一单位且有独立留出的模型进入推理；超出训练暴露范围或链身份对不上时该端点留空。

A 层才是正式拟合候选。催化最适 pH 和宿主生长 pH 属于辅助任务，不计入耐碱监督损失。前瞻盲测当前为 0 条，回顾性留出不能写成外部验证。

## 代码入口与依赖

[纯计算八阶段方案](../../prd/alkali/dry_program_protocol_2026-12-13.md) · [结果与证据边界](../../prd/alkali/dry_study_2026-12-14.md) · [生成历史基准和隔离索引](build_dry_program.py) · [生成离线研究报告](render_dry_study.py)

[聚合比较计划](../../prd/alkali/aggregation_protocol_2026-12-13.md) · [四项加权与历史模型复核](../../prd/alkali/aggregation_review_2026-12-13.md) · [本地评估库构建](build_aggregation_review.py) · [公开数据摘要](../../evaluations/2026-12-13/README.md)

见 [2026-12-13 四模块与配基复核](../../prd/alkali/alkali_evidence_review_2026-12-13.md) 和 [汇总脚本](audit_alkali_evidence.py)。协调器按有证据的不同单元计算覆盖率，只有有覆盖的模块参与最高分比较。读取 `chemical_prior` 时请核对 `attribution`。无有效证据时 `score`、`module` 均为 `null`，并列时 `module` 为 `null` 且 `max_modules` 列出并列项。单模块均分可能含占位值，零覆盖不代表稳定。

| 从哪里开始 | 负责什么 |
| --- | --- |
| [评分入口](alkali_risk_score.py) · [pH 扫描入口](ph_tolerance_profile.py) | 单点和一批 pH 工况共用端点规则，输出物理完整性、化学完整性、功能保留及证据范围。 |
| [理化编排](alkali_physchem.py) · [电荷](alkali_physchem_charge.py) · [结构](alkali_physchem_structure.py) · [动力学](alkali_physchem_kinetics.py) | 从序列和工况计算电荷与位点候选。输入坐标时可计算可及性和装配几何。有匹配来源时可回放保留率或原始信号。 |
| [机制模块](mechanisms/coordinator.py) · [文献库](mechanism_library/README.md) · [规则声明](validation/mechanisms/) | M1 脱酰胺/异构化、M2 肽键断裂、M3 β-消除/消旋、M4 交联/氧化各自给出 0–10 的蛋白分，协调层并排报告，并取最高值作为未校准的化学排序先验。规则来自文献库，不拟合实测。 |
| [端点定义](endpoint_registry.py) · [输入检查](alkali_query_inputs.py) · [评分规则](integrity_scores.py) | 核对暴露、端点、单位和分母，约束不同证据可参与的评分。 |
| [数据准备](build_training_database.py) · [EpHod 辅助任务](mac_training_ephod.md) · [端点训练](train_integrity_endpoints.py) · [冻结模型推理](predict_integrity_endpoints.py) | 重建本地证据视图，按端点冻结模型和训练队列，从已核验的视图加载。 |
| [前瞻登记审计](audit_prospective.py) · [校准](mac_training_calibration.py) · [公开理化复算](audit_alkali_physchem.py) | 核验模型锁、队列与读数时间顺序，并提供独立于模型训练的公开算例。 |

序列和已登记速率的无模型计算使用 Python 标准库。结构计算和模型工作流可在仓库根目录用 `python -m pip install -e '.[alkali]'` 安装依赖。开发和 CI 使用 `python -m pip install -e '.[dev,alkali]'`。源码中的数据准备与训练脚本从仓库根目录运行。

## 扩展报告实施

v0.6.2 公开版有 **3,522 条观测、56 个来源记录、43 个任务**。其中 683 条有序列关联，59 条直接读数关联完整受测链候选。发布版含 511 条链记录、5 个实验坐标文件及逐残基结构特征。所有公开观测均在开发集，前瞻盲测为 0。

新增的 7 条 CelA203 观测来自大麦 β-葡聚糖加工酶研究的图 3B。它们覆盖 pH 8–10.5，并保留读图区间、24 小时与讨论段 48 小时的原文冲突。受测末端和归一化分母尚未证实，记录归入候选证据，共享一条天然参考链。 [Huang 等原始研究与许可](https://www.jmb.or.kr/journal/download_pdf.php?doi=10.4014%2Fjmb.2111.11017)

28 条完整受测链的酶残活观测来自三个研究及三个家族。30%、40%、50% 同源排除下，按研究留出与按家族留出的分配完全一致。40% 三个折的 28 条测试观测均无训练侧完全匹配的 pH、温度、时间组合，9 条落在三项训练条件各自的取值区间。加入链长度和氨基酸组成后，平均区间距离由 41.93 升至 52.36 个百分点。这组数据支持新研究与新家族同时留出的回顾性比较。家族和协议的独立迁移仍需交叉覆盖。

在原报告的 80 个宿主候选中，复核了 3 株的 4 组有版本 GenBank／RefSeq 映射及对应 BioSample。公开包收录核验数量，装配和生长 pH 仍属于宿主参考证据。

扩展分析包含 3,168 个残基位置的坐标掩码和邻域特征。现有结构覆盖不足以在三个研究留出折做同样本消融。催化最适 pH 的辅助对照在两个可比折中的平均区间距离分别由 26.50 升至 49.74、由 31.35 升至 57.33 个百分点。第三折执行同源排除后没有可用辅助观测。最适 pH 继续单列任务。宿主目录复核了 80 个候选、151 条生长 pH 记录和 100 条组装映射。已关联母样的 49 条历史观测分属 6 组，达到同受测样品的定量物理、化学、功能三域要求的组数为 0。

v0.6.0 新增 ManB 的独立制备产量辅助观测。2010 年碱后残活与 2011 年构建使用不同表达接头，因此早期 12 条读数继续保留其证据等级。扩展报告配套包收录五个证据视图、5 个实验结构及其对 6 条观测的链映射，并提供 3 项工业酶研究的回顾性留一研究对照。宿主环境视图保留来源和计数；前瞻盲测实测仍待取得。

## v0.5.0 有哪些数据

v0.5.0 发布版包含 **3,514 条观测、54 个来源记录、41 个任务**。同一个蛋白可以有多条工况或端点读数。分类和计数以该版本发布包内的 `observations.csv` 和 `manifest.json` 为准。

| 数据 | 发布范围 |
| --- | --- |
| 蛋白序列 | `chains.csv` 有 **509 条链记录、508 条去重序列**。675 条观测可关联序列，2,839 条暂无发布版序列。与完整受测链对应的**直接候选有 59 条**；其余有序列的观测包含参考链、辅助端点或仍须复核的记录。 |
| 三维结构 | 部分记录含 **PDB 编号、来源链接或结构相关读数**，例如卵清蛋白 1UHG 和 Monellin SP1 的 1MOL。发布包未附统一的 PDB/mmCIF 坐标集、逐残基映射或结构特征张量。 |
| 测量标签 | 功能读数包括酶活、ELISA、SPR、BLI 和柱 DBC。物理或化学读数包括热转变、聚集、断裂和修饰。公开版有 **12 条位点／肽段子记录**。点值、区间、删失和定性观测分别存储。 |
| 评估划分 | 3,514 条均为回顾性开发数据。前瞻盲测实测标签为 0。 |

### 来源与计数口径

| 代表来源 | 收录类型与范围 |
| --- | --- |
| [工业酶专利 US20210130743A1](https://patents.google.com/patent/US20210130743A1/en) | **2,216 条**洗涤剂储存后相对冷藏对照的酶活读数。同一来源面板占比很高，许多记录缺少对应的完整受测链。 |
| [Cytiva EP3455242B1](https://patents.google.com/patent/EP3455242B1/en)、[eLife Pro-PRIME](https://doi.org/10.7554/eLife.102788) 等 | 树脂柱 DBC、SPR、BLI 和 ELISA 等分别建任务。Pro-PRIME 的 EC50 处理前后各自按 WT 归一化，冲突保留在审计中。 |
| [XynR 研究](https://doi.org/10.1038/s41598-024-57819-z)、[FDA 审评](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2017/761072Orig1s000ChemR.pdf)、[Monellin SP1 原文](https://doi.org/10.1093/protein/2.8.571) 等 | 碱后残活、同一母样的多端点观测，以及指定缓冲液内的结构辅助读数。逐条出处见 `sources.csv` 和观测表的 `source_locator`。 |
| [EpHod 原始数据](https://doi.org/10.5281/zenodo.14252615) | 上游 `pHopt_data.csv` 有 **9,855 行、9,774 个不同序列字符串**，标签为**催化最适 pH**。公开版按食品作物和常用工业生产生物范围选入 **370 条**，单列为辅助任务，已计入 3,514 条。其他 9,485 行留在源资料，复用时需核对范围、来源和跨折同源关系。平台镜像不重复计数。 |

v0.5.0 对应的本地复核快照有 **3,922 条观测**，额外资料包括再分发依据待核的抗体化学位点数据。收录和再分发依据按条保存，适用各来源的条款。

### 训练与扩库要求

- **先做序列和工况基线。** 按实际端点比较工况基线、理化特征和冻结序列表征。结构按 `construct_id` 和 `chain_id` 映射，并使用结构缺失掩码。覆盖核实后，在相同样本、相同切分下比较结构是否有增益。
- **掩蔽有两个用途。** 未测端点不参与对应损失，结构、工况及端点缺失分别标记。训练时可在工作表示层比较 5%、10%、15% 遮挡和结构模态 dropout，保留原实测标签，验证和测试使用原始输入。
- **成对差值可换向。** 同端点、同协议、同工况下，调换 A/B 只改变差值符号。序列逆序只用于顺序敏感性诊断。若另行考虑逆折叠，生成序列应登记为无标签候选，待实测后归入相应任务。
- **表示插值属于可选对照。** latent mixup 仅在训练折内对同端点、同协议、同工况的近邻做对照，主模型默认关闭。它与遮挡、配对换向都不会增加独立实测数。
- **扩库优先补实测链和协议。** 每条观测应可追到实际链、暴露步骤、复测条件、原始读数和归一化分母。优先补同一受测样品的多端点和多时间点，保存失败与未测记录。新增结构应区分实验结构和预测结构，并登记链覆盖、映射、版本和质量。先按来源、家族、亲本及同源关系划分，再做增强或辅助监督。

## 文件与字段

| 文件 | 粒度 |
| --- | --- |
| `observations.csv` | 读数、上下界、分母、证据角色、复核状态、原表位置 |
| `constructs.csv` 和 `chains.csv` | 受测构建与链记录，保留序列证据状态、链角色、已知计量和序列哈希 |
| `exposures.csv` 和 `protocol_steps.csv` | 暴露条件及原始来源明确描述的独立协议步骤 |
| `readout_protocols.csv` | 中和、恢复、测量及归一化方法 |
| `site_measurements.csv` | 与观测关联的已记录位点信息 |
| `sources.csv` | 可回查的论文、专利及其他原始来源 |
| `tasks.csv` 和 `coverage.csv` | 任务、量纲，以及按任务与证据角色统计的覆盖 |
| `splits.csv` | 开发集登记与跨端点的泄漏分组 |
| `development_folds.csv` | 对完整序列候选按研究或家族留出，关联观测从训练侧排除 |
| `manifest.json` | 快照范围、表行数和每个数据表的 SHA-256 |

空白表示上游没有提供该字段，或记录未达到相应的准入条件。点标签使用 `value`，区间使用 `lower` 与 `upper`，左删失只使用 `upper`，右删失只使用 `lower`。应保留原单位。百分数和百分点不可互换，催化最适 pH、耐碱后残余活性、树脂 DBC、SPR 和 BLI 各自成任务。未知时间和温度不做默认填补。

`direct_full_sequence_candidate` 表示直接读数已关联已核实的完整构建候选。正式训练前仍需按任务核对必要工况、复测协议、覆盖和重复来源。`reference_only` 为参考序列，`unknown` 表示完整受测序列尚无可发布证据。已公开及回顾性数据统一标记为开发数据。证据分组连接现有标注的家族、研究、亲本及相同链，属于保守防泄漏边界。仍需核对非相同同源链，当前没有前瞻盲测标签。开发折中，同任务、同量纲的训练数据只剩一个研究或为空时，标为 `scorable=false`。

对外快照只纳入已有逐行出处和复核依据的数据。原始摘录、第三方资料和专利材料各自保留其来源条款。数据卡不授予覆盖所有条目的统一许可。

带 `sequence_release_scope=process_observation_only` 的构建只附工艺观测，序列栏留空。已公开的专利储存面板数量较大，其中多条记录缺少完整受测链或分母细节，应以 `candidate_status` 和逐任务覆盖表判断可用范围。

### 扩展数据的准入

Protein L 扩展附件中的 40 条结合测量有 9 条与独立核对的 ACRO BLI 记录重合。其余 31 条为粗提液 ELISA 且缺少完整受测链，保留在原始附件待复核。Cytiva 的 DBC₁₀、Tosoh 静态吸附和 ACRO BLI 分别保留各自端点。PmAcy 的两套图读资料合并后按实验工况去重，并标出图读与正文描述的冲突。

EpHod 只使用 Zenodo 原始版本中选定的食品作物和工业生产生物，任务为催化最适 pH。原始拆分和其他平台的镜像不计入新证据。宿主生长 pH、无标签候选序列、酸处理聚集及缺少位点对应关系的特征表保留为来源资料。它们不计入耐碱直接监督。

### 受测全链证据复核

58 条 Haptoglobin 和 CH1 BLI 原始读数保留。专利报告部分构建会切除起始甲硫氨酸，逐样加工状态未披露，因此完整编码链归为 `reference_only`。3 条 XynR 读数沿用原观察 ID，通过论文明确的表达构建与 WT、T315Q 存档链重建，标为 `verified_reconstructed`。

卵清蛋白的主样 DSC 和结晶状态各自保留证据。常规人胰岛素按来源声明的标准 A/B 成熟双链重建，保留制剂与测量条件。AmyY 和索马甜保留参考链及实际测量，受测末端或异构体仍待核实。

Pro-PRIME 的 80 对 EC50 工作簿记录分别用条件内的 WT 归一化。论文方法与作者参考序列对 His 标签位置的描述有冲突，工作簿配对关系可在审计包中回查。Monellin SP1 新增两条碱性缓冲液中的辅助结构读数，碱后恢复继续单列。

## 本地重建

本目录保存构建、校验和训练脚本，以及经整理的源表。下载包的 `README.en.md` 模板在打包时与数据表相邻。下文的 `outputs/` 路径相对于仓库根目录，保存本地输入及运行产物，由 Git 忽略。已有公开快照可直接校验。构建命令需安装 DuckDB，并具备快照 `manifest.json` 声明的原始证据和相对路径。

v0.6.2 的公开快照、数据卡和复核附包见 [Hugging Face 对应提交](https://huggingface.co/datasets/kongdee/alkaliprotein/commit/2b67fc1cd52998cc3fbc16484f73f5385506d879)。

v0.6.1 的公开数据卡和补充分析见 [Hugging Face 对应提交](https://huggingface.co/datasets/kongdee/alkaliprotein/commit/2df1534a9b0f4daab131cd87694ea8e1603845b9)。

v0.6.1 本地复核快照为 3,929 条。额外纳入 LpLacLM 的 6 条碱后残活读数和两条天然参考链。受测链末端和转发布授权仍待核验，当前用于本地来源核查。使用 `--report-followup` 构建该快照。 [LpLacLM 原文](https://doi.org/10.1016/j.lwt.2024.117234)

使用 `--report-priority-update` 构建 v0.6.2。本地版含 3,936 条观测，`--public` 版只保留已复核可分发的 3,522 条。`audit_report_transfer.py` 按冻结的同源分组核对留研究折与留家族折，另检查工况和复测协议的训练覆盖。

使用 `--report-affitin-review` 构建本地 `local-v0.6.2-affitin` 快照，共 3,942 条。新增 6 条仅沿用原论文 `% active` 纵轴的 Affitin 读数，按分母尚未核实的 SPR 任务单列。pH 13 时间冲突和测量出处保存在观测及工况元数据中。 [Affitin 来源核对](affitin_2014_source_review.md)

### 3,942 条观测的本地序列复核

使用 `--review-sequences` 构建 `local-v0.6.2-sequence-review`。观测 ID、实测值、原有工况和评估准入均沿用同一快照。新增链的证据等级为 `reference_only`。`audit_sequence_coverage.py` 按观测输出序列状态、链 ID、SHA-256 和出处，并另表汇总各来源的完整链、参考链和缺序列数量。加 `--source-root .` 可核对本地输入与清单中的文件哈希。

本地序列复核后，3,942 条观测中有 3,326 条关联序列。其中 229 条有完整受测链证据，3,097 条关联参考链或片段，616 条仍无可绑定的链。缺序列项包括 480 条工艺观测、18 条蛋白 A 衍生融合构建的辅助读数以及 118 条存在样品身份、来源标记或受测链证据缺口的记录。 本地逐条核验 `outputs/alkaliprotein/sequence-coverage-3942/current/observations_sequence_evidence.csv` · 本地来源汇总 `outputs/alkaliprotein/sequence-coverage-3942/current/sequence_coverage_by_source.csv` · [剩余证据缺口](sequence_evidence_gaps.md)

Mac 开发评估从该本地快照另行冻结训练视图。118 条观测和 49 个构建体满足本轮模型准入。冻结切分、端点字典和原始观测来自同一个快照，公开发布版的计数见上文。 [Mac 训练执行记录](../../prd/alkali/mac_training_execution.md)

- 工业甘露聚糖酶以 EPO `EP3622064B1` 正式序列文件中的 SEQ ID NO 2 为成熟亲本。它与前体条目的成熟片段一致，前体条目与同一序列表中的公开编码记录翻译结果一致。逐条核对 US20210130743A1 表 2、表 3 的符号与原位残基后，2,205 条可回填成熟参考链，其中 3 条先按 WIPO 表 3 原图作了转写勘误，并逐条复核残活、HIF 和暴露工况。另 11 条在 WIPO 原图中的标记也与这一亲本不符。个别样品的实际加工末端仍待来源确认。 [欧洲专利局序列表下载](https://data.epo.org/publication-server/rest/v1.2/patents/EP3622064NWB1/document.zip) · [WIPO 表 3 原图](https://patentimages.storage.googleapis.com/09/eb/a2/97b807dfaf4f5a/WO2018206302A1.pdf#page=233)
- 94 条 Pro-PRIME 观测回连作者设计参考链。逐条对照图 1 或图 4 工作簿的样本标签，并核对参考链与作者 WT 的全部差异。表达方法与作者参考链的 His 标签位置冲突仍保留。 [Pro-PRIME 来源复核](proprime_source_reconciliation.md)
- 44 条 FDA 应力研究观测使用 `BLA 125544` 公布的重链和轻链作为标准 infliximab 参考。6 条 Affitin 观测使用作者发表的插入体核心，载体接头和真实末端仍待核实。 [FDA 公布的标准链](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2016/125544Orig1s000PharmR.pdf) · [Affitin 来源复核](affitin_2014_source_review.md)
- Lu 的 58 条位点化学读数按原始样品标识回连作者补充表的 VH 和 VL 片段，受测制剂的完整恒定区和末端仍待确认。Yan 有 4 条 mAb2 读数回连作者明确指认的 4G3Y Fab 参考，其他 70 条仍缺足够的匿名样品身份信息。 [Lu 原始研究及补充材料](https://doi.org/10.1080/19420862.2018.1548233) · [Yan 原始研究](https://doi.org/10.1080/19420862.2018.1478646) · [4G3Y](https://www.rcsb.org/structure/4G3Y)

v0.6.0 已同步至 [GitHub 发布页](https://github.com/Zerong-Sun/alkali-tolerance-score/releases/tag/alkaliprotein-v0.6.0) 和 [Hugging Face 对应提交](https://huggingface.co/datasets/kongdee/alkaliprotein/commit/2593816fe8a786adf82d6d30fd8f967046e27e0f)。

在可访问 Muscle 本地证据文件的环境中，从仓库根目录运行。旧输出目录中的工作文件依赖单独保存。

[来源待办](source_leads.csv)记录扩展报告提供的论文、数据库及镜像入口。该表登记的是来源线索，关联的实验仍须按原表和构建逐条核验。

使用 `--expansion` 纳入已复核的增量。从 `outputs/alkaliprotein/source-inputs/alkali_data_expansion_package.zip` 读取原始附件。Lu 和 Yan 沿用各自位点标注及归一化方式，保留在本地。发布版可以直接用 `verify_dataset.py` 核验，无需这些本地证据文件。

使用 `--bridge-update` 同时纳入母样／面板桥接和新的公开功能端点。桥接关系记录在观测元数据中。原文明确同一受测母样时填写 `bridge_sample_id`，仅共享实验面板时填写 `bridge_panel_id`。

使用 `--family-update` 进一步纳入新家族和完整链证据修正。

使用 `--source-update` 纳入进一步的原文复核和 Monellin SP1 辅助观测。

使用 `--report-update` 纳入扩展报告实测复核。运行 `build_report_views.py` 生成按证据拆分的视图，并用 `build_report_structures.py` 绑定实验坐标和受测链。回顾性基线由 `audit_report_baseline.py` 在已冻结的研究划分上运行。

`audit_report_auxiliary.py` 在同源排除后的研究折复核辅助 pHopt，`build_report_structure_features.py` 带坐标缺失掩码导出逐残基特征与消融覆盖，`audit_report_readiness.py` 生成宿主来源行索引和三域桥接资格审计。

将本地复核快照作为 `audit_report_readiness.py` 的第一个参数，另加 `--public-snapshot` 和对应发布快照的路径可生成对外汇总。可以重复传入 `--host-proof`，核验并汇总多批宿主装配证据。本地两批共核实 6 株宿主和 9 对装配。`host_registry_review.csv` 保留本地来源审计。

使用 `audit_coverage.py` 检查工况时间覆盖和研究与家族混杂，`audit_historical.py` 追溯已保存预测的原始留出折，`audit_homology.py` 用 Biopython 1.86 复核全链相似度与开发折。提供 `--pfam-dir` 时还会使用 PyHMMER 0.12.1 检查选定的 Pfam 结构域，并将共享结构域连接纳入开发折。审计清单记录实际使用的模型和版本，扫描范围限于清单列出的模型。

### EpHod 全量辅助数据

本地已整理 9,855 条催化最适 pH 观测，并登记 1,896,603 条来源生物最适生长 pH 预训练记录。两者各自保留官方分区和来源校验值，独立于上述耐碱观测快照。 [训练入口与复现](mac_training_ephod.md#全量辅助训练数据)

### 私有前瞻数据接入

`audit_prospective.py` 用同一 `case_id`、`condition_id`、`task_id` 和单位核对候选、预测与结果。候选表另含家族、亲本、链哈希和家族证据。测量前的 `registration.json` 保存开发快照、候选表、冻结模型和预测文件的 SHA-256，以及时间、登记、回执和同源核查出处。可用 `--model-artifact` 对照实际模型文件的字节。

实测后，将 `results.csv` 与 `results_manifest.json` 放在同一接入目录。后者用 `registration_sha256` 引用原始登记文件，用 `results_sha256` 固定结果表。模型冻结后登记的前瞻批次必须使用独立的 `results_manifest.json`。登记文件内联 `results_sha256` 的格式仅用于兼容训练前登记的旧批次。结果保留实测、失败、未测及各自的出处。定性结果写入 `qualitative_outcome`。报告按家族分别列出有效记录和定量记录。回执时间、家族证据和实测出处还需核对原始登记与实验记录。 [前瞻审计脚本](audit_prospective.py)

```bash
scripts=datasets/alkaliprotein
rebuild=outputs/alkaliprotein/rebuild

python "$scripts/build_dataset.py" --public --report-priority-update \
  --output "$rebuild/release-v0.6.2"
python "$scripts/verify_dataset.py" "$rebuild/release-v0.6.2"

python "$scripts/build_dataset.py" --review-sequences \
  --output "$rebuild/local-v0.6.2-sequence-review"
python "$scripts/verify_dataset.py" "$rebuild/local-v0.6.2-sequence-review"
```
