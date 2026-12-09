# 耐碱模型训练执行记录

2026-12-08 · MacBook Pro M2 Pro · AlkaliProtein v0.6.2 本地序列复核快照

本记录对应 `alkali_mac_training_plan_2026-12-07.html` 的 Mac 优先执行方案。下文以仓库根目录为基准列出 `outputs/` 中的本地运行产物。公开快照及本地重建条件见数据说明。 [数据说明](../../datasets/alkaliprotein/README.md) · [研究与训练蓝图](alkali_training_blueprint.html)

项目目标覆盖蛋白的物理完整性、化学完整性和功能保留。受完整性实测覆盖限制，本轮先在碱后酶残活这一功能端点上拟合并冻结候选。下文的「主端点」指本轮主要评估的功能读数。理化和结构特征在该端点的消融衡量其对残活预测的贡献，完整性风险需用对应的物理与化学实测验证。 [架构规格](alkali_model_architecture.md)

## 数据冻结与准入

使用 `local-v0.6.2-sequence-review` 的 3,942 条观测和 3,247 个构建体。观测中 3,326 条可关联序列，229 条具备完整受测链证据。按直接定量、无已知重复、受测链证据以及端点和来源核验，118 条进入开发评估，涉及 49 个构建体、49 条唯一链和 14 项研究。冻结清单 `outputs/alkali-mac-training/views/views_manifest.json` · 端点字典 `outputs/alkali-mac-training/views/endpoint_dictionary.csv` · 序列覆盖核验 `outputs/alkali-mac-training/views/sequence_coverage_summary.json`

| 端点 | 准入观测 | 独立迁移评估状态 |
| --- | ---: | --- |
| 碱后酶残活 | 62 | 40% 阈值下有 7 个留研究折、6 个留家族折、6 个留同源组折、5 个联合严格折 |
| 碱和热联合处理后酶残活 | 25 | 有 3 项研究，独立训练组不足 |
| DBC₁₀ | 27 | 单研究，支持该来源的同家族变体对照 |
| 卵清蛋白热转变 | 1 | 单研究 |
| 胰岛素纤维化滞后时间 | 1 | 单研究 |
| 胰岛素其他相关物质占比 | 2 | 单研究 |

联合严格划分连接研究、专利族、亲本谱系、家族、相同链、全链同源及已有 Pfam 模型所覆盖的共享域。主要阈值为 40% identity 和双向 80% 覆盖。测试数据来自冻结的回顾性开发折，前瞻实测盲测为 0 条。已核对构建体、观测和分组在各自定义的训练与验证集合间无交叉。冻结 split `outputs/alkali-mac-training/views/split_manifest.csv`

## Mac 试跑与序列基线

ESM-2 150M 在 MPS、batch=1 试跑成功 32/32 条，模型加载 1.15 秒，提取 1.77 秒。生产缓存 150M 和 35M 均覆盖 49/49 条，输出分别为 640 维和 480 维。最长受测链 483 aa。超过 1,022 aa 的重叠合并路径使用边界输入另行验证。现有多链构建体采用逐链编码，只有已知多链计量且所有链覆盖时才汇总。试跑记录 `outputs/alkali-mac-training/embeddings/esm2_150m_pilot.npz.json` · 特征清单 `outputs/alkali-mac-training/feature_inventory.csv`

碱后酶残活的联合严格划分覆盖 62 条观测、7 项研究、5 个独立组。表中为按研究等权的区间 MAE（百分点）。区间内预测的误差为零，点读数按绝对误差计算。

| 模型 | 联合严格留出 | 同家族新变体 |
| --- | ---: | ---: |
| M0 训练折常数 | 38.56 | 25.93 |
| M1 仅工况与复测 | 30.02 | 27.34 |
| M1 核交互 | 29.13 | 28.00 |
| M2 理化序列特征加条件 | 31.49 | 22.17 |
| M3 ESM-2 150M 加条件 | 29.82 | 21.32 |
| M3 ESM-2 35M 加条件 | 28.72 | 21.01 |

严格留出下，150M 和 35M 相对 M1 的独立组等权配对误差分别为 +1.33 和 −0.87 个百分点。五组重采样的 95% 区间分别为 [−1.37, +4.03] 和 [−2.52, +1.03]。四个同源阈值在当前严格样本中的逐条预测一致。以 M1 作为外部验证的基准，保留 35M 作为待验证的序列候选。非线性核的正则和宽度采用固定起点，M3 的预训练表征保持冻结。逐端点指标 `outputs/alkali-mac-training/baselines/development_metrics.json` · 逐条预测 `outputs/alkali-mac-training/baselines/development_predictions.csv` · 同源阈值敏感性 `outputs/alkali-mac-training/baselines/identity_sensitivity.csv`

独立小头使用按训练折唯一构建体拟合的 PCA、工况和复测小分支以及区间 Huber 损失。分组内层选学习率与轮数，外层用 5 个固定随机种子，得到 840 条预测。严格留出酶残活的研究宏平均区间 MAE 为 39.47 个百分点，5 个种子的结果在 36.15–44.94。对工况基线的分组配对误差差值为 +8.32，95% 区间 [−6.24, +22.66]。本轮结果支持继续保留简单候选。共测端点稀少，共享头及更复杂结构保留为后续假设。独立头指标 `outputs/alkali-mac-training/heads/independent_head_metrics.json`

在同一台 Mac 上用 CPU 和 MPS 分别复跑完整的联合严格留出和同家族新变体评估，均生成 840 条预测。全流程实测 CPU 为 10.42 秒，MPS 为 76.96 秒。CPU 预测文件哈希与原运行一致。两次运行各自执行分组内层选择，主端点的严格留出、五种子研究宏平均区间 MAE 分别为 39.47 和 39.92 个百分点。小头复跑继续使用 CPU。CPU 实测 `outputs/alkali-mac-training/heads/device-check-cpu/independent_head_metrics.json` · MPS 实测 `outputs/alkali-mac-training/heads/device-check-mps/independent_head_metrics.json`

## 结构和迁移对照

结构队列以 49 个真实受测构建体为任务单位，选出 25 个未覆盖构建体作为结构测速候选，已准备 24 条单链的 FASTA，另有 1 个构建体待核装配及修饰。初始目录中的 7 个构建体有完整聚合物链匹配和可用坐标，逐条记录坐标缺失。覆盖和 30 项描述符使用匹配链内的 Cα 接触和单链相对溶剂可及性。结构队列 `outputs/alkali-mac-training/structure/structure_queue.csv` · 测速任务清单 `outputs/alkali-mac-training/structure/structure_pilot_manifest.csv` · 初始坐标映射 `outputs/alkali-mac-training/structure/reference_chain_mappings.csv`

匹配结构子集有 14 条碱后酶残活观测，来自 5 项研究和 4 个独立组。严格留出中，M3、M7（加坐标覆盖）、M8（再加几何）的研究等权区间 MAE 分别为 23.26、25.68 和 40.47 个百分点。将另外 48 条回退到全数据 M3 后，三个值分别为 29.82、31.75 和 36.29。留研究诊断还发现坐标覆盖远低于训练范围时的失稳外推。现有结果支持结构支路继续停在验证阶段。覆盖与回退诊断 `outputs/alkali-mac-training/diagnostics/phase_gates.json`

补充目录确认 1RWB 的 GlcDH 双变体新增一条完整受测链结构，261 个残基逐位匹配，坐标覆盖 100%。局部描述符覆盖增加到 8 个构建体。现在同一碱后酶残活端点的匹配子集有 18 条，M3、M7、M8 的严格留出研究宏平均区间 MAE 为 24.28、26.48、31.04 个百分点。坐标覆盖尺度设下限的次要敏感性分析减小了留研究外推误差，几何特征仍未检出稳定增益。AFDB 的精确匹配为有实验坐标的 GlcDH 野生型，置信度和 PAE 已存档。补充结构与评估 `outputs/alkali-mac-training/structure-catalogue/summary.md` · [1RWB 实验信息](https://www.rcsb.org/experimental/1RWB)

本机使用 DSSP 4.6.1 在 8 个精确映射的实验构建体上加入 5 项二级结构比例。相同 18 条观测、相同严格留出的研究宏平均区间 MAE 随之升至 40.96 个百分点。同时核验了 AFDB GlcDH 坐标的序列和显式 pLDDT／PAE。局部描述符用逐位阈值筛选，8 Å 内接触再检查两个方向的 PAE 是否均不超过 10 Å。置信度掩码用于描述符质量控制。DSSP 增量对照 `outputs/alkali-mac-training/structure-qc/dssp-ablation/development_metrics.json` · AFDB 置信度敏感性 `outputs/alkali-mac-training/structure-qc/afdb-p40288/confidence_sensitivity.json` · [DSSP 说明](https://github.com/PDB-REDO/dssp/blob/trunk/doc/mkdssp.md)

在 Mac CPU 上完成两条 244 aa 工业木聚糖酶的 AF2 `model_1_ptm` 试跑。配置为单序列、无模板、一次 recycle，耗时 49.3 和 47.4 秒，峰值 RSS 约 1.62 GB。两条生成坐标的平均 pLDDT 约 28.5，达到 70 的残基均为 0。野生型对实验结构 4IXL 的 206 个可比 Cα 的全局 RMSD 为 12.53 Å。这批坐标保留在测速和置信度记录中，未进入模型的结构特征缓存。AF2 试跑原始证据 `outputs/alkali-mac-training/af2-local/pilot_results.json` · [4IXL 实验结构](https://www.rcsb.org/structure/4IXL)

同两条受测链改用公开 PF00457.26 种子比对。保留完整 244 aa 查询，20 条审核过的公开同源行在本地映射到查询坐标，提供 175 个位置的比对信息。权重、随机种子和 recycle 与单序列对照相同。野生型与 E135R 平均 pLDDT 分别为 80.06、81.11，各有 190、193 个位置达到 70。野生型在相同 206 个 Cα 的 RMSD 为 2.76 Å。比对覆盖的 175 个位置平均 pLDDT 约 88–90，其余 69 个位置约为 59。公开 MSA 对照 `outputs/alkali-mac-training/af2-public-msa/README.md` · [InterPro 比对下载](https://interpro-documentation.readthedocs.io/en/latest/browse.html)

第一批正式测速中，1 个候选由 1RWB 提供实验参考，3 个使用公开种子 MSA 完成本机推理。GH10 XynR T315S 的 360 aa 实测运行时间为 147.12 秒，均值 pLDDT 为 91.27，337 个位置达到 70。两条 GH11 正式候选各为 244 aa，运行 54.69、53.63 秒，均值 pLDDT 为 80.08、80.19。上述性能来自 Mac CPU 基于公开家族种子的一轮 recycle 实测。该批队列快照 `outputs/alkali-mac-training/structure-qc/combined-public-msa/pilot_progress.csv` · GH10 实测 `outputs/alkali-mac-training/structure-pilot-audit/gh10-msa/README.md` · 正式 GH11 实测 `outputs/alkali-mac-training/structure-pilot-audit/gh11-formal-msa/README.md`

保留 8 个实验结构，加入 4 个经 pLDDT 和 PAE 筛选的预测结构。用冻结划分在 31 条匹配观测上评分，M3、M7、M8 的研究宏平均区间 MAE 分别为 **20.92、23.51、28.47** 个百分点。全 62 条观测上的对应值为 **29.82、30.71、34.29**，其中 M7/M8 有 31 条回退到全样本 M3。M7 的坐标覆盖率变量采用先前验证的最小标准化尺度 0.05，并加入预测源标记。结构恢复扩大了可用样本，当前结构特征仍未降低回顾性误差。混合结构队列 `outputs/alkali-mac-training/structure-qc/combined-public-msa/structure_feature_sources.csv` · 同样本对照 `outputs/alkali-mac-training/structure-qc/combined-public-msa/comparison/development_metrics.json` · 全样本回退 `outputs/alkali-mac-training/diagnostics/ood/ood_retrospective.json`

补跑正式队列第 9、15 位 GH10 和第 6、19 位 GlcDH 后，混合结构缓存覆盖 16 个构建体。两个 GH10 分别用时 113.37 秒、112.16 秒，均值 pLDDT 约 91。两个 GlcDH 用时 56.35 秒、54.28 秒，均值 pLDDT 约 92。与 1GCO 的 229 个共同受支持 Cα 对照，两个 GlcDH 的 RMSD 约为 0.75 Å、0.69 Å，比较限于单链局部几何。41 条匹配观测上，M3、M7、M8 的研究宏平均区间 MAE 为 **16.44、21.36、32.64** 个百分点。GH10 补测 `outputs/alkali-mac-training/structure-pilot-audit/gh10-additional-msa/pilot_results.json` · GlcDH 局部验证 `outputs/alkali-mac-training/structure-pilot-audit/sdr-msa/core_quality.json` · 41 条匹配消融 `outputs/alkali-mac-training/structure-qc/current-expanded-cohort/comparison/development_metrics.json`

正式队列第 7 位人胰岛素的 2JV1 和 1TRZ 均核验了成熟 A/B 链与三组二硫键。两者分别提供溶液 NMR 与含锌晶体参照，公开试验给出过碱溶解和其后的制剂读数，受测试样的低聚体分布仍待直接证据。两个坐标留在拓扑参考层。装配证据核验 `outputs/alkali-mac-training/structure-pilot-audit/assembly_evidence.json` · [2JV1](https://www.rcsb.org/structure/2JV1) · [1TRZ](https://www.rcsb.org/structure/1TRZ)

第 8 位 Hen A1 卵清蛋白采用独立的未处理晶体 1OVA。原始 mmCIF 将 N 端乙酰基登记在聚合物首位，余下 385 个氨基酸与冻结受测链逐位一致。将坐标标签平移一位后，385 个 Cα 和 385 条 DSSP 记录均覆盖。相对溶剂可及性以有标准归一化系数的 383 个残基计算。碱处理后同批材料的 1UHG 仅保留为结果证据。卵清蛋白热转变只有一条合格观测，纳入 1OVA 后，主端点的四种留出评估中已有的 5,112 个逐条预测数值保持一致。更新坐标目录 `outputs/alkali-mac-training/structure-catalogue-native/structure_catalogue.json` · DSSP 覆盖 `outputs/alkali-mac-training/structure-qc/experimental-native/experimental_dssp_manifest.csv` · [1OVA](https://www.rcsb.org/structure/1OVA) · [1UHG 原始研究](https://www.jbc.org/article/S0021925820836163/fulltext)

第 4、17 位 GH6 变体与母体在 Mac CPU 上分别耗时 190.79、187.16 秒。347/464 个位置获得同源支持。两条预测与 4A05 在相同 292 个已知催化核心 Cα 坐标上的 RMSD 分别为 0.80、0.79 Å。比对覆盖区的平均 pLDDT 分别为 83.73、84.29，覆盖区外约为 38；核心与覆盖缺口之间的双向 PAE 中位数约 28 Å。将这两条预测用于催化核心对照，并保留全链装配和结构域相对位置的适用限制。GH6 核心证据 `outputs/alkali-mac-training/structure-pilot-audit/gh6-msa/core_quality.json` · [4A05 实验结构](https://www.rcsb.org/structure/4A05)

同一家族的第 12、21 位各耗时 190.34 和 188.91 秒。在两次预测共同通过质控的 291 个 Cα 上，两者与 4A05 的 RMSD 分别为 0.83 和 0.77 Å。四条 GH6 构建体共同通过质控的位点仍为 291 个。第 12、21 位在比对之外的平均 pLDDT 约为 38，两条保留为催化核心参考。GH6 补测 `outputs/alkali-mac-training/structure-pilot-audit/gh6-additional-msa/core_quality.json`

第 16 位 GH13 AmyK38 使用覆盖 285/480 个位置的公开种子 MSA，CPU 耗时 197.92 秒，平均 pLDDT 50.61。与 1UD2 的 61 个有比对支持、置信度达标且序列相同的 Cα 上，RMSD 为 1.20 Å。发表变体位点所在的局部区段在这份 MSA 中没有同源覆盖。第 16 位只作为局部结构参考，横跨区域的结构特征仍待更完整的 MSA 或直接实验坐标。GH13 核心证据 `outputs/alkali-mac-training/structure-pilot-audit/gh13-msa/rank16-only/core_quality.json` · [1UD2 实验结构](https://www.rcsb.org/structure/1UD2)

第 25 位同家族 Y169P 以相同种子方法得到 292/480 的位点覆盖，耗时 197.81 秒，平均 pLDDT 49.80。将两条预测与 1UD2 按相同 52 个受支持且通过置信度阈值的核心 Cα 比较，R168P 和 Y169P 的 RMSD 分别为 1.18 和 1.22 Å。Y169P 的变体位点 pLDDT 为 30.95。增补天然成熟酶同源链的输入已核验，现有两次核心比较来自种子输入的同协议运行。第 25 位质控 `outputs/alkali-mac-training/structure-pilot-audit/gh13-rank25-msa/core_quality.json`

S8 第 5、24 位耗时 60.73、58.76 秒，平均 pLDDT 为 54.27、54.18。两条预测在 72 个有公开 MSA 支持且均通过局部置信筛选的相同 Cα 上，与 2ST1 的 RMSD 分别为 0.93 和 0.96 Å。两条链各有 76/275 个位置达到 70，因此保留局部结构对照。全链几何消融仍使用对应的 16 个构建体和 41 条匹配的酶残活观测，另以全样本 M3 对其余 21 条回退后，研究等权区间 MAE 为 M3 29.82、M7 30.12、M8 35.83 个百分点。S8 核心证据 `outputs/alkali-mac-training/structure-pilot-audit/s8-msa/core_quality.json` · [2ST1 实验结构](https://www.rcsb.org/structure/2ST1) · 全样本回退 `outputs/alkali-mac-training/diagnostics/ood/ood_retrospective.json`

S8 第 13、18、22 位使用两条公开成熟酶链补齐种子 MSA 尾部；三条各约 60 秒。两条 ALP I 各有 44/272 个位置达到 pLDDT 70，Sendai 有 107/269 个。与 1MPT 共有的高置信核心为 27、27 和 88 个 Cα，对应 RMSD 约 0.86、0.86 和 0.63 Å。三条变体位点的 pLDDT 分别为 30.05、30.92 和 66.25，只有局部折叠对照达到质控条件。S8 补测质控 `outputs/alkali-mac-training/structure-pilot-audit/s8-remainder-msa/mature-augmented/core_quality.json` · [1MPT](https://www.rcsb.org/structure/1MPT) · [1SVN](https://www.rcsb.org/structure/1SVN)

GH13 Amy707 第 3、11、20、23 位的蛋白链与专利四个成熟 CDS 的翻译序列逐位一致。天然同源比对支持 481–482 个位置，实际每条仅有 83–115 个位置达到 pLDDT 70。独立未受碱处理的本家族野生型 1WP6 与专利参考链逐位一致。在四条预测共有的 47 个可信参考 Cα 上，RMSD 为 0.83–0.96 Å。对可信催化域位点与受支持区域外位点之间的 PAE 先取双向平均，所得中位数为 24.77–28.45 Å。四条预测留作局部结构参考。对应标签是同一专利的碱热联合残活。Amy707 质控 `outputs/alkali-mac-training/structure-pilot-audit/gh13-amy707-natural-msa/core_quality.json` · [1WP6](https://www.rcsb.org/structure/1WP6) · [专利原文](https://patents.google.com/patent/US20210189363A1/en)

25 项正式队列中，22 条已完成 Mac CPU 推理，其中 7 条可用于单链几何消融，15 条用于局部结构对照。另有 2 条获得匹配实验坐标，1 项胰岛素待试样装配实证。201–300、301–400 和 401–500 aa 的本机推理中位时间分别为 58.76、113.37 和 197.87 秒，各组分别有 9、3 和 10 条实测。总计 17 个构建体具备单链模型几何，来源为 9 个实验坐标和 8 个置信度遮罩后的 AF2 坐标。正式队列 `outputs/alkali-mac-training/structure-qc/formal-pilot/pilot_progress.csv` · 分段测速与覆盖 `outputs/alkali-mac-training/structure-qc/formal-pilot/structure_feature_status.json` · 统一特征清单 `outputs/alkali-mac-training/feature_inventory.csv`

将结构消融的序列底座换为 35M，沿用同一分组和结构覆盖尺度。在 41 条匹配主端点观测上，M3、M7、M8 的研究等权区间 MAE 为 **17.71、22.45、33.61** 个百分点。其余 21 条回退到 35M 序列与工况，完整 62 条的对应值为 **28.72、30.78、36.33**。前瞻验证采用 M1 作为基准、35M 作为序列候选。35M 同样本结构消融 `outputs/alkali-mac-training/structure-qc/formal-pilot/comparison-esm2-35m/development_metrics.json`

已用校验过的官方权重在本机 CPU 提取 EpHod 的全部 39 条合格单链，关联 87 条观测。官方示例先通过数值对照。主端点的严格留出同样本上，ESM‑2 150M、同底座 ESM‑1v（M4）、再加 pHopt 标量（M5）和 RLATtr（M6）的按研究等权区间 MAE 分别为 29.82、29.20、44.97、28.20 个百分点。M6 相对 M4 的组级配对差为 −0.88，95% 区间 [−3.06, +1.50]，30%–80% 阈值复算结论一致。[运行与权重](../../datasets/alkaliprotein/mac_training_ephod.md) · 同样本配对结果 `outputs/alkali-mac-training/ephod/matched-baselines/comparison_paired_deltas.csv`

在官方 pHopt 数据全集中，39 条酶链有 1 条精确匹配，训练分区精确匹配为 0。以双向覆盖至少 80% 为条件，37 条与训练分区至少一条链达到 30% identity。按 pHopt 单独判断的低同源子集有 2 条观测，来自同一研究。pHopt 接触审计 `outputs/alkali-mac-training/ephod/ephod_readiness.json`

已取得 Zenodo v2 的 811,100,538 字节 pHenv CSV，通过发布方 MD5 校验。本机 MMseqs2 核查了 1,708,078 条训练数据和 188,525 条验证数据，行数与存档一致。39 条酶链在 pHenv 中均无精确匹配。以双向覆盖至少 80% 为条件，训练分区达到 30%、50%、80% identity 的查询分别有 **39、14、1** 条，全部分区分别为 **39、14、6** 条。原文件校验 `outputs/alkali-mac-training/ephod/phenv_availability.json` · pHenv 审计 `outputs/alkali-mac-training/ephod/phenv-audit/phenv_contact_summary.json` · [官方存档](https://zenodo.org/records/14252615)

合并 pHopt 与 pHenv 的训练分区接触后，达到 30% identity 的查询仍为 **39/39**，因此 62 条主任务观测中没有符合这一定义的低接触子集。现有 EpHod 迁移结果的适用范围是检测到上游同源接触的开发样本。序列接触计数与耐碱实测标签的来源分别记录。两源联合审计 `outputs/alkali-mac-training/ephod/joint_contact_summary.json`

## 数据增强与计算代理数据

序列逆序用于无标签的表征对照。对 7 项研究的 23 条受测链，用同一 ESM‑2 35M 权重提取原链与逆序链表征，配对余弦相似度中位数为 **0.551**，范围为 **0.429–0.997**。在 23 条原链组成的候选集中，仅 1 条逆序表征把自己的原链排在第一位。逆序链只在临时目录提取表征，计入训练的新增标签为 0。逆序对照 `outputs/alkali-mac-training/augmentation/reverse-control/residue_order_control.json`

在同一批 62 条联合严格留出观测、5 个独立组和 5 个随机种子上，比较独立小头的三种训练设置。三组每组有 310 条留出预测，验证输入和真实标签逐条一致。

| 训练设置 | 研究等权区间 MAE（百分点） |
| --- | ---: |
| 无增强 | 40.24 |
| 10% 隐藏层 dropout | 39.47 |
| 10% dropout 加 10% 训练期表征遮挡 | 51.38 |

只用 dropout 的改善主要来自一个留出组。加遮挡后的组级配对 MAE 相对仅 dropout 增加 **9.81** 个百分点，95% 分组重采样区间为 **[−1.24, +30.29]**。这套小头的结果仍高于已锁定的简单候选。训练期遮挡与 dropout 消融 `outputs/alkali-mac-training/augmentation/head-regularization/augmentation_ablation.json`

插值使用冻结 ESM‑2 35M 和同一批 62 条留出观测。只在训练折内选同研究、同亲本、同参照且暴露和复测工况一致的样本对，共 58 个不同实测样本对、232 次跨折配对。无插值对照逐条复现原基线。插值的组级配对 MAE 差为 **−0.31** 个百分点，95% 区间 **[−0.90, +0.06]**，并与仅重加权的对照比较。插值只进入拟合目标，原数据库和留出评估仍使用真实观测。前瞻候选采用已锁定的 M1 和 35M。隐向量插值消融 `outputs/alkali-mac-training/diagnostics/augmentation/interpolation/interpolation_metrics.json`

对有独立实验结构 4IXL 的一条工业木聚糖酶，使用同一公开 MSA、权重和一次 recycle，在 Mac CPU 上比较 AF2 种子 0、1、2。全链平均 pLDDT 为 **80.06、81.18、84.63**。在三个种子共同达标且有实验坐标和 MSA 支持的 166 个 Cα 位点上，种子间 RMSD 为 **0.66–1.84 Å**。全链单残基 pLDDT 的种子间最大差为 34.75 分。本次结果描述这一条链和这套 MSA 的结构敏感性。AF2 三种子质控 `outputs/alkali-mac-training/af2-seed-sensitivity/seed_sensitivity_summary.json`

pHopt 的首轮独立用途是已完成的 M4–M6 开发对照。Rosetta 能量、突变评分和耐碱菌来源信息列为后续代理特征，准入依据是各自独立评估中的增益。当前耐碱保留率监督来自真实测量。

## 下一阶段所需证据

- 在五个联合严格折上按完整训练组枚举 2–4 组的学习曲线，补做逐行等权和研究／构建体等权两种权重的对照。62 条验证观测中，3 条存在训练侧完全相同的暴露 pH、温度和时长，23 条至少一项超出训练边际范围。学习曲线明细 `outputs/alkali-mac-training/diagnostics/learning_curve_by_fold.csv`
- 已为冻结的 35M 候选单独复跑分组学习曲线。当前 150M、35M、ESM‑1v、pHopt 标量及 RLATtr 的五个压缩数值缓存共约 0.77 MB。35M 学习曲线 `outputs/alkali-mac-training/diagnostics/locked-35m/learning_curve_by_fold.csv` · EpHod 缓存清单 `outputs/alkali-mac-training/ephod/cache/feature_inventory.csv`
- 逐折将 62 条预测连接到当折的条件与最近训练链。最近训练链的双向覆盖达到 80% 的是 31 条，其最大 identity 均低于 30%。暴露超出训练边际范围的 23 条中，22 条是区间或删失，区间宽度中位数为 6 个百分点。范围内的 36 条中有 27 条区间，宽度中位数为 4 个百分点。两组的研究构成和标签精度不同，分别报告误差。条件与序列支持分层 `outputs/alkali-mac-training/diagnostics/ood/ood_retrospective.json`
- 甘露聚糖酶专利面板 2,216 条观测中共可关联到 2,188 条唯一发表参考链。原文的核验主要是筛选命中后进行的 DNA 确认，实测成熟蛋白末端和同端点对照仍需要额外证据。面板的参照均为同时间冷藏对照。全部正式准入观测中仅有 1 个构建体与同一暴露工况组合同时覆盖多个领域端点，联合监督还缺独立配对样本。专利面板准入核查 `outputs/alkali-mac-training/diagnostics/detergent-source-readiness.json` · [原始专利](https://patents.google.com/patent/US20210130743A1/en#description)
- 原方案的 T4/A100 批量测速需要可访问的 GPU 集群和本地模板／MSA 服务。当前配置的 SSH 入口复查仍超时，现有运行时间来自 Mac CPU 对公开种子比对的实测。
- M1 和 35M 候选已在 62 条开发观测上拟合并锁定，保存后逐条重载重现分数。严格留组的 124 条预测已独立复现，并完成输入特征消融。五个回顾性独立组低于 90% 组级区间所需的最低秩。复查本地已登记结果与历史留出后，当前独立盲测仍为 0 条。高浓度 NaOH 使用场景和其他物理、化学或结合端点需要各自的有效实测。[模型卡](mac_training_model_card.md) · [前瞻接入](mac_training_external.md) · 归档批次核查 `outputs/alkali-mac-training/explain/external_scope_audit.json`

## 复现入口

从仓库根目录执行。需先准备本地快照、经校验的 Pfam 配置和报告结构包，路径见下。冻结视图记录 Biopython 1.88 与 PyHMMER 0.12.1，基线运行使用 NumPy 2.5.1，模型锁定使用 NumPy 2.5.5。下列重新计算的产物写入 `replay`，计算继续读取 `work` 中的已冻结输入。视图、缓存和结果通过文件哈希关联。 冻结视图清单 `outputs/alkali-mac-training/views/views_manifest.json`

```bash
data=outputs/alkaliprotein
work=outputs/alkali-mac-training
scripts=datasets/alkaliprotein
replay=$(mktemp -d 'outputs/alkali-mac-training-replay.XXXXXXXX')

python "$scripts/verify_dataset.py" "$data/local-v0.6.2-sequence-review"
python "$scripts/mac_training_views.py" "$data/local-v0.6.2-sequence-review" "$replay/views" \
  --pfam-dir "$data/source-inputs/pfam" --structure-bundle "$data/report-structures"

python "$scripts/mac_training_baselines.py" "$work/views" "$replay/baselines" \
  --embedding "M3=$work/embeddings/esm2_150m.npz" \
  --embedding "M3_35M=$work/embeddings/esm2_35m.npz" \
  --embedding "M7=$work/embeddings/esm2_150m.npz" \
  --embedding "M7=$work/structure/structure_quality.npz" \
  --embedding "M8=$work/embeddings/esm2_150m.npz" \
  --embedding "M8=$work/structure/structure_quality.npz" \
  --embedding "M8=$work/structure/structure_geometry.npz"

python "$scripts/mac_training_lock.py" freeze "$work/views" "$replay/baselines" \
  "$work/embeddings/esm2_35m.npz" "$replay/model-lock"
```

在独立目录复算后，训练视图清单、M1 和 35M 候选模型、模型锁清单均与原文件逐字节一致。基线复算的 6,336 条预测与原记录逐条对应，最大数值差为 0.000033 个百分点。

ESM 的已验证环境为 arm64 Python 3.13.5。在缺少本地固定模型文件时可加 `--download`。下列命令使用各阶段所需环境依次复算特征和诊断。EpHod 的官方权重、输入和接触审计另有独立入口。 [ESM 依赖版本](../../datasets/alkaliprotein/requirements-mac-training-embeddings.txt) · [EpHod 复现入口](../../datasets/alkaliprotein/mac_training_ephod.md)

```bash
python "$scripts/mac_training_embeddings.py" --views "$work/views" \
  --output "$replay/embeddings/esm2_150m_pilot.npz" --device mps --pilot-size 32 \
  --max-batch-size 1
python "$scripts/mac_training_embeddings.py" --views "$work/views" \
  --output "$replay/embeddings/esm2_150m.npz" --device mps
python "$scripts/mac_training_embeddings.py" --views "$work/views" \
  --output "$replay/embeddings/esm2_35m.npz" --model 35m --device mps

python "$scripts/mac_training_structure.py" --output "$replay/structure" \
  --supplemental-mmcif "$work/structure/mmcif"
python "$scripts/mac_training_diagnostics.py" --output "$replay/diagnostics"
python "$scripts/mac_training_ood.py" --output "$replay/diagnostics/ood" \
  --structure-benchmark "$work/structure-catalogue/comparison" \
  --structure-benchmark "$work/structure-qc/dssp-ablation" \
  --structure-benchmark "$work/structure-qc/mixed-cohort/gh11-comparison" \
  --structure-benchmark "$work/structure-qc/combined-public-msa/comparison" \
  --structure-benchmark "$work/structure-qc/current-expanded-cohort/comparison" \
  --structure-benchmark "$work/structure-qc/formal-pilot/comparison" \
  --structure-benchmark "$work/structure-qc/formal-pilot/comparison-esm2-35m"
python "$scripts/mac_training_heads.py" "$work/views" "$work/baselines" \
  "$work/embeddings/esm2_150m.npz" "$replay/heads" \
  --protocol joint_strict --protocol same_family_new_variant
python "$scripts/mac_training_heads.py" "$work/views" "$work/baselines" \
  "$work/embeddings/esm2_150m.npz" "$replay/heads/device-check-mps" \
  --protocol joint_strict --protocol same_family_new_variant --device mps
python "$scripts/mac_training_predicted_cache.py" \
  --replay "$work/structure-qc/formal-pilot/structure_replay.json" \
  --output "$replay/structure-qc/formal-pilot"
```

训练期正则化和插值继续读取已冻结输入。运行逆序对照前，将 `checkpoint_35m` 设为已校验的本地 35M 权重目录。

```bash
python "$scripts/mac_training_reverse_control.py" "$work/views" \
  "$work/embeddings/esm2_35m.npz" "$checkpoint_35m" "$replay/augmentation/reverse-control"
python "$scripts/mac_training_heads.py" "$work/views" "$work/baselines" \
  "$work/embeddings/esm2_150m.npz" "$replay/augmentation/head-regularization" \
  --augmentation-ablation
python "$scripts/mac_training_interpolation.py" "$work" "$replay/augmentation/interpolation"
```

AF2 多种子用专用环境及已核验的种子 0 资产。新工作目录通过符号链接读取冻结视图、权重、实验坐标和原始 MSA。补跑任务各占一个独立输出目录。

```bash
af2_work="$replay/af2-check"
mkdir -p "$af2_work"
for input in views af2-local structure af2-public-msa; do
  ln -s "$PWD/$work/$input" "$af2_work/$input"
done
af2_python="$work/af2-local/.venv/bin/python"
"$af2_python" "$scripts/mac_training_af2_pilot.py" "$af2_work" --sensitivity-seed 1
"$af2_python" "$scripts/mac_training_af2_pilot.py" "$af2_work" --sensitivity-seed 2
"$af2_python" "$scripts/mac_training_af2_seed_qc.py" "$af2_work"
```

`mac_training_feature_inventory.py` 在指定资产目录汇总已核验的缓存路径和哈希，统一清单与该批次运行产物一起保存。 [特征清单脚本](../../datasets/alkaliprotein/mac_training_feature_inventory.py)
