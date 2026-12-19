# 第三步核查与第四步验收准备

2026 年 12 月 15 日 · [四页报告](../../outputs/alkaliprotein/ligand-stage34-2026-12-15/commercial_review.pdf) · [复算结果](../../outputs/alkaliprotein/ligand-stage34-2026-12-15/stage3/public_comparison.json) · [分支决策记录](../../outputs/alkaliprotein/ligand-stage34-2026-12-15/stage3/decisions.csv)

**先核对 Protein A 的带料表现。** 第三步中，公开资料的商业树脂比较、成本边界、双臂数据校验和成本核算程序已完成。项目的材料比较、完整寿命和每克合格产物成本仍待实测。第四步已建立预登记、独立确认的统计方法和单次审阅归档。未启动实体实验，未批准产品更换。

本次检查覆盖工作区可识别的 12 个本地数据库和项目记录表。未找到能配对的项目柱记录、进料批次和逐轮费用。旧版 36 行观测模板和 6 行成本模板均为空白。历史结构、预测、专利和厂商数据都未写入项目实测表。结论限于本次可访问的记录。

## 一、第三步的判断

### Protein A 有绝对容量优势，尚无项目合格结论

参照为 MabSelect SuRe LX，比较品为 MabSelect PrismA。两者只是用于公开复算的成品对照。项目现用品、目标 IgG 的物种与亚型、进料批次均需确认。差值均取比较品减参照。DBC10 是穿透率达 10% 时的动态结合容量，单位按原公式与量纲归一到 mg/mL 树脂。

| 进料循环 | SuRe LX | PrismA | 绝对差 | 相对首轮的保留率差 |
|---|---:|---:|---:|---:|
| 1 | 50.3 | 68.2 | +17.9 | 0 |
| 51 | 46.1 | 65.0 | +18.9 | +3.66 个百分点 |
| 100 | 40.8 | 62.3 | +21.5 | +10.24 个百分点 |

1. [循环研究的方法](https://cdn.cytivalifesciences.com/api/public/content/digi-26523-pdf#page=3)和[表 2、3](https://cdn.cytivalifesciences.com/api/public/content/digi-26523-pdf#page=4)分开核对。4 分钟用于生产装载，未见单独写明人 IgG 常规法复测停留时间。旧表 rt_min 在这 6 行只保留为 load_rt_min，新的 assay_rt_min 留空。空载组复测为 6 分钟。空载 300 轮和带料 100 轮没有直接相减。
2. 末轮差 21.5 = 首轮差 17.9 + 使用期间少损失 3.6。后者来自 9.5 与 5.9 的差。首轮已占 83.3%，末轮差不能全归因于耐碱性。
3. 常规法保留率分别为 81.11% 与 91.35%。按四个读数分别在 ±0.05 内变动，最低差为 100 × (62.25/68.25 − 40.85/50.25)，最高差取反向边界，为 9.915 至 10.556 个百分点。不同的在线 PCC 读数为 83% 与 91%，差 8 个百分点。取整范围和不同方法均不代表重复实验的置信区间。+10 个百分点尚属讨论值。
4. 厂商表 3 的文本层在 5 个轮次下只有 4 个浓度、杂质等值，原站直连下载返回拦截页。本次仅据可核对的表格文本登记范围。LX 与 PrismA 的 HCP 分别为 308–646、304–471 ppm，聚集物为 1.5–2.0%、1.7–2.3%，配基脱落为 1–12、3–5 ppm。未指定缺失轮次，也未推算末轮收率。
5. [另一组单次捕获的表 1](https://cdn.cytivalifesciences.com/api/public/content/digi-26884-pdf#page=2)给出上样 43 和 63 g/L 树脂，收率 100% 和 97%。每升回收 43.00 和 61.11 g。PrismA 的 HCP 为 1107 对 1230 ppm，聚集物 0.8% 对 0.4%，脱落 19 对 9 ppm。仅当床体积相等、两者都合格且比较这一次运行时，总成本比达到 61.11/43 ≈ 1.421 时每克成本持平。实际报价、合格率和寿命未知。该独立研究的两者上样量不同，不能直接进入等上样项目核算。

### Protein L 要同时核对目标轻链、捕获收率和全流程收率

| 证据 | 可复算结论 | 外推限制 |
|---|---|---|
| [厂商图 4–6](https://cdn.cytivalifesciences.com/api/public/content/78R6xTZSIUGB4Q5N-TlxQA-pdf#page=3) | 相同 mAb、6 分钟的 Capto L 与 MabSelect VL 初始容量分别为 35、72 mg/mL。另一加速试验等效 80 轮为 60%、100% | 加速与真实进料分开，不能将两组相乘得到实际末轮绝对容量 |
| [Capto L 复用图 15](https://cdn.cytivalifesciences.com/api/public/content/digi-24266-pdf#page=11)及[数据页图 8](https://cdn.cytivalifesciences.com/api/public/content/digi-16102-pdf#page=5) | 含 Fab 进料，80 轮仍保留超过 90%。第 89 轮另加清洗 | 两处为同一组证据。与 0.1 M 加速挑战不同，无法作百轮单一清洗结论 |
| [单次验证表 1](https://eu-assets.contentstack.com/v3/assets/blt0a48a1f3edca9eb0/blt33def08419712c7a/658c30881a5f23040a14dd21/BPI_A_121007AR24_O_182751a.pdf#page=2)及[复述表 3](https://cdn.cytivalifesciences.com/api/public/content/digi-18248-original#page=9) | Capto L 上样 15 g/L，捕获收率 97.3%，回收约 14.595 g/L，HCP 13 ppm，脱落 <5.7 ng/mL | 只作单次捕获资料。不能填入 80 轮，也不将 ng/mL 当作 ppm |
| [独立消毒研究](https://doi.org/10.1016/j.jchromb.2025.124810) | 既有资料登记 VL 在该研究中 80 轮后性能下降 | 无成对同料液末轮绝对容量。留作外部警示 |

[Dong 等表 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC11973047/)比较两条不同工艺。双抗 A 在上样 30 g/L 时，VL 与 LX 的单步收率分别为 67.1% 和 86.7%，SEC 单体 92.0% 和 79.8%，总收率 50.5% 和 49.6%。双抗 B 上样 40 g/L，单步收率 60.1% 和 89.1%，单体 95.2% 和 88.2%，总收率 49.2% 和 48.3%。两条工艺的后续柱数不同。VL 的单步损失较高，但两案例整条工艺总收率均高 0.9 个百分点。该比较不能代替 VL 与 Capto L 的复用比较。项目中仍需先核对轻链亚型、Fab 或整抗、实际进料与质量验收口径。

### Protein G 只作适配性筛查

[POROS G 说明书第 3、8 页](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0015878_2162604_POROS_MabCapture_Select_Resn_UG.pdf#page=3)给人 IgG DBC10 至少 12 mg/mL，名义停留约 1 分钟。碱洗选项条款限定 A Select。[NMab ProtG 规格](https://en.nanomicro.com/products/chromatography-resins/affinity-resins/mab-protg)为 5 分钟下 55–65 mg/mL，同一条规格中未注明突破点。下界、区间、静态容量和不同片段不能直接排序。

[Protein Ark 技术表](https://www.serva.de/www_root/documents/Protein%20Ark%20Protein%20G%20Resin%20-%20Technical%20Datasheet.pdf#page=2)新增 20 mg/mL 的未分类容量及定性碱兼容性，未给复用后保留率。[Agilent 技术表](https://www.agilent.com/cs/library/datasheets/public/5991-6040EN.pdf#page=3)的 >9 mg/mL 属分析型整体柱，复合清洗只限相应条款。[应用说明第 8–9 页](https://www.agilent.com/cs/library/applications/5991-6094EN.pdf#page=9)的信号恢复和 1,000 次无中途 CIP 进样须分开。两者均不能作为主对照的清洗批准。项目需确认物种、整抗或片段及亚型、各自的清洗文件和同口径 DBC10。

### CH1 保持独立

前一阶段合成 TPR 的计算读数及历史资料仍保留原库。商业 CH1 捕获介质、历史编码材料和实际受测样品的等同性尚未证实。本次只建立参照、比较品和空白的身份核验表。缺少确证材料、分析物批次、原始功能记录，未进入商业柱算法。

## 二、项目比较和第四步验收

1. **先核可行性。** 每个商业对照的一个独立区组包括两种材料、空载和进料两臂，共 4 根柱。每柱记录基线、中期、末期，合计 12 条主读数。先核对 Protein A 的一个区组。检查检测范围、原始数据、质量标准、样量和柱间可比性。只有条件与计划一致时才并入试点。
2. **试点估计波动。** 建议每对先设 3 个独立区组，共 12 根柱、36 条观测。三对共预留 108 行，空白行绝不计为结果。可用同批材料的不同独立柱估计柱间波动，不能据此推断跨批波动。技术重复先在同柱同检查点内按预先规定的规则汇总，保留原始索引。同一柱的时点不作独立样本。
3. **锁定后独立确认。** 只认登记的单一主要对照及主要终点，其他比较作探索。确认批不能与试点或其他确认区组复用同产品树脂批号或进料批号。每组保留盲码、审阅依据和失败原因。数据由解盲后的材料名匹配，盲码与实际独立性、审批真伪和预登记时间仍需人工复核。
4. **判读。** 对各区组的进料臂，按两产品各自基线计算保留率，主要终点取末轮保留率差。另算基线容量比和末轮绝对差。预设配对差近似正态、区组独立，用双侧 95% 配对 t 区间。讨论用下限依次为 +10 个百分点、90%、0 mg/mL，尚未获批，草案均留空。三项下限都需达标。任一零方差不自动通过。核对两产品中期和末期的绝对容量、回收率、纯度、非目标比例、压降、脱落和 HCP。缺项则暂缓。确认批若提供台账，任何不合格轮也需复核。没提供费用台账时只得统计判断，不能得出成本结论。
5. **两臂变化。** 对同一产品，先算进料臂的末期减基线，再减去空载臂的末期减基线。再取两产品之差。保留率对比也使用各自基线。结果描述进料相关的额外变化，不能单独解释成污染或清洗机制。跨产品清洗工艺不一致时标作材料与工艺组合。
6. **合格产出成本。** 每个进料柱逐轮列账，树脂一次性费用只记在首轮，清洗和停机费用逐轮记录。计入失败轮支出，仅合格轮计入回收克数。零合格克数时单位成本为空。相同货币、阈值、周期、上样口径和区组内比较。短期台账只支持观察期成本。若提前停柱，登记为失败并保留已有数据，不得以假想零费用或零载量补齐后续循环。

### 样本量敏感性

计算以主要终点为限，假设真实改善比验收阈值再高 5 个百分点，目标半宽为 5 个百分点。若讨论门槛为 +10，则本示例的真实均值假设是 +15。用非中心 t 分布计算双侧 95% 区间下限越过阈值的概率，目标至少 80%。精度按代入假设标准差的半宽计算，真实区间宽度随样本变化。

| 假设配对标准差（百分点） | 精度所需区组 | 主终点功效所需区组 | 两者取大 | 对应主终点功效 |
|---:|---:|---:|---:|---:|
| 3 | 4 | 6 | 6 | 89.9% |
| 5 | 7 | 10 | 10 | 80.3% |
| 8 | 13 | 23 | 23 | 81.7% |
| 10 | 18 | 34 | 34 | 80.8% |

这些数字用于预算，不含试点，也未把多项联合达标、脱落和批间误差算进功效。应根据试点分布和预设的实际改善重新核算。小样本区间对离群值敏感，保留所有逐组差。

## 三、复算、入库和文件说明

代码需要 Python 3.11、DuckDB、SciPy 和 pytest。本次运行使用 Python 3.11、DuckDB 1.5.5、SciPy 1.13.1。下列命令从仓库根或完整压缩包解压根运行。构建和归档都要求新路径。

```sh
python datasets/alkaliprotein/ligand_stage34.py --out ./new-review
python -m pytest -Werror tests/test_ligand_stage*.py
```

- stage3/source_registry.csv 有 27 条原记录的规范化副本，stage3/supplement.csv 有 17 行补充记录，stage3/single_capture.csv 有 7 行独立于复用计算的捕获工艺记录。51 行不能视作 51 项研究或 51 次独立重复。原记录及源链接可追溯。缺项与下界单独保存。
- stage4/observations_blank.csv 中每行需唯一原始行索引、柱号、批次、分析物、格式亚型轻链、床体积与高度、检测浓度与工况。DBC10 可直接填，或用检测浓度乘穿透体积与系统空隙体积之差，再除以床体积。每个非基线检查点需要清洗协议、批准依据、清洗剂和条件。同一产品两臂条件一致。仅非基线进料行填进料批次、浓度、载入及回收克数、纯度。
- stage4/costs_blank.csv 预留 18 个进料柱位置。每柱按 1 到计划末轮逐轮展开，填入同币种费用和质量阈值。other_qc_pass 用 0 或 1。台账在中期和末期与观测表核对，保留未舍入量。费用表要求逐轮容量，只有检查点数据时不能补出成本。两产品同轮上样量不同不进入这套等上样比较。
- stage4/registry_blank.csv 预留 9 个试点区组。每次验收只取一个家族。phase 填 pilot 或 confirmation。record_status 填 complete 或 failed，失败需 failure_reason。登记遗漏的区组、失败或未完成区组不作正式通过。需另存真实盲码映射与原始记录。
- stage4/ 下的三个规格 JSON 默认为 draft。提交确认分析前核对版本、实际审批、预先冻结的工况、阈值、主要终点、批次数及审阅引用。expected_scope 与程序判定的 same_cip 或 material_plus_process 一致。按原配对顺序填两套协议。审批时点由外部记录证明。CH1_identity_hold.csv 不进入该算法。

以下为获得真实记录后的命令示意。所有输入均为另存的单家族填报文件，原始空表会触发校验失败。无台账时可省略 --costs。第四步需要同时提供登记表与规格。新项目库将保留公开快照、实际规格、原始字段、输入文件 SHA-256 和审阅结果。失败批不从分母静默删除。遇到结构错误时保留原文件并在纠错后重新审阅。

```sh
python datasets/alkaliprotein/ligand_stage4.py observations.csv --costs costs.csv --output paired.json
python datasets/alkaliprotein/ligand_stage4.py observations.csv --costs costs.csv --registry registry.csv --spec spec.json --output reviewed.json
python datasets/alkaliprotein/ligand_stage4_archive.py ./new-review observations.csv registry.csv spec.json ./run.duckdb --costs costs.csv --review-ref REVIEW_ID
```

核验包含 191 项第三、四步测试，覆盖公开数字、配对条件、失败记录、质量缺项、区间、独立批号、成本、文件保护与归档回读。测试数据为软件用虚构值，全部与项目库隔离。项目数据库使用本地新增快照，未覆盖原版本。统计条件满足后仍需人工判断。
