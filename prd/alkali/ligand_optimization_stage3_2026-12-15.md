# 第三步 · Protein A、G、L 成品树脂的柱性能比较

2026-12-15 · 公开资料复算和项目记录准备

**优先复核 Protein A 的实际进料表现。** 现有三组对照中，只有 A 在同一份研究中给出了反复装载后的成对绝对容量。L 有同口径初始容量和独立加速挑战，实际进料的末轮差值待测。G 的两个产品缺可直接比较的工况。下表的先后顺序用于计算差值，项目当前使用的牌号和批号尚未确定。

| 对象 | 参照 → 比较品 | 当前可下的判断 | 进入项目比较前尚缺 |
|---|---|---|---|
| A | MabSelect SuRe LX → MabSelect PrismA | 第 100 轮常规法 DBC₁₀ 差 +21.5 mg/mL，其中 +17.9 在第 1 轮已存在 | 目标抗体与进料批次、回收和杂质标准、实际成本 |
| G | POROS MabCapture G Select → NMab ProtG | 可核对产品适用性，暂不排序 | 同分子、同停留时间的 DBC₁₀ 和各产品清洗书面依据 |
| L | Capto L → MabSelect VL | 同一厂商比较中，6 min 的 mAb 初始 DBC₁₀ 差 +37 mg/mL。另一次加速试验的相对容量差 +40 个百分点 | 同一目标轻链和分子格式下，有进料的成对末轮绝对容量、纯度与回收 |

本轮有 [27 条公开资料记录](ligand_stage3_sources_2026-12-15.csv)，项目实测记录为 0。数据表中的 `study` 区分读数系列，同一文献的系列之间可能共享样品。**没有独立柱重复就不计算置信区间。** 公开数据用于选参照，项目门槛和成本保留为空。[机器可读复算结果](../../outputs/alkaliprotein/ligand-2026-12-15/stage3/public_comparison.json) · [第一步的产品说明与登记](ligand_optimization_stage1_2026-12-14.md)

## A · 把初始差距和使用期间的变化分开

厂商应用研究 KA1061120418AN 使用含单抗的细胞培养上清重复装载，装载停留时间为 4 min，清洗为 0.5 M NaOH、每轮接触 15 min。两款产品的常规 NaOH 推荐范围分别为 0.1–0.5 M 和 0.5–1.0 M，研究条件处于两者交集。[产品对照表 1](https://cdn.cytivalifesciences.com/api/public/content/digi-28317-pdf#page=2) · [研究方法与在线读数，PDF 第 3 页](https://cdn.cytivalifesciences.com/api/public/content/digi-26523-pdf#page=3)

下表采用常规前沿分析法。复测分析物为人 IgG，单位 mg/mL 树脂按方法页的浓度与体积公式确定，原表表头未列单位。保留率以同材料的第 1 轮为分母。原文没有第 0 轮读数。[原始表 2、3，PDF 第 4 页](https://cdn.cytivalifesciences.com/api/public/content/digi-26523-pdf#page=4)

| 循环 | SuRe LX DBC₁₀ | PrismA DBC₁₀ | 容量差 | SuRe LX 保留率 | PrismA 保留率 |
|---|---:|---:|---:|---:|---:|
| 1 | 50.3 | 68.2 | +17.9 | 100% | 100% |
| 51 | 46.1 | 65.0 | +18.9 | 91.65% | 95.31% |
| 100 | 40.8 | 62.3 | +21.5 | 81.11% | 91.35% |

从第 1 轮到第 100 轮，SuRe LX 下降 9.5 mg/mL，PrismA 下降 5.9 mg/mL，后者少降 **3.6 mg/mL**。两项保留率之差由原始值复算为 **10.24 个百分点**。同一研究的在线周期逆流层析（PCC）读数以单抗穿透为依据，分别为 83% 与 91%，差 8 个百分点。两种测法分列。

容量还需结合产品质量判断。表 3 末次报告的质量读数在第 90 轮，SuRe LX 和 PrismA 的聚集物依次为 1.7% 与 2.1%，宿主细胞蛋白为 369 与 460 ppm，配基脱落为 1 与 3 ppm。单次差异不代表持续趋势。第 100 轮缺成对回收率和质量结果，不能据容量认定合格产出增加。文中也未确认进料批号始终相同。

空载组的 0.5 M 挑战在第 300 轮报告 SuRe LX 约余 50%，PrismA 超过 95%。该组采用 10 cm 床高、6 min 复测，有进料组床高 5 cm、装载 4 min。两组的终点和测量条件不同，无法通过相减单独估算污染损失。[空载试验正文与图 2](https://cdn.cytivalifesciences.com/api/public/content/digi-26523-pdf#page=4)

## G · 先核实清洗支持及容量端点

- **POROS MabCapture G Select** 的人 IgG DBC₁₀ 至少为 12 mg/mL，名义停留 1 min 由柱长和线速度推算。共用说明书中的 0.1 M NaOH 条款仅适用于 A Select。[Thermo Fisher MAN0015878 第 3、8 页](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0015878_2162604_POROS_MabCapture_Select_Resn_UG.pdf#page=3)
- **NMab ProtG** 的产品详情写明人 IgG、5 min、55–65 mg/mL，CIP 列出 6 M 盐酸胍。详情页未标穿透比例。厂商分类页将同一范围列为 DBC₁₀，未列停留时间。即使接受两页对应，同 POROS 比较也会混入停留时间和下界的影响。[产品规格](https://en.nanomicro.com/products/chromatography-resins/affinity-resins/mab-protg) · [厂商分类表 NMab ProtG 条目](https://en.nanomicro.com/products/chromatography-resins/affinity-resins)
- **Zetarose Protein G Elevate** 单列为有碱洗资料的备选。emp BIOTECH 目录中 TM-1426、ZS-1426 的人 IgG 静态容量下界为 18 mg/mL。0.1 M NaOH、15 min、40 轮对应的结合效率损失原文为“5/10%”，分母、测量定义和数值含义均需澄清。保留原文，未换算成 DBC₁₀ 或保留率。[厂家目录 PDF 第 4 页，印刷第 6 页](https://www.empbiotech.com/out/media/emp_catalog_BiomoleculePurification_12-2024.pdf#page=4)

若项目必须碱洗，优先向供应商核实成品对应的有效文件、实测动态容量、进料和循环记录。两款主对照均缺确认的 NaOH 兼容条件，模板中的 G 行仅用于登记。完整 IgG 和抗体片段的结果分开。

## L · 区分初始容量、加速接触和有进料复用

| 公开证据 | 能支持的比较 | 限制 |
|---|---|---|
| [HiScreen 29704871 第 4 页](https://d3.cytivalifesciences.com/prod/IFU/29704871.pdf#page=4) · [同版副本](https://www.gugent.com.hk/uploads/file/20240409/1712672045689238.pdf#page=4) | 同一 IgGκ1 的 DBC₁₀ 曲线中，VL 高于 Capto L | 仅取方向。另列的 Capto L 人 Fab 规格与 VL 的 IgGκ1 规格不能配对 |
| [Cytiva 第 3 页图 4A 正文](https://cdn.cytivalifesciences.com/api/public/content/78R6xTZSIUGB4Q5N-TlxQA-pdf#page=3) | mAb，6 min，Capto L 与 VL 初始 DBC₁₀ 依次为 35 和 72 g/L，数值等同 mg/mL | 正文没有将该 mAb 的批次与加速试验对应 |
| [同页图 5、6 正文](https://cdn.cytivalifesciences.com/api/public/content/78R6xTZSIUGB4Q5N-TlxQA-pdf#page=3) | 以曲妥珠单抗复测，0.1 M NaOH 每段 4 h，按接触时长折为 80 个 15 min 等效周期后相对 DBC 为 60% 与 100%。另有 VL 单品缓冲液循环至 100 轮，正文称相对容量未变 | 加速挑战超过 Capto L 常规 15 mM 清洗条件。不能把两图当作真实进料寿命，也不能用图 4 的容量乘图 5 的百分数 |
| [Qu 等，2025 年独立研究](https://doi.org/10.1016/j.jchromb.2025.124810) | 研究在 0.1 M NaOH 消毒 80 轮后发现 VL 性能下降，变化涉及载量和产品质量 | 涉及抗体和试验方式差异。研究结论不构成与 Capto L 的同批比较 |

比较时保留轻链亚型、完整抗体或片段、非目标结合与聚集物读数。两款各用自身经确认的工艺时，结论限于产品与工艺组合。[Capto L 第 26 页](https://cdn.cytivalifesciences.com/api/public/content/digi-16143-original#page=26) · [MabSelect VL 第 30 页](https://cdn.cytivalifesciences.com/api/public/content/KHFKhYCBRIGK7XZ-TzOGxw-pdf?v=10b7f23e#page=30)

## 项目记录与成本复算

1. [柱读数模板](../../outputs/alkaliprotein/ligand-2026-12-15/stage3/observation_template.csv) 提供一个区组的 36 个待填位置。每对产品各设空载循环与实际进料两臂，每臂用独立柱，分别登记基线、过程和终点。仅复制要比较的组，每个新独立区组另编 `block_id`，同一柱跨时点沿用全局唯一的 `column_id`。空载臂只在复测时使用分析物，进料和回收字段留空。
2. 测量前锁定同一分析物、复测批次、方法、停留时间、10% 穿透、树脂体积、清洗条件和终点。记录方法批准依据、温度、pH、实际轮次与原始文件。项目的基线为处理前测量。每柱按 100 × 各时点容量 ÷ 正的基线容量计算保留率。程序按区组和实验臂检查配对，各组独立输出，未取得的项目数据保留为空。
3. [成本模板](../../outputs/alkaliprotein/ligand-2026-12-15/stage3/cost_template.csv) 用于有进料的逐轮记录。将所选柱的行复制至完整比较期，每轮一行，从 1 连续编号。用 `policy_id` 对应事先锁定的合格标准。实测 DBC₁₀、回收率和纯度均达标且其他质量要求全部通过（`other_qc_pass=1`）的轮次才计合格，失败记 0。回收率用回收目标质量除以上样目标质量，质量单位均为 g。只在首轮记整柱树脂费用，后续填 0，每轮包括不合格轮均记录清洗和停机费用。
4. **每克合格产出成本**按全期上述三项费用之和除以合格轮回收目标总克数计算。真实零费用填 0，缺失保留空白。脚本按柱核算，拒绝缺轮、重复轮次、空载臂、缺项、同柱门槛或币种变化及异常质量平衡。没有合格产出时单位成本为空。该口径只包含所列费用。检查点数据不能外推全期成本。跨柱比较需核实相同核算期、币种和标准。

### 三时点观测的校验规则

每份观测表只保留已记录的完整组。一次可核算单个实验臂，每组最少六行，即两个产品各三个时点。空载与进料不能互相补缺，技术复测应先按柱及时点汇总，原始记录位置填入 `raw_record_ref`。多批次使用不同区组。

| 校验对象 | 记录约定 |
|---|---|
| 同柱和同批 | 同一柱的产品、树脂批次、实验臂和床体积固定，柱号不能跨组复用。同一产品在同一区组内沿用同一树脂批次。两产品的树脂批号彼此独立。区组内的 `analyte_id`、`assay_lot`、`assay_protocol` 和 `rt_min` 一致。进料组的过程和终点须有同一 `feed_lot` |
| 复测和时点 | `baseline` 的 `cycle` 为 0，`interim` 为中间轮，`endpoint` 等于预先登记的 `planned_final_cycle`。同区组各柱的轮次一致。`breakthrough_pct` 填 10。缺时点、重复、混批或混用方法会停止计算 |
| DBC₁₀ | 直接填 `dbc10_mg_ml`。若有前沿分析原始记录，可在表尾添加 `assay_conc_mg_ml`、`breakthrough_ml`、`void_ml` 三列，按复测浓度 ×（10% 穿透体积 − 空隙体积）÷ `bed_ml` 复算。两种输入同时提供时，按所报小数位校核并使用未舍入复算值。进料浓度不能替代复测浓度 |
| 回收与缺项 | 进料轮的回收率为 100 × `target_recovered_g` ÷ `target_loaded_g`。若未测回收，结果留空，缺一侧时百分点差也留空。载量复测与回收率分开。纯度、非目标、压降、脱落、宿主蛋白及温度等未测项可留空。已有的复测 pH、温度、床高、分子格式和浓度按区组校核一致性 |
| 清洗可比性 | 过程和终点在同一柱上使用同一 `cip_protocol` 编号。两柱清洗协议、清洗剂、摩尔浓度、接触时间齐全且一致，已填的清洗 pH 和温度也一致，标为 `same_cip`。有已知差异则标为 `material_plus_process`，只能解读为材料与工艺的组合差。核心条件缺失或仅一方报告清洗 pH、温度且无已知差异，标为 `cip_unresolved`。该判定仅核对记录，不能代替厂商兼容性证明 |

输出中 `materials`、`column_ids` 和各读数数组的顺序一致。每个时点单列绝对 DBC₁₀、保留率、回收率以及第二款减第一款的差值。容量差采用 mg/mL 树脂，两个比例的差值采用百分点。检查点核算不判定工艺合格，也不会将任何结果写入商业资料表。

在仓库根目录运行下列命令。第一条重建公开对照结果并仅创建缺少的模板，保留原有模板中的记录。两种带输入参数的命令只读取对应 CSV，输出 JSON。

```sh
.venv/bin/python datasets/alkaliprotein/ligand_stage3.py
.venv/bin/python datasets/alkaliprotein/ligand_stage3.py --observations /path/to/filled_observations.csv
.venv/bin/python datasets/alkaliprotein/ligand_stage3.py --ledger /path/to/filled_ledger.csv
.venv/bin/python -m pytest tests/test_ligand_stage3.py
```

[复算脚本](../../datasets/alkaliprotein/ligand_stage3.py) · [核验测试](../../tests/test_ligand_stage3.py) · [四步总计划](ligand_optimization_plan_2026-12-14.md)
