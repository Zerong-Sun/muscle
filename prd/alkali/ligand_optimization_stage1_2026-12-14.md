# 耐碱优化第一步 · 受测材料与比较口径

2026-12-14 · 公开资料核查和项目输入登记

## 第一阶段决定

1. **合成 CH1 工程参照**暂定 Avitide 专利例 13 中以披露编号 181 为配基的树脂。研究用分析物暂定曲妥珠单抗 Fab，以古塞奇尤单抗 Fab 作为另一种轻链背景的选择性参照。例 13 的 48 g/L 是前者的初始柱载量基准。该树脂所用实际构建和两个分析物的批次仍需在项目中核实。[Avitide 专利的例 2 和例 13](https://patents.google.com/patent/US20250059258A1/en)
2. **商业参照**选 Praesto 70 CH1、CaptureSelect CH1-XL、MabSelect PrismA、POROS MabCapture G Select，以及 Capto L 与 MabSelect VL。Praesto 70 CH1 的厂家载量使用曲妥珠单抗 Fab，在分析物上最接近合成 TPR 的公开参照。本阶段以产品和分析物标识建表，收到实际使用型号后再锁定项目对照。见[可导入的参照清单](ligand_optimization_stage1_references_2026-12-14.csv)。
3. **柱性能主终点**锁定为预定清洗终点的绝对 DBC₁₀。初始 DBC₁₀、相对保留率、回收率和选择性另列。每个因果比较都使用一致的分析物、树脂载量计量、停留时间与穿透定义。未知的项目清洗范围、寿命终点和验收值保留为空。

## 合成 TPR–CH1 原始资料核对

核对同一专利族的美国公开文本和欧洲文本。两份文件支持交叉校对读数语义，计作一个来源。[美国文本 US20250059258A1](https://patents.google.com/patent/US20250059258A1/en) · [欧洲文本 EP4453014B1](https://patents.google.com/patent/EP4453014B1/en)

| 证据 | 原始资料中已确认 | 登记与使用 |
|---|---|---|
| 例 1–2，表 1 与图 2–3 | 例 1 报告部分制备物有 N 端加工。例 2 的 BLI 使用生物素化配基固定于探针，披露曲妥珠单抗 Fab（κ）、古塞奇尤单抗 Fab（λ）和人 IgG-λ。表 1 分分析物报告初始测量 | 两种 Fab 可作项目研究参照。登记每次的成熟链和批号。IgG 与 Fab 分开复测 |
| 例 3，表 2，历史 16 行 | 标称 0.1 M NaOH，24 小时，随后中和。参照例 2 的检测方法，以未处理配基响应为分母。逐样品分析物、原始响应、处理实测 pH、温度和批次均未披露 | 保留 16 条参考链上的披露百分数。原始响应未知，保留率无法独立回算。欧洲原文的公式确认该百分数为响应比值 |
| 例 5，图 4–6，历史 3 行 | 固定化树脂的静态 Qmax 保留下界，按各自起始 Qmax 归一化。该组标称挑战增加 1 M NaCl | 保留右删失状态。载量不能换算成动态柱载量或 BLI |
| 例 13，图 11，新增初始参照 | 同一树脂在 4 分钟停留时测得初始 DBC₁₀。曲妥珠单抗 Fab 48 g/L，完整曲妥珠单抗 IgG 43 g/L。换算后数值分别为 48 和 43 mg/mL 树脂 | 两条初始参照分别登记。可选曲妥珠单抗 Fab 作为柱测开发对象。其他分析物的读数保留原出处 |
| 例 14，图 12，历史 1 行 | 正文把条件写为 0.1 M NaOH，图的说明文字写为 1 M NaOH。正文中的定性描述也没有将图 12 清楚映射到例 13 的某个分析物 | 按浓度记载冲突、分析物未确认登记。初始载量和碱后曲线不组成同一样品的定量配对 |

以上为原文复核与资料登记。美国扫描版例 3 的公式印为加号，欧洲版本为除号。表中报告值原样保留，分母定义采用欧洲版公式。美国原图 12 的横轴与例 14 正文均写 0.1 M，图的文字说明写 1 M。计算基线采用 0.1 M 作为参考情景，同时保留 1 M 做敏感性对照。例 13 的初始值和例 14 的相对读数仍单列。[美国扫描原件第 13、31 页](https://patentimages.storage.googleapis.com/1c/49/a7/823a03a6dd6920/US20250059258A1.pdf) · [欧洲版本例 3](https://patents.google.com/patent/EP4453014B1/en) · [计算基线与第二步结果](ligand_optimization_stage2_2026-12-14.md)

**结构状态。** 用来源、受测记录和构建标识核对本地结构登记，未找到同一 TPR 构建的单体或配基–Fab 复合物。另用公开快照中的 20 条参考构建记录检索 RCSB 的公开实验结构。按全长以及原文注明可能有的起始加工复核后，匹配为 0/20。16 条 BLI 对应的查询命中 13 个去重实体，但仅涉及其他蛋白的短片段，最长连续重合占对应查询链 11.9%。其余 4 条无命中。该结论限于这 20 条参考构建和已检索的实验结构。1N8Z 是人 HER2 与 Herceptin Fab 的复合物，可作 Fab 一侧的公开结构参照。TPR 配基本身以及配基–Fab 复合物仍记为未确认。[项目结构登记复核](ligand_evidence_2026-12-14.md) · [1N8Z 结构页](https://www.rcsb.org/structure/1N8Z)

## 商业对照与厂商测试条件

表内载量为厂商规格，各行分析物、树脂和停留时间有差异。清洗信息为公开条件依据。无进料兼容性数据与有进料的工艺寿命单独记录。

| 对象与产品 | 厂商载量基准 | 可引用的清洗信息 | 项目用途 |
|---|---|---|---|
| CH1 · Praesto 70 CH1 | 曲妥珠单抗 Fab，40 mg/mL 树脂，停留 6 min。规格表未给该值对应的穿透比例 | 厂商 CIP 列出 0.05–0.1 M NaOH、总接触 30 min。频率依进料 | 同类分析物的优先商业参照。相对专利树脂重新测同停留时间的 DBC₁₀。见[厂家说明第 5 和 7 页](https://www.purolite.com/dam/jcr%3Abb8ef157-decb-461b-86db-08c147351819/Praesto%20CH1%2070%20IFU.pdf#page=5) |
| CH1 · CaptureSelect CH1-XL | 多克隆人 Fab，19 mg/mL 基质，突破 10%，停留 2 min | 列明 10 mM NaOH 为清洗选项。另有最长 20 h 的接触试验，测的是人多克隆 IgG 在 6 min 的 DBC₁₀ | Fab 捕获的独立商业参照，按实际分析物另测。见[厂商说明 MAN0017350 C.0，第 1–3 页](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0017350_CapSelCH1XLAffMtx_PI.pdf) |
| A · MabSelect PrismA | 多克隆 IgG，约 65 和 80 mg/mL 树脂，突破 10%，分别停留 4、6 min | 0.5–1.0 M NaOH、15 min 为说明书所列 CIP 条件 | 已有 Protein A 工艺的耐碱商业参照，按实际工艺测寿命。见[厂商说明 29262586 AE，第 4、10 页](https://cdn.cytivalifesciences.com/api/public/content/digi-31662-pdf#page=4) |
| G · POROS MabCapture G Select | 人 IgG，至少 12 mg/mL 树脂，突破 10%。由厂商柱长和线速度折算名义停留 1 min | 共用说明书中的 0.1 M NaOH 只适用于 A Select。G Select 的 NaOH CIP 条件未确认 | 条件性参照。若项目要求 NaOH，先确认厂商书面支持，再判断能否入组。见[厂商说明 MAN0015878，第 3、8 页](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0015878_2162604_POROS_MabCapture_Select_Resn_UG.pdf) |
| L · Capto L | 人 Fab，约 25 mg/mL 介质，突破 10%，停留 4 min | 15 mM NaOH、10–15 min 为厂商所列常规 CIP 条件 | 常规 Protein L 对照。用同一项目 Fab 比较，保留轻链亚型。见[载量说明第 3 页](https://cdn.cytivalifesciences.com/api/public/content/digi-16143-pdf#page=3) · [清洗说明第 26 页](https://cdn.cytivalifesciences.com/api/public/content/digi-16143-original#page=26) |
| L · MabSelect VL | IgGκ1，约 60 和 70 mg/mL 树脂，突破 10%，分别停留 4、6 min | 厂商列出使用最高 0.1 M NaOH 接触 15 min。125 次挑战中的载量监测与真实进料寿命分开记录 | 优先纳入耐碱 Protein L 商业比较。同一进料的结果才可与 Capto L 比较。见[厂商说明 29704861 AB，第 5–6、30 页](https://cdn.cytivalifesciences.com/api/public/content/KHFKhYCBRIGK7XZ-TzOGxw-pdf?v=10b7f23e#page=5) |

Praesto 的厂商循环演示报告第 50 个循环约 88% 产品回收率。这与规格表的初始动态载量是两项不同测量。MabSelect VL 也有独立研究报告其测试进料下按 0.1 M NaOH 消毒 80 轮后出现性能下降，适用范围限于该研究的进料和工艺。[Praesto 厂商海报](https://www.purolite.com/dam/jcr%3A8579ea57-13f5-4fe6-9dad-647472e0277d/PURO-459_Affinity-Resins-Scientific-Poster_Portrait_48x36_v2-2.pdf) · [MabSelect VL 循环研究](https://pubmed.ncbi.nlm.nih.gov/41061491/)

## 项目规格登记

| 输入 | 本次确定 | 正式锁定所需信息 |
|---|---|---|
| 实际目标分子 | 合成 CH1 使用公开 Fab 开发参照。A/G 比较用人 IgG 作为厂商资料的公共参照。L 分别登记 Fab 与 IgGκ1 规格 | 项目目标产品、分子格式、物种、亚型、轻链和实际进料组成 |
| 对照产品和同一材料 | 合成 CH1 指定专利参照与商业独立参照。A/G/L 指定商业参照及 G 的条件性状态 | 当前使用型号、批号和固定化形式。合成 TPR 的实际构建身份和成熟边界待确认 |
| 载量读数 | 主要比较终点为清洗后的绝对 DBC₁₀。处理前、保留率与回收率单列 | 同一进料浓度、停留时间、穿透测量定义、树脂体积校准和批次标识 |
| 处理与复测条件 | 公开说明和历史挑战分栏 | 工艺允许的清洗剂范围、接触时间、温度、实测 pH、累计循环数与独立复测条件 |
| 可用寿命和接受标准 | 记录绝对载量、初始结合、选择性、回收和压力 | 项目要求的最低容量、可用循环数、纯度和回收底线，以及允许的非目标结合 |

同一独立柱的保留率按 100 × 终点 DBC₁₀ ÷ 初始 DBC₁₀ 计算，分母须大于零。柱间比较同步报告终点绝对容量差与保留率百分点差。回收率以该轮上样的目标质量为分母。有进料的循环与仅清洗的挑战各有标识。同一柱的多个时点沿用同一柱编号，并记录是否更换进料或批次。

CH1 的头对头比较可先沿用例 13 的曲妥珠单抗 Fab 和 4 min 停留时间作为开发起点。初始与碱后统一按 10% 穿透定义测量。固定同一样品的浓度与洗脱后测定口径，清洗条件按实际可比范围另定。厂商在 2 min 或 6 min 的结果继续保留原条件。[合成配基的初始测试口径](https://patents.google.com/patent/US20250059258A1/en)

**阶段交付。** 对照方案、厂商条件、专利比较对象及读数口径已登记。初始 DBC 已统一体积单位，BLI 已核对计算定义与公开汇总值。项目专属工况和验收值仍待实际规格。合成配基后续结构工作需要确认拟使用的成熟材料身份。现有数据库中的历史记录继续沿用其资料等级。

[详细优化计划](ligand_optimization_plan_2026-12-14.md) · [历史配基证据](ligand_evidence_2026-12-14.md) · [此前的容量与保留率核对](ligand_comparison_plan_2026-12-14.md)
