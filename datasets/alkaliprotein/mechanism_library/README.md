# 酸碱化学降解机制文库

[配基碱浸方法附录](../../../properties/sources/affinity_alkali/README.md) · P16 与 L01，区分断裂、BLI 和 SPR 复测，独立于机制评分目录。

本文库按四个互不替代的机制模块整理原始文献、可获取的全文与补充材料，以及每篇能提供的实验数据。它服务于 [耐碱蛋白观测数据](../README.md) 的化学完整性分量，本身不产生新的实验读数。

模块划分：

| 模块 | 名称 | 主要残基 |
| --- | --- | --- |
| M1 | Deamidation / isomerization | Asn、Gln、Asp、Glu |
| M2 | Backbone cleavage / hydrolysis | Asp-X、X-Ser/Thr、Gly-Gly、铰链区 |
| M3 | β-elimination / racemization | Ser、Thr、Cys、Cystine，以及全部手性残基 |
| M4 | Crosslinking / oxidation | Lys 与脱氢丙氨酸、Cystine、Met、Trp、Tyr、His |

`X` 表示该文献提供的是结构保护特征或跨机制背景，不单独归入某一机制。

四个模块已有可运行的评分：[M1](M1_deamidation_isomerization.md) · [M2](M2_backbone_cleavage_hydrolysis.md) · [M3](M3_beta_elimination_racemization.md) · [M4](M4_crosslinking_oxidation.md)。每个模块单独输出位点分和蛋白分，规则与来源写在 `validation/mechanisms/` 下带摘要校验的 JSON 中，引用的 `paper_id` 必须出现在本目录中。协调层 [coordinator.py](../mechanisms/coordinator.py) 只取四个蛋白分中的最大值作为排序先验，不把不同反应的速率相加，也不写入已测完整性指数。M3 生成的脱氢丙氨酸交给 M4，M4 不重复计入 M3 的分数。

目录 [catalog.csv](catalog.csv) 是唯一的条目清单，每行一篇。`modules` 为分号分隔的模块号，`priority` 中 P0 表示第一轮建模即需要的定量来源，P1 为机制与特征依据，P2 为补充。

## 内容依据必须逐条区分

`content_basis` 记录本文库对该文献的核对深度，不读完原文就不能把结论当成已核实：

| 取值 | 含义 | 条目数 |
| --- | --- | --- |
| `fulltext` | 已下载全文并核对正文、表格与补充材料 | 7 |
| `abstract` | 仅核对了官方题录与摘要 | 27 |
| `secondary_citation` | 条件与结论转引自已读全文的综述，原文待读 | 2 |
| `title_only` | 仅核对了题录，PubMed 无摘要 | 9 |

同样地，`label_type` 区分标签来源，禁止把插值或预测值与实测混用：`direct_measurement`、`derived_half_life`（由多时间点拟合得到）、`binary_label`、`interpolated_peptide`、`model_prediction`、`none`。

## 可下载的原文

`python datasets/alkaliprotein/mechanism_library/fetch_library.py` 按目录的 `fetch` 列抓取开放获取的全文与补充材料，写入 Git 忽略的 `outputs/alkaliprotein/mechanism-library/`，并在 `manifest.json` 中记录每次尝试的 URL、HTTP 状态、字节数与 SHA-256。

出版社直链在实测中差别很大：Springer 与 MDPI 的 PDF、Europe PMC 的补充材料 zip、NCBI E-utilities 的 JATS 全文可用；ACS、JBC、PNAS 以及 Europe PMC 的 PDF 渲染接口返回 403。因此目录中多数订阅文献没有 `fetch` 值，只保留 DOI，需要机构权限自行获取。收录的开放获取许可逐条记在 `license` 列，CC BY-NC-ND 的材料不得再分发衍生表。

2026-12-10 的一次完整运行中，45 篇里有 10 篇取得全部开放文件（Sydow、NGOME、Delmar、Lu、Niu、Yan、Sankar、Grassi、Nugrahadi、Robinson 2001），32 篇为仅有链接的订阅文献。Vlasak 2011、Florence 1980 与 Bai 1993 的 PMC 网页被 reCAPTCHA 拦截，记为 `failed`，可稍后重跑 `--only vlasak2011 florence1980 bai1993` 或在浏览器中打开。PMC 网页只有含 `citation_title` 元数据时才算下载成功。

`python datasets/alkaliprotein/mechanism_library/extract_site_tables.py` 把已下载的补充表解析成逐位点 CSV。Sydow 2014 与 NGOME 2015 为 CC BY 4.0，结果写入 [data/](data)；Delmar 2019 为 CC BY-NC-ND 4.0，结果只写入上述被忽略的输出目录，且需要 `xlrd`。下载目录里已有 UniProt 缓存时会自动复核 NGOME 的位点编号；`--uniprot` 在缓存缺失时去补序列。不带缓存重跑会把 `uniprot_position` 留空。

## M1 Deamidation / isomerization

这是四个模块中实验数据最充分的一个，也因此最容易主导整个模型。它只覆盖 Asn/Gln 脱酰胺与 Asp/Glu 异构化，不能代表高浓度 NaOH 下的断裂与聚集。

**模型肽定量来源。** Robinson 2004 在 pH 7.4、37.0 °C、0.15 M Tris-HCl 下给出 648 种 Gly-Xxx-(Asn|Gln)-Yyy-Gly 排列的半衰期，但其中本文实测只有 52 个 Gln 肽和 52 个 Asn 肽，加上此前报告的 306 个 Asn 速率，其余为自洽模型插值，入库时必须用 `interpolated_peptide` 标出。Patel & Borchardt 1990（第 II 篇）在 pH 1–12 给出单一六肽 Val-Tyr-Pro-Asn-Gly-Ala 的 pH–速率曲线，并显示 pH 5–12 走琥珀酰亚胺路径、酸性侧改为侧链直接水解，是把 Robinson 的单点数据外推到其他 pH 的主要依据。第 III 篇（Patel 1990）改变 Asn 两侧残基，报告 C 端侧残基体积在中性至碱性条件下显著影响速率、而在酸性条件下没有影响，N 端侧替换在各 pH 均无显著影响。Geiger & Clarke 1987 在同一六肽上同时给出脱酰胺（半衰期 1.4 天）、琥珀酰亚胺水解（2.3 小时）与消旋（19.5 小时）的分步半衰期，是少数把 M1 和 M3 连起来的定量工作。Capasso 1989 给出 4 条 Boc-Asn 三肽的分步速率常数。De Sciscio 2026 用 Ace-AsnGly-NH2 把四步反应的全部速率常数拆开，适合作为机理约束而不是额外的半衰期样本。

**蛋白与抗体数据。** Sydow 2014 的 37 个 mAb 在 pH 6.0、40 °C 下应力 2 周，559 个 Fv 区 Asn/Asp 中 60 个（11%）有可定量修饰，分为 21 个 hotspot（≥3%）、14 个 weak spot（≥1% 且 <3%）与 24 个 reactive spot（<1%）。统计建模时 Asn 与 Asp 分开训练，数据集为 185 个模型（37 × 5 个同源模型），Asn 为 55 hotspot / 940 non-hotspot，Asp 为 40 hotspot / 1425 non-hotspot——这是按模型成员计数，不是 185 个独立抗体，也不是 559 个残基的定量矩阵。公开可得的只有 59 个有修饰的位点表（Table 1、S1、S2），已解析为 [data/sydow2014_sites.csv](data/sydow2014_sites.csv)。

Delmar 2019 对 34 个 IgG 在 pH 8.0、40 °C 下取 0、2、4 周三个时间点，608 个 Asn（含 304 个独立位点）的半衰期由指数衰减最小二乘拟合得到，因此属于 `derived_half_life` 而非直接读数；分类阈值定在每月 1.0% 脱酰胺（约 t½ 276 周）。其 Data S1 共 971 行、16 列，已是结构特征加标签的形式（SASA、PSA、氢键数、φ/ψ/χ1/χ2、C–N 攻击距离、LOOP/SHEET、Robinson 五肽半衰期、t½、is_deam、N+1、训练标记），其中 776 行训练、195 行验证，仅 164 行有 t½ 值。该表匿名且不含序列，无法回连具体抗体。

Lu 2019 的 131 个临床阶段抗体使用两套工况：高 pH 为 pH 8.5、40 °C、1 周，共识别 39 个 CDR 脱酰胺位点（报告下限 2.0%，最高 67.7%）；低 pH 为 pH 5.5、40 °C、2 周，共 31 个异构化事件（2.1%–44.0%）。该研究的位点数据已在本仓库的扩展包中解析（`outputs/alkaliprotein/source-inputs/alkali_data_expansion_package.zip` 下的 `chemical/lu2019_*`），文库不重复提取。Niu 2024 在 pH 8.0、40 °C、最长 8 周（1/2/4 周为中间点）下得到 2,285 个标注位点（276 hotspot、2009 非 hotspot），但补充材料只有超参数、窗口选择与 3 个抗体的示例预测，逐位点数据未公开，因此它只能作为方法参考。

**预测工具不是数据。** NGOME 2015 的训练集是 39 个蛋白的 281 个 Asn（67 阳性、214 阴性），来自文献中中性至弱碱性、不超过 313 K 的 MS 或 Edman 实验；有定量数据时，转化率至少 50% 且半衰期小于 100 天记为阳性，半衰期大于 100 天或经实验确认未脱酰胺记为阴性。该表已解析为 [data/ngome2015_s1_sites.csv](data/ngome2015_s1_sites.csv)，注意它只有二分类标签，没有半衰期数值。S1 的位点编号多为成熟链编号：用当前 UniProt 序列并计入蛋白名中写明的替换后，272 个位点能以单一偏移落到 Asn 上，偏移量记在 `uniprot_position`；HisF 的 8 个位点和血红蛋白 β 的 K95L 对不上，这两列留空。同一补充文件的 S2 Table 是 3,750 个酵母蛋白的预测半衰期，属于 `model_prediction`。NGOME-Lite 2022 把模型推广到 38 个蛋白组、超过 257,000 条序列，这些同样是预测输出。

## M2 Backbone cleavage / hydrolysis

这是耐碱性里真正决定分子是否被切断的机制，但定量数据远少于 M1。

**Asp 相关断裂。** Oliyai & Borchardt 1993（第 IV 篇）给出 Val-Tyr-Pro-Asp-Gly-Ala 在 pH 0.3–10 的完整 pH–速率曲线，并指出 Asp 侧链羧基的电离状态显著改变 Asp-X 水解速率，离子型比非离子型更活泼。第 VI 篇（Oliyai 1994）改变 Asp 两侧残基后发现：环亚胺形成速率受 C 端侧残基体积影响最大，而 Asp-X 与 Y-Asp 酰胺键水解速率几乎不受该替换影响；N 端侧把 Pro 换成 Gly 不改变环亚胺异构化速率，却大幅提高 Y-Asp 水解速率。Li 2009 的 4 条十肽 Tyr-Ala-Arg-Asp-X-Pro-Leu-Gly-Tyr-Thr（X = Gln/Pro/Lys/Leu）在 pH 4.0–5.5、25/40/60 °C 下以 Asp-X 断裂为主，Asp-Pro 最快，且 Asp-Pro 肽不服从 Arrhenius 温度依赖而其余三条服从——这一点使它不能简单外推到其他温度。Piszkiewicz 1970 是 Asp-Pro 酸不稳定性的最早报告，Correia 1993 在微管蛋白上确认了 Asp-Pro 断裂位点。

**Ser/Thr 促进的碱性断裂。** 常被引用的「Xaa-Ser 断裂约为 Xaa-Thr 的三倍」「Gly-Gly 与 Gly-Ser 速率相当且至少是其他十余种二肽的两倍」出自 Noll 1974 在 pH 12.6、30 °C 下的二肽与三肽动力学，本文库目前是经 Vlasak 2011 转述核实的，原文尚未读到，故标为 `secondary_citation`。该结论解释了为什么强碱条件下的蛋白断片常以 Gly、Ser 或 Thr 为 N 端。实现时不应把 Ser 的残基分数设为固定高值，而应建模为肽键级别的性质，取决于前一个残基、局部构象与暴露程度。

**蛋白层面的断裂。** Cordoba 2005 在 pH 5.2、-20/5/30/40 °C 下观察到 4 个 mAb 在铰链区 Ser-Cys-Asp-Lys-Thr-His-Thr 的断裂，并排除了蛋白酶来源。Cohen 2007 区分了 IgG1 铰链区的 β-消除与肽键水解，Vlasak 2011 将其汇总为 pH 7–10、45 °C；原文无公开摘要，条件尚未从原文复核。Vlasak 2011 还指出断裂速率在 pH 5–6 附近存在极小值，酸性侧与碱性侧的位点分布不同。Radzicka 1996 与 Smith 1998 提供无催化肽键水解的速率基准与 pH–速率曲线，可用作上限参照，这两篇目前只核对了题录。

## M3 β-elimination / racemization

这类反应在高 pH、高温、长时间下才显著，食品加工的强碱结果不能直接当作温和碱性条件下的速率。

**消旋。** Bada 1972 给出游离氨基酸消旋速率的 pH 依赖。Masters 1979、Liardon 1983 与 Friedman 1985 分别测定碱处理食品蛋白与大豆蛋白中各残基的消旋程度与动力学，是残基间差异的主要来源。Geiger & Clarke 1987 说明在中性 pH 下，Asn/Asp 位点的消旋大部分可由琥珀酰亚胺中间体的快速消旋解释，也就是 M1 与 M3 在同一位点耦合。Oliyai 1994 发现 Ser 或 Val 位于 Asp 之后时会在碱性条件下促发消旋与肽键水解。

**β-消除与二硫键。** Florence 1980 在 0.2 M NaOH、25 °C 下测定多种蛋白的 S–S 断裂数目与速率常数，发现被攻击的通常是溶剂可及、可被温和还原剂还原的二硫键，且 6 M 盐酸胍变性后会多断一条，说明结构保护真实存在；初始产物被认为是 β-消除产生的过硫化物中间体。Volkin & Klibanov 1987 在 100 °C、pH 4–8 下测得十余种蛋白的胱氨酸 β-消除一级速率常数高度一致（pH 8.0 为 0.8 ± 0.3 h⁻¹，pH 6.0 为 0.06 ± 0.02 h⁻¹），即该过程基本不依赖一级结构与残余高级结构——这为 Cys/Cystine 提供了难得的、可直接使用的基线速率。Whitaker & Feeney 1983 与 Grassi & Cabrele 2019 给出 Ser、Thr、Cys、Cystine 参与 β-消除的机理框架。

## M4 Crosslinking / oxidation

这一模块决定碱处理后的交联、聚集与功能损失，但几乎没有可直接回归的逐位点定量数据。

**交联。** Friedman 1999 把赖氨酸丙氨酸（LAL）生成写成两步：先由氢氧根催化从胱氨酸消除 H₂S、从丝氨酸残基消除水、磷酸或糖苷部分，生成脱氢丙氨酸中间体；再由赖氨酸 ε-NH₂ 加成到该双键。lanthionine、ornithinoalanine、histidinoalanine 等按同样的消除–加成路径生成，并常伴随消旋。因此 M4 的输入依赖 M3 的产物，两个模块不能独立建模。Friedman 1984 的两篇分别给出综述与大豆蛋白 LAL 生成的工况依赖；抑制因素包括含巯基氨基酸、亚硫酸钠、氨、抗坏血酸、柠檬酸、苹果酸、葡萄糖，以及对 ε-NH₂ 的酰化和对磷酸酯的去磷酸化。Nashef 1977 给出碱处理下二硫键的产物分布。

**氧化。** Grassi 2019 列出 Met、Cys、His、Tyr、Trp、Phe 为主要易氧化残基。Li 1995 与 Torosantucci 2014 分别整理氧化机理、稳定策略，以及氧化对高级结构、聚集与活性的影响。Sankar 2018 是其中少数有逐位点测量并配套机器学习模型的工作，可作为 Met 氧化的定量入口。需要注意，氧化在碱性条件下主要以伴随反应出现，把它与 NaOH 处理直接等同是不成立的。

## 结构保护与跨机制特征

Bai 1993 用二肽模型测定全部 20 种氨基酸对相邻肽基 NH 氢交换速率的诱导与位阻效应，并验证了最近邻效应的可加性。它提供的是局部主链可及性与氢键保护的量化方式，应当作为结构特征来源，而不是把氢氘交换速率当成碱降解标签。Sydow 2014 的 20 个结构参数（构象柔性 RMSD、后继残基体积、溶剂可及性、主链二面角、氢键、二级结构、反应位点与后继主链氮的空间关系）与 Yan 2018 的局部构象、柔性、溶剂可及性三参数决策树，可迁移到抗体以外的蛋白。Wakankar 2006 与 Manning 2010 提供工况与结构如何共同影响反应的背景。

## 使用约束

1. **不要合并不同工况的标签。** Sydow 为 pH 6.0/40 °C/2 周，Delmar 与 Niu 为 pH 8.0/40 °C，Lu 为 pH 8.5 与 5.5 两套，Robinson 为 pH 7.4/37 °C。合并前必须保留原始 pH、温度与时间。
2. **半衰期不等于耐碱性。** 自发脱酰胺半衰期不能预测高浓度 NaOH 下的断裂、聚集、解折叠或功能损失。
3. **M1 的数据量不应决定模型结构。** 四个模块分别建模、分别输出风险，再按实验校准权重，不同反应的速率不能直接相加。
4. **再分发受许可约束。** CC BY-NC-ND 的 Delmar、Lu、Yan、Sankar 材料不写入版本库；订阅文献只保留题录与 DOI。
