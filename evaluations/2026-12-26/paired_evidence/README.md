# 工业酶配对证据复核｜37 对中有 2 对补齐两类对照，均来自 XynR

2026 年 12 月 26 日。本轮按同一对材料回查处理后的残余活性，供[项目阶段计划](../../../prd/project_review.md#plan)判断证据是否足够。**跨 pH 的可辨配对从 12 对增至 21 对，跨温度从 0 对增至 2 对。** 两对都来自已用过的同一项研究。没有新增可用于独立确认的来源，也没有能同时检验温度和 pH 相互作用的完整数据。这里的“可辨”指读数区间能分出两者高低，不能由此断定换环境后差距发生了变化。[逐对缺口 gaps.csv](gaps.csv) · [汇总 summary.json](summary.json)

本页保留首批统计口径。后续进展见[第一阶段扩检](../phase1/README.md)、[独立机器复核](../phase1/README.md#open)和[盲测来源预留](../phase1/README.md#reserve)。

[来源与独立性](#sources) · [同一对的读数](#pairs) · [失败案例](#failures) · [仍缺什么](#gaps) · [复算与原件](#files)

<a id="sources"></a>

## 有多少来源能独立验证

**清单有 14 个研究编号，全部已查看。** 9 个来自原评估，另 5 个来自本机文献归档，其中 3 个补录了比较，2 个因参照不一致或待核实而排除。来源表的 `confirmation_status` 均为 `seen`，表示已查看。清单覆盖本轮核对的材料，未穷尽相关文献。相同实验的论文、专利、转录表和再分析按一份证据处理。[来源及原始链接 sources.csv](sources.csv)

| 来源 | 可追溯的证据 | 独立性与限制 |
|---|---|---|
| BPN、Sendai、GlcDH、Xyn11、XynR | [旧批纳入](../../2026-12-16/single_substitution/single.csv)及[旧批排除](../../2026-12-16/single_substitution/excluded.csv)共 40 次单点比较 | 原 5 篇仅有 3 个联合留出组。BPN 读数来自[专利图 33](https://patents.google.com/patent/US5700676/en)，沿用关联论文编号。XynR 补图仍归原组 |
| XynA、PCL、BSP165、BacPelA | [原外部批](../../2026-12-25/alkali_external/README.md#data)共 66 次 | 已用于方案比较。PCL 的 9 次来自同一对、3 个时长。BacPelA 与专利 CN115948371A 重复。BSP165 的归一化仍待核实 |
| [Mtx 图 8](https://pmc.ncbi.nlm.nih.gov/articles/PMC11039872/) | 3 对共用一个参照，另列 36 次 | 不属于原单点任务。与 [XynA](https://pmc.ncbi.nlm.nih.gov/articles/PMC9957083/) 有多名同名作者，保守合组。图 5 不重复计数。正文低 pH 描述与图 8B 冲突，仅摘录 pH 6–8，按图注标记为补充 |
| [BaxA 图 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6883096/)和 [BglTM 图 1、2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4839689/) | 各 1 对共 24 次，供描述 | 前者的复测条件随材料而定，后者的热处理分母待核。两篇热暴露 pH 均未明确，留空。两篇有同名作者，身份待核 |
| [BsFDH](https://pmc.ncbi.nlm.nih.gov/articles/PMC13261307/)和 [BsCotA](https://pmc.ncbi.nlm.nih.gov/articles/PMC11377520/) | 未合并 | 前者热处理方法提到以野生型为参照，后者热处理和 pH 图的参照不同。不能把曲线直接相减 |

原 9 个编号在[留出表 folds.csv](../../2026-12-25/alkali_weighting/folds.csv)中按家族分为 7 组，合并 GH10 和 GH11 木聚糖酶后为 6 组。这是用于检查结果稳健性的分组。共同亲本、同源关系和团队重叠仍需核查，6 组不能当成 6 次独立确认。

<a id="pairs"></a>

## 同一对材料在哪些条件下有实测读数

**本轮转录了 159 条图上读数，得到 133 次同条件比较。** 扣除 XynR 在 pH 11 已有的 10 次，相对原 106 次比较多出 **123 次**，其中 pH 维度 78 次、温度维度 45 次。这里包括补充与描述性材料。各对重复使用原图读数，不能把比较数当作独立样本量，也没有把补录值回填到旧成绩中。[原始坐标 traces.csv](traces.csv) · [读数 readings.csv](readings.csv) · [配对与旧表行号 pairs.csv](pairs.csv)

| 来自哪一批 | 新增 pH 比较 | 新增温度比较 | 使用范围 |
|---|---:|---:|---|
| [XynR 图 2 与图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10987496/) | 40 | 11 | 原 10 对中 3 对有两类曲线，2 对在两类曲线中都能辨别高低 |
| [XynA 补图 S1 第 2 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC9957083.1/foods-12-00879-s001.zip) | 12 | 0 | 3 对各增加 4 个同缓冲体系的 pH 点。图 3a 的热处理使用各自最适 pH，表 1 中亲本为 5.5，三个变体为 5.0 |
| Mtx | 15 | 21 | 单列 3 对，不能增加原 37 对的覆盖数 |
| BaxA 和 BglTM | 11 | 13 | 仅作描述，不计入可辨对照 |

**XynR 的两类曲线来自两套处理。** 图 2 在 37 °C 下观察 24 小时，本次摘录同一缓冲体系的 5 个 pH 点。图 4 取 pH 8 下同为 10 分钟的实测标记，只读左图，不重复计算右侧对数图与拟合。两图均以各自处理前为参照，处理时长和材料浓度不同。即使材料相同，也不能用两张图拼出温度 × pH 的交叉实验。

下表以第一项减第二项，单位为残活百分点。字母沿用原文图 4 分图，顺序与旧表统一。pH 列依次为 9、9.5、10、10.5、11。按图读整数，pH 11 优先用正文报告值。[图 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC10987496.1/41598_2024_57819_Fig2_HTML.jpg) · [图 4A–D](https://pmc-oa-opendata.s3.amazonaws.com/PMC10987496.1/41598_2024_57819_Fig4a_HTML.jpg) · [图 4E](https://pmc-oa-opendata.s3.amazonaws.com/PMC10987496.1/41598_2024_57819_Fig4b_HTML.jpg)

| 配对 | 5 个 pH 下的差距 | 共同温度（°C） | 相应温度下的差距 |
|---|---|---|---|
| XynR-05，E 减 C | +40、+43、+67、+48、+34 | 64、65、66 | +40、+22、+37 |
| XynR-06，E 减 A | +4、−3、−7、−29、−35 | 67、68、69 | −36、−40、−29 |
| XynR-04，D 减 B | +2、+1、+1、−1、0 | 58、59、60、61、62 | −5、+3、0、+6、−8 |

**读数可辨和差距发生变化是两项判断。** 假设每个读数上下浮动 3 个百分点，两个读数之差的最坏偏移为 6，首尾两次差距之差可偏移 12。两对可辨材料的温度首尾差距变化为 −3 和 +7，都没有超出这项误差。XynR-06 的 pH 首尾变化约 −39，值得独立复读。只比较本次摘录的首尾，不能排除中间有变化。三档误差均为敏感性假设，没有覆盖实验误差，也不是置信区间。[覆盖与首尾变化 coverage.csv](coverage.csv)

每条轴至少需要两个同时测过两种材料的条件，时长和另一环境变量保持一致。读数差的绝对值须大于两倍假设误差，接触也算不可辨。每侧取 2、3 或 5 个百分点，XynR 同时通过两条轴的始终是 05 和 06。04 不通过，原 pH 11 也是平局。只摘录能辨识的原图标记，图 4C 的 68 °C 标记与图例对应不清，未推算该点。其他配对没有录入的温度不代表原文从未测量。

<a id="failures"></a>

## 哪些失败会改变项目判断

1. **读数无法判定。** 原表共 39 对，37 对至少有一次可判。106 次中 25 次区间相交、接触或相同。GlcDH-03 和 XynR-04 在旧表从未分出高低。另 81 次中逐篇留出的温度加权排对 66 次、排错 15 次，错判集中在 BSP165 和 XynR 各 6 次、XynA 3 次。这里按行计数，原报告 84.26% 按论文等权。[逐行记录 historical.csv](historical.csv)
2. **模型漏掉次序变化。** 原 12 对跨 pH 材料中，3 对有相反次序，温度加权均未改变方向。[switches.csv](switches.csv) 的 7 行是同 3 对的不同条件组合。XynA-01 在同一缓冲体系内有两组反转，分别为 pH 10 与 10.5、11 与 11.5。BSP165-03 的 pH 9 与 9.5 也在同一体系，较小的区间间距只有 2 个百分点，归一化待核。XynA-03 的反转跨缓冲体系，不能单独归因于 pH。[XynA 补图 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC9957083.1/foods-12-00879-s001.zip) · [BSP165 图 4C 和方法](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0014608)
3. **原任务补图出现一对待复读的反转。** [XynA-02 的补录点](pairs.csv)在同一缓冲体系下，pH 8.5、9、9.5 的差距约为 −9、+11、−11 个百分点。每侧取 3 个百分点时能分出相反方向。图上部分误差棒较宽，且这些点没有对应的旧模型预测，单列为待复核线索，未计入原 3 对漏判。描述组 BaxA-01 也出现相反方向，复测条件未统一，单独保留在[覆盖表](coverage.csv)。
4. **设计结果没有变化。** 5 种工业酶的历史回放中，静态偏置与动态偏置在限定组和开放组合计 320 次的最终选择全部相同。这一批没有显示动态更新的额外收益，不能据此断定两个模型的概率分布完全相同。[回放说明](../alkali_dynamic/README.md#comparison)
5. **选择改变后读数变差，或查不到读数。** 限定组动态版相对原版在 160 次中改变 5 次，按已测工况回查，2 次更高、3 次更低。变差的是 GlcDH 1 次和 BSP165 2 次。开放组有 65/160 次无法对齐全部实测值，不按零收益处理。[变化与缺失的行号 replay_cases.csv](replay_cases.csv) · [原始 draws.csv](../alkali_dynamic/draws.csv)

<a id="gaps"></a>

## 哪些缺口仍会阻止验收

**原 37 对中 2 对有两类对照，19 对仅有跨 pH 对照，16 对两类都缺。** 这项探索性盘点沿用原 12 对的区间口径，另以每侧 3 个百分点加入 XynR 的 9 对。新增 2 对跨温度来自同一研究且共享材料。补录前后使用的区间口径不同，不能拿覆盖增量证明模型改善。[逐对缺口 gaps.csv](gaps.csv)

数据负责人下一阶段先复读上述两对和三对旧反转和新增线索 XynA-02，记录两次读数的偏差与不可辨点。其余 35 对缺少可辨跨温度读数。优先查找不同亲本和不同来源团队已经公开的配对原始表。新来源先核查元数据及重复关系，未查看结果的整组材料单独登记。没有独立来源、匹配协议或最终设计实测结果时，分别标记缺失。[验收与停止条件](../../../prd/project_review.md#plan)

<a id="files"></a>

## 如何复算和回查原件

在仓库根目录运行 `python3 -B evaluations/2026-12-26/paired_evidence/audit.py`，仅使用 Python 3.11 标准库。默认逐文件对比 8 个派生文件。修改人工底表后才使用 `--write` 重新生成。复算可验证配对、条件和计数，不能替代第二人读图。[test_evidence.py](test_evidence.py) 另查读数重复、误差区间接触和不同处理条件误配。

- [audit.py](audit.py) 以[来源表 sources.csv](sources.csv)、[条件快照 conditions.csv](conditions.csv)、[原图取点 traces.csv](traces.csv)为底表。旧比较来自 [single.csv](../../2026-12-16/single_substitution/single.csv)、[excluded.csv](../../2026-12-16/single_substitution/excluded.csv)、[comparisons.csv](../../2026-12-25/alkali_external/comparisons.csv) 的 main 部分和 [folds.csv](../../2026-12-25/alkali_weighting/folds.csv) 的 paper 部分。文件行号从表头第 1 行算起。配对编号按研究内两材料标识排序，比较方向固定。`observed` 为 0 表示不可判，`temp_vote` 留空表示没有对应的旧预测。
- 条件与最小间距核对了本机 [observations.csv](../../../outputs/alkali-mac-training/views/observations.csv)、[public_residual_reference.csv](../../../outputs/alkali-mac-training/optimization-v2/reference-catalog/public_residual_reference.csv) 和 [fig4c.csv](../../2026-12-25/alkali_external/fig4c.csv)。[Xyn11 方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC5101721/)和 BSP165 方法补充缓冲体系，BSP165 在 8.5 处有两种可能，记为 `-`。未把反应活性、半衰期、熔解温度当作残余活性。
- [readings.csv](readings.csv) 中 `graph_pct` 由图上纵坐标按零点与 100% 刻度线性换算并取整，`reported_pct` 仅用于 XynR 正文明确报告的 pH 11，`used_pct` 优先采用正文，超过 100% 不截断。例如 E 的图读约 45%，正文 43%，保留两者。[pairs.csv](pairs.csv) 中 `prior_ref` 非空表示命中原表。`axis` 是变化的条件，`fixed_value` 在 pH 轴表示温度（°C），在温度轴表示 pH。时间统一为分钟，差值统一为百分点。图中误差棒未转成统计区间。
- XynR 使用上列原尺寸 JPG。XynA 使用[本机 foods-12-00879-s001.zip](../../../outputs/properties/v22/attachments/PMC9957083_foods-12-00879-s001.zip) 内的 foods-2198984-supplementary.pdf 第 2 页，`pdftoppm` 参数为 `-scale-to 2920 -x 370 -y 240 -W 1350 -H 1150`，记录裁切后的坐标。S1a–d 只读绿色倒三角。其余本机原图为 [Mtx g008.jpg](../../../outputs/properties/v29/figs/fmicb-15-1385329-g008.jpg)、[BaxA g0003.jpg](../../../outputs/properties/v28/figs/fbioe-07-00350-g0003.jpg)、[BglTM g001.jpg](../../../outputs/properties/v8/documents/20261218v8/open/PMC4839689/pone.0154036.g001.jpg) 和 [g002.jpg](../../../outputs/properties/v27/pone.0154036.g002.jpg)。依原图图例对齐同一材料，颜色与符号可能随分图变化。本机 `outputs/` 不随仓库分发，原始文献链接见 [sources.csv](sources.csv)。
