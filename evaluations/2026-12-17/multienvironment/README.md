# 跨环境评分开发报告：四种模型均未超过零变化基线

2026 年 12 月 17 日，我们用本地 v0.5 数据检验模型能否预测两个蛋白质变体的热转变温度（Tm）差距随 pH 的变化。假定差距不变，平均绝对误差为 **2.002 °C**。表现最好的交互模型误差为 **2.274 °C**。[逐组结果](results.json)显示，删去任一组重新训练，结论都不变。

建议按[研究计划](../../../prd/multienvironment_dry_plan_2026-12-17.md)第 9 节暂停选优，优先核对实验记录。此次只评估了训练分区，未验证新材料。整理日期为 2026 年 12 月 18 日。

**目录**

- [为什么暂缓跨环境选优](#s1)
- [959 个比较来自哪些测量](#s2)
- [酶残活的排序和差值是否可靠](#s3)
- [化学信息能否降低抗体结合变化的误差](#s4)
- [压力数据能说明什么](#s5)
- [建议先补齐哪些证据](#s6)
- [如何复算并解读示例](#s7)
- [原稿与参考资料](#s8)

<a id="s1"></a>

## 为什么暂缓跨环境选优

在低、高两个 pH 下分别计算变体 A 与 B 的 Tm 差距，再用高 pH 的差距减去低 pH 的差距，得到变化量 D。零变化基线始终预测 D 为零。下表列出[开发集结果](results.json)中预测与实测 D 的平均绝对误差（MAE），数值越小越好。

|方法|D 的 MAE（°C）|
|---|---:|
|零变化，亦为加性模型的 D|2.002|
|线性|2.347|
|类别规则|2.274|
|样条|2.429|
|窗口|2.354|
|置换样条|2.515|


样条逐组删除后相比零变化仍多错 0.117–0.613 °C。

**区间与拒判**　内层留组取各组最大绝对误差的经验 90% 分位数向上取整。样条外层覆盖 99.71%，平均宽 74.29 °C，方向可判率 0%。区间不承诺新组覆盖。

**失败案例**　最大失误在 [PMID 1747370](https://pubmed.ncbi.nlm.nih.gov/1747370/) 训练行 488、620、490、623，实测 D 为 +29.0 °C，预测 −11.31 °C，保留供回查。

<a id="s2"></a>

## 959 个比较来自哪些测量

同一亲本、相同测量协议和一对 pH 组成一个面板。两条变体在两个 pH 下各测一次，构成一个四格比较。多个比较可以重复使用同一读数。

按 [40 篇清单](../feasibility/tm_review.csv)逐篇复算。1,882 个同分类比较中 61 个配方或状态不匹配，198 个浓度缺失，664 个保留在验证和测试分区。

仅取训练分区（train） 的 959 个，149 面板、11 组。先把论文编号（PMID）、同源簇或序列相同的记录合并，间接相连的记录也归入同一组，再构造比较。上游簇不能保证骨架独立。全体 959 个的 实验温度字段（exp_temperature） 均为空，批次、扫描和误差未证实，不能标为协议合格。严格集有 181 个同替换异位点比较，开发集仅 16 个。

每次留一个连通组。先在面板内平均，再组内平均，最后组等权。直接拟合 D，岭惩罚 1，无截距。线性模型用残基组成变化乘 pH 差，规则模型按六类残基合并，样条在 5、7 加折点，窗口在线性模型上增加左右各三位的组成差。置换为每次拟合打乱训练 D 一次，仅作诊断。

[麦芽糖结合蛋白摘要](https://pubmed.ncbi.nlm.nih.gov/14635128/)只能核实替换背景，未据 CGH-10 名称补浓度。[泛素摘要](https://pubmed.ncbi.nlm.nih.gov/15515183/)对应的 550 个比较仍算一个组。[溶菌酶](https://pmc.ncbi.nlm.nih.gov/articles/PMC3318136/)有多 pH 测量，未取得经核对的完整四格。上述核查不等于 40 篇全文复核。

<a id="s3"></a>

## 酶残活的排序和差值是否可靠

[碱后残活](../../2026-12-16/training.md)有 62 行、5 组，碱热残活有 25 行、2 组。[本轮结果](results.json)显示，碱后排序方向有一定区分度，但对差距大小的估计仍不够精确。

沿用[原训练器](../../../properties/train.py)，每次留出一个严格组，各项研究权重相同。碱后交互加排序的一致率 76.9%，差值区间误差 31.90 个百分点，工况基线 32.10，去排序为 31.84。

内层按组最大越界距离校准，组等权区间与观测相交率 97.14%，平均宽 169.38 个百分点。碱热仅两组，无法嵌套校准，差值误差 17.95，工况基线 17.92。没有可联合的酶化学、单体和 分子动力学（MD）记录。

[脂肪酶图 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC4287003/)的四轮残活约为 35% 和 15%，未证实质谱同分样，不并入碱后任务。

<a id="s4"></a>

## 化学信息能否降低抗体结合变化的误差

保留工况直接预测路径后，加入化学或物理信息的模型均未超过训练均值基线。[原先的探索分析](../feasibility/README.md)仅用预测的化学变化推断功能，不能直接套用其结论。

N30 指抗体第 30 位天冬酰胺的脱酰胺读数。SEC 指体积排阻色谱测得的高分子组分。交叉拟合时，每个训练样品的辅助预测都来自未使用该样品的模型。

其余抗体来源只有样品标签、工况或批次关联，故继续使用[同一材料](../feasibility/README.md)的 32 对，固定 N30 与 SEC。只用训练折内按 pH 变化交叉拟合的辅助预测，第二阶段保留直接工况输入。表内为结合变化 MAE，单位为百分点。

|输入|留出一种 pH 变化|留出一种设计|
|---|---:|---:|
|训练均值|8.73|8.22|
|工况|13.67|12.03|
|工况二次项及交互|13.37|127.96|
|加 N30|13.33|10.76|
|加 SEC|12.14|11.07|
|两者|12.04|10.54|
|两者训练内打乱一次|16.62|11.02|

直接路径下没有复现旧版仅用 N30 代理时相对均值的优势。二次模型留出严苛处理设计（harsh）时误差达 246.77 个百分点，未事后截断。不能推断跨材料收益。

<a id="s5"></a>

## 压力数据能说明什么

[RNase A 原表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC2373970/)的[转录表](rnase.csv)分列天然与重组野生型（WT）、两个谱带和两个单位。只比较 10 个变体的 45 对，压力两谱带有 3 对方向不同，热扫描有 2 对，酰胺带跨轴有 4 对。缓冲条件不同，单亲本描述不能解释为卸压后功能或模型验证。

<a id="s6"></a>

## 建议先补齐哪些证据

建议先由数据整理人员核对 40 篇来源的构建体、缓冲配方、扫描条件、误差与批次。完成后由评估人员复算可用组数，建模人员再按相同分组重跑基线。具体人员和日期待定。只有在独立材料上通过预设标准，才考虑前瞻验证。

尚缺逐篇协议准入、独立材料、匹配结构与轨迹、完整功能候选池及用途门槛和预算。未完成单点与差值联合损失、冻结语言模型和结构对照、新工况双留出、偏好概率、通用功能评分、MD 消融和 A–D 同预算选优。尚未设定最小实用改善量 δ 或筛选名额 k，没有启动新 MD、候选生成、前瞻或湿实验。

<a id="s7"></a>

## 如何复算并解读示例

[实现代码](../../../properties/multienvironment.py)和[测试文件](../../../tests/test_multienvironment.py)可从仓库根目录运行。

仓库根目录使用 Python 3.11 和 [properties/requirements.txt](../../../properties/requirements.txt)。输入为[本地 v0.5](../triplets/README.md)，窗口对照另读 v4/raw/data/subsets/mutation_tm/train.parquet。数据库、训练序列和压力表均校验 SHA-256。缺少训练序列时跳过窗口，并在汇总注明。原始行和模型仅留本地。

```bash
d=evaluations/2026-12-17/multienvironment
.venv/bin/python -m properties.multienvironment
.venv/bin/python -m properties.multienvironment --compare "$d/example.json"
.venv/bin/python -m pytest tests/test_multienvironment.py
```

输出目录为 `outputs/properties/multienvironment`。

inventory.json 含四格、来源和去向，rows 依次为低 pH 的 A、B 和高 pH 的 A、B 在对应分区 parquet 的零起始行号。sources.json 按 PMID 汇总。

heldout.json 含训练视图、面板、留出组、两个实测差距、D 和各模型的预测及半宽。model.json 存开发用样条系数与校准半宽。酶文件按任务、模式和排序权重分开，含留组预测、差值误差和全量模型。chemistry.json 存样品对和预测。summary.json 可与本目录 results.json 对照。

seconds.json 记录阶段墙钟时间，本机一次 Tm 约 0.47 秒、酶 1.15 秒、抗体 0.01 秒，不含启动和数据库验哈希。没有外部推理或模拟费用数据。

[示例](example.json)的 ma 和 mb 各为原残基、替换残基、从 1 起算的位置，lo 和 hi 为两个 pH。仅适用于同亲本、同协议单替换差距变化。调用方须核实亲本和协议，接口不能验证构建体。位置只用于窗口对照。全训练集样条示例返回 −0.96 °C，经验区间 [−13.74, 11.82]，跨零拒判。D 表示高 pH 的 A−B 减低 pH 的 A−B，不能据此确定任一条件的赢家。接口在训练 pH 范围 2.0–10.4 外、条件倒序或特征无法区分时拒判。示例使用训练记录，性能以留组预测为准。

<a id="s8"></a>

## 原稿与参考资料

[2026 年 12 月 17 日开发报告原稿](report_2026-12-17.original.md)

- [逐组结果（results.json）](results.json)
- [研究计划（multienvironment_dry_plan_2026-12-17.md）](../../../prd/multienvironment_dry_plan_2026-12-17.md)
- [PMID 1747370](https://pubmed.ncbi.nlm.nih.gov/1747370/)
- [40 篇清单（tm_review.csv）](../feasibility/tm_review.csv)
- [麦芽糖结合蛋白摘要](https://pubmed.ncbi.nlm.nih.gov/14635128/)
- [泛素摘要](https://pubmed.ncbi.nlm.nih.gov/15515183/)
- [溶菌酶](https://pmc.ncbi.nlm.nih.gov/articles/PMC3318136/)
- [碱后残活（training.md）](../../2026-12-16/training.md)
- [原训练器（train.py）](../../../properties/train.py)
- [脂肪酶图 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC4287003/)
- [原先的探索分析（README.md）](../feasibility/README.md)
- [RNase A 原表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC2373970/)
- [转录表（rnase.csv）](rnase.csv)
- [实现代码（multienvironment.py）](../../../properties/multienvironment.py)
- [测试文件（test_multienvironment.py）](../../../tests/test_multienvironment.py)
- [properties/requirements.txt（requirements.txt）](../../../properties/requirements.txt)
- [本地 v0.5（README.md）](../triplets/README.md)
- [示例（example.json）](example.json)
