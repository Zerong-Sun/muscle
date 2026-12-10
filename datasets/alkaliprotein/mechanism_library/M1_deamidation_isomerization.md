# M1 Deamidation / isomerization

代码 [m1_deamidation.py](../mechanisms/m1_deamidation.py) · 声明 [m1_deamidation.json](../validation/mechanisms/m1_deamidation.json) · 文献见 [文库说明](README.md#m1-deamidation--isomerization)

每个 Asn、Gln、Asp 残基打一个分。分数直接来自现有碱敏分：Asn 用 Robinson 五肽半衰期，Asp 借相同邻居的 Asn 表排序，Gln 在该排序上再放慢 10 倍。后两条是标出的假设，不是实测表。有坐标时，再乘 Sydow 几何因子和 Robinson 螺旋、氢键保护。蛋白分是全部残基分的平均值。

| 可计算 | 依据 | `label_type` |
| --- | --- | --- |
| Asn 五肽半衰期 | Robinson 2001、2004，pH 7.4、37 °C | `derived_half_life`；未实测的排列为 `interpolated_peptide` |
| 螺旋位置 S1–S3、氢键 S6–S8 | Robinson 2001 原文定义，从坐标读取 | 系数为发表值 |
| 适用 pH | Patel 1990 第 II 篇：pH 5–12 走琥珀酰亚胺路径 | `direct_measurement` |

工况 pH 低于 5 时，位点记为 `outside_published_regime`，分数退回慢侧底线：酸性侧改走侧链直接水解，五肽排序不再适用。高于 12 时这条碱催化路径不会停下，分数照算，状态记为 `extrapolated_above_measured_ph`。0.5 M NaOH 柱清洗落在这一档。工况没写 pH 时照常计分，状态记为 `exposure_unspecified`，因为五肽半衰期本来就是在 pH 7.4 测的；M2–M4 中依赖 pH 门槛的规则这时都不计分。

不可计算：S4、S5、S9–S12 需要人工判断，不补零。NGOME 与 DeamiDATE 没有可复算的系数。Geiger 1987 的分步半衰期（脱酰胺 1.4 天、琥珀酰亚胺水解 2.3 小时、消旋 19.5 小时）只作对照，不进分数。

Sydow 2014 和 NGOME 2015 的位点表只做方向核对。前者只收录有修饰的位点，后者只有二分类标签，都不用来拟合系数。

Sydow 核对结果（pH 6、40 °C、14 天，两侧补 Gly 后只看序列分）：17 个 Asn 位点的 Spearman ρ = −0.31，15 个 Asp 位点 ρ = +0.39。这些位点本来都已有修饰，序列分只能区分 NG、NS、NT 这几档，分不出档内高低；Sydow 的结论也是结构决定档内差异。NGOME 表只有 UniProt 编号，没有序列，仓库里不联网时算不了，记为未核对。
