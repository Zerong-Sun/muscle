# 用木聚糖酶的历史预测复核跨库评分

2026 年 12 月 21 日复核了 3 篇木聚糖酶研究中的 17 项观测。7 种历史方法共提供 119 条预测，每种方法可以评价同一批 44 个样品对。[汇总表](../tables/xylanase_summary.csv)中的普通一致率、加权一致率与平均损失经独立复算一致。这项检查验证了统计方法能在另一种数据表和终点上复用。它没有检验耐碱预测能力，也没有重新训练模型。

[本地复算](#run) · [数据和匿名编号](#data) · [结果解读](#results) · [来源与许可](#sources)

<a id="run"></a>

## 如何在本地复算

在本目录运行 [extract.py](extract.py) 和 [score.py](../score.py)，只需 Python 标准库。通用写法为 `python3 extract.py INPUT.csv OUTPUT.csv`。其中输入必须是下方注明版本的本地文件。项目完整检出的示例如下。

```sh
python3 extract.py ../../../2026-12-19/v10/predictions.csv xylanase.csv
python3 -B ../score.py xylanase.csv result
```

脚本只读输入，不联网。提取时按原文件字节核对 SHA-256，换行符改变也会触发拒绝。已有同名输出文件须与待写内容逐字节一致。`result` 必须是新目录。生成的 `xylanase.csv` 仅供本地复算。可将 `result/summary.csv` 和 `result/sources.csv` 与[汇总表](../tables/xylanase_summary.csv)和[分来源表](../tables/xylanase_sources.csv)核对。

| 文件 | SHA-256 |
|---|---|
| [predictions.csv](https://github.com/Zerong-Sun/muscle/blob/a3add551f1929ffd9150dfcf9de39a22b541e2ed/evaluations/2026-12-19/v10/predictions.csv) | `477079de8d842a846a7ba1dc54a3164b68df9e7986d7112fdf0ac00f1afeaa4b` |
| `xylanase.csv` | `593475081516b054b8480b25056cefe3bec109dc9166bd68fc3e26fdaa0ed46b` |

<a id="data"></a>

## 如何识别一项观测

依据历史[分组表 groups.csv](https://github.com/Zerong-Sun/muscle/blob/a3add551f1929ffd9150dfcf9de39a22b541e2ed/evaluations/2026-12-19/v10/groups.csv)，仅提取下列三篇论文按关联来源整组留出的预测，即 `scheme=source`。每篇有一个可比组。三篇属于同一酶类别，不能据此推断跨类别效果。

- `source` 保留论文的 PubMed Central 编号。每篇内按首次出现顺序给 `panel` 和 `item` 重新编号。须合用 `source, panel, item` 识别一次观测。原样品名不写入新表，公开文献和数值仍可能允许回查。
- `endpoint=log_half_life_ratio`，`unit=ln`。按[原评测说明 README.md](https://github.com/Zerong-Sun/muscle/blob/a3add551f1929ffd9150dfcf9de39a22b541e2ed/evaluations/2026-12-19/v10/README.md)，终点是同条件下样品活性半衰期与参照活性半衰期之比的自然对数。正值代表样品半衰期较长。
- `method` 沿用历史方法名。`observed` 和 `predicted` 保留原始数字精度。每项观测对应 7 个预测，重复记录的观测只计一次。

<a id="results"></a>

## 如何解读两种汇总

各篇内穷举配对，共 45 对。排除 1 对实测相等的样品。其余每对按预测方向判分，正确得 1 分，预测相等得 0.5 分，反向得 0 分。普通一致率取平均分，加权一致率按实测差值绝对值加权。平均损失为每对实测绝对差乘以该对扣分后取均值。此处未给实测误差或预测并列设置额外阈值。

| 汇总范围 | 历史方法组 | 普通一致率 | 加权一致率 | 平均损失（ln） |
|---|---|---:|---:|---:|
| 三来源等权 | 四种组内排序相同的方法 | 92.50% | 95.77% | 0.01225 |
| 合并 44 对 | 同上 | 89.77% | 98.65% | 0.01670 |
| 三来源等权 | 三种组内常量方法 | 50.00% | 50.00% | 0.81585 |
| 合并 44 对 | 同上 | 50.00% | 50.00% | 0.61730 |

据[分来源结果](../tables/xylanase_sources.csv)，`linear_lad`、`log_lad`、`tm_linear`、`tm_median` 的反向与并列均出现在第一篇。第二篇的 21 对全部判对，且实测总差距较大，因此合并后的加权一致率更高。`mean`、`median` 和 `no_change` 在组内对全部样品给出相同预测，均得半分。

三来源等权先在每篇内计算指标，再对三篇取平均。合并时仍只在各篇内配对。样品被重复用于比较，44 对共享 17 项观测。排序一致也无法说明数值误差相同。

<a id="sources"></a>

## 原始研究与许可

下表依据论文署名和许可声明整理。文献许可适用于各自原文。历史预测及其汇编的使用还应核对项目中的相应许可。此处仅筛选已有预测、替换样品标识并重新汇总指标。

| 原始研究 | 论文编号 | 观测数 | 可比对数 | 文献许可 |
|---|---|---:|---:|---|
| [Song 等，2012，Biotechnology for Biofuels](https://doi.org/10.1186/1754-6834-5-3) | [PMC3299623](https://pmc.ncbi.nlm.nih.gov/articles/PMC3299623/) | 7 | 20 | [CC BY 2.0](https://creativecommons.org/licenses/by/2.0/) |
| [Zhang 等，2014，PLOS ONE](https://doi.org/10.1371/journal.pone.0087632) | [PMC3907472](https://pmc.ncbi.nlm.nih.gov/articles/PMC3907472/) | 7 | 21 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| [Xiong 等，2019，BMC Biotechnology](https://doi.org/10.1186/s12896-019-0541-7) | [PMC6659274](https://pmc.ncbi.nlm.nih.gov/articles/PMC6659274/) | 3 | 3 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
