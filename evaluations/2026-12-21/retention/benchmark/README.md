# 耐碱评分的历史统计重评

在 2026 年 12 月 20 日历史验收的相同配对上，按实测差距计权。七个来源等权时，固定参数得分最高。合并全部比较后，四项等权得分最高。两种口径的平均损失差都只有约 0.12 个百分点。保留两个口径，不据此替换现有基准。

[浏览页面](index.html) · [打印版](review.pdf) · [判据](criteria.md) · [如何复算](#如何复算) · [指标定义](#指标定义) · [两类不确定性](#两类不确定性) · [证据边界](#证据边界)

## 如何复算

解压完整目录后运行以下两条命令。仅用 Python 3.10 及以上标准库，程序只读，不联网。

```sh
python3 -B rescore.py
python3 -B test_rescore.py
```

[复算程序](rescore.py) 从 [sums.csv](evidence/sums.csv) 等匿名分组表复算结果，再与输出表逐项核对。[测试](test_rescore.py) 检查小差距、全并列、零分母、重复配对、界值、异常输入、损失恒等式及重抽样边界。摘要见 [checks.json](checks.json)。程序不接受序列，不生成候选，不重新估计模型参数。

本轮在本地按上轮脚本和输入摘要回放了历史评估。先核对三种方法、七份外部资料与两次整研究留出，共 27 组排对、预测并列和排反次数，再核对每个来源十档差距的分母。归档只提供汇总后的统计复算，不含逐对预测和拟合参数。原始记录与运行脚本仍在原项目目录，原件路径和摘要见 [provenance.csv](evidence/provenance.csv)。

## 指标定义

每个来源中只比较同一指标、同一工况的两条观测。令 g 为实际保留率相差的绝对值，单位为百分点。记 C、T、W 为排对、并列和排反的次数，N 为三者之和。G 表示全部 g 之和，G_C、G_T 和 G_W 表示三类各自的差距总和。实测相同的配对沿用原规则排除。

| 指标 | 计算方式 | 解读 |
|---|---|---|
| ordinary | (C + 0.5 × T) / N | 每次比较权重相同 |
| weighted | (G_C + 0.5 × G_T) / G | 每次比较的权重与实测差距成正比 |
| loss | (G_W + 0.5 × G_T) / N | 每次选择平均损失的实测百分点，含正确选择 |
| reversed、tie_rate | W / N、T / N | 明确排反和预测并列分别报告 |
| choice_rate | (C + W) / N | 方法能分出高低的比例 |
| decided_error、decided_loss | W / (C + W)、G_W / (C + W) | 仅在给出方向时评价 |
| cap5、cap10 | g 的权重最多记 5 或 10 点 | 检查少数大差距对加权分的影响 |
| unique_* | 每次权重再除以同一登记配对原始出现次数 | 原始重复次数固定，筛选后不会重新分配 |
| excess_loss | 各次超过界值的差距部分按损失计分，再除以原始比较总数 | 比较不同容许差距下的超额损失，不代表真实误差 |
| pair_coverage、gap_coverage | 保留比较次数或差距总量除以全部原值 | 两项均按全部比较合并核算 |

并列半损失表示必须二选一且随机选一方的期望损失。仅在给出方向时评价的指标不能与全样本损失直接对比。分母为零时保留空白，例如简单计数在一个来源全部并列，因此无完整的七来源等权明确选择损失。缺测不能填成并列。

- [overview.csv](data/overview.csv) 的 source_mean 先逐来源计算再平均。all_pairs 先合并同类计数和差距总和再计算。applicant_mean 对原始申请人组合先组内文献等权、再组间等权。普通和加权一致率用 0 到 1 表示。
- [margins.csv](data/margins.csv) 与 [sources.csv](data/sources.csv) 严格保留 g 大于界值的比较。界值为 10 时，US20180105560A1 没有剩余比较，same_sources_original 仅用其余六份来源的零界值结果作参照。七来源等权时，小差距的总权重为各来源内该档权重占比的平均值。
- [transfer.csv](data/transfer.csv) 单列 CH1 和触珠蛋白参考数据的交叉检验。transfer 只采用另一研究的历史校准，不是七来源的 fixed。Protein G 无相应历史预测配对，未计分。
- [agreement.csv](data/agreement.csv) 以三法均明确给出同一方向作描述性分组，按对合并评价固定参数。六个来源贡献了这样的记录。该子集原本就可能较容易，不能用其成绩代替全样本表现。
- [replay_check.csv](evidence/replay_check.csv) 对照历史排对、并列和排反次数。[archive_sources.csv](evidence/archive_sources.csv) 和 [archive_coverage.csv](evidence/archive_coverage.csv) 保存旧计分与界值分母。[archive_margins.csv](evidence/archive_margins.csv) 保存跨工况互换记录汇总。

## 两类不确定性

[intervals.csv](data/intervals.csv) 比较固定参数与两种基准。对七个来源整体有放回抽取七次，同一来源的三种方法始终成对保留。按多重集排列次数加权，等价于枚举 823,543 种有序组合，采用经验分布左逆分位数。得分差以百分点报告，损失列为基准损失减固定参数损失，正值有利于固定参数。逐个省略结果见 [leave_one.csv](data/leave_one.csv)。七个来源不保证独立，区间仅作探索。参考 [整组重抽方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC5965657/)。

[reading_error.csv](data/reading_error.csv) 给出不同假设下的读数敏感性。固定原来的比较集合和方法方向，允许每条实测值单独偏移最多 e 个百分点，不另加截断。同一条读数在所有配对中同步移动。两条读数的有符号差为 d，预测方向 s 取 1、0、−1。单次损失为 (|d| − s × d) / 2，方法间损失相减时绝对值项抵消。故平均损失差是读数的线性组合。将每条读数在所有比较中的系数先相加再取绝对值，求和得到 [loss_sensitivity.csv](evidence/loss_sensitivity.csv) 的 l1。来源内最坏偏移半径为 e × l1 / N，来源等权时再对半径取平均。对上下界分别取到端点的情景已经回放核对。同一工况整体平移不会改变差值。

这项分析没有假设误差服从某种概率分布，也没有将偏移上限解释为实测噪声。工况不同的复测不等于同条件的独立重复。数据中 255 条外部观测的批次均未注明。参考 [NIST Technical Note 2106，第 30 页](https://nvlpubs.nist.gov/nistpubs/TechnicalNotes/NIST.TN.2106.pdf#page=30)。

## 证据边界

保留率是不同测定的读数，换算成百分点可以作描述性对照，不能直接解释为商业价值或分子改造效果。加权能降低小差距对评价的影响，无法证明原始实验或未来预测的误差已经降低。六个主要区间和十档视图经独立复算。历史评分、当前重评和证据不足均分开保留。
