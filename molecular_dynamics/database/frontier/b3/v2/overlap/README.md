# B3 第二版起点查重，1 题与 A1 同序列且几何相近

2026 年 12 月 29 日，独立评测者用 10 个新起点分别对照 A1 的 12 道发现题和 B3 第一版的 12 道题。**240 对中没有完全相同的坐标，1 对的整链和已观测区段序列都相同。** t09 应在跨 A1 统计时单列，不能把全部 10 题都称为未见序列。B3 第一版三批中未发现整链或已观测序列完全相同的起点。[逐对结果](pairs.csv)

[重复在哪里](#match) · [复算与范围](#audit)

<a id="match"></a>
## 哪一对需要单列

[t09](../heldout/public/t09.npy) 和 A1 的 `A-625c708d1e51d4df` 都有 141 个 Cα，[起点链的公开序列](https://www.rcsb.org/fasta/chain/2HHB.A/download)与 A1 记录逐位一致。按原顺序仅作平移和旋转，整段均方根偏差为 0.028882 nm。各删首尾 3 位后为 0.028934 nm，最大单点偏差 0.086119 nm。后两项满足近同态范围，即均方根偏差至多 0.03 nm、最大偏差小于 0.10 nm。这个结果只说明起点相近，不提供答案是否重复的信息。

其余 239 对输入长度不同，未强行配准，误差留空。整段刚体重复要求等长且配准后最大单点偏差不超过 0.000001 nm。未检验局部嵌套、近同源家族或共同折叠。

<a id="audit"></a>
## 如何只用公开起点复核

在本目录执行 `/usr/bin/python3 -B check.py`。脚本核对 B3 输入文件摘要，按[链序列摘要表](chain_hashes.csv)和 A1 公开序列重算 240 对结果。摘要表中 `first`、`last` 是已观测区段在对应 RCSB 链 FASTA 中的位置，从 1 开始，含两端。仅使用公开起点链的 FASTA。另可用表中来源复核 22 条链，将文件以题号加 `.fasta` 命名，再传 `--fastas 目录`。两种方式均不读取评分器、隐藏坐标或搜索结果。

来源为 [A1 的 split.json](../../../a1/v1/results/2026-12-29/run-01/public/split.json)（只取 `discovery`，排除 6 道路径题）、B3 第一版的 [panel](../../v1/panel/public/)、[replication](../../v1/replication/public/)、[midrange](../../v1/midrange/public/)、[第二版起点](../heldout/public/)及 [RCSB 链来源和检索时间](chain_hashes.csv)。[复算脚本](check.py)
