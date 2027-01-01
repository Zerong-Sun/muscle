# B3 第十三轮｜位移覆盖恢复，独立盲测出现对照告警，淘汰 hinge

2027-01-01。只给起点 A 搜索隐藏构象 B。**hinge 在四道新正题生成的 1,536 个候选中有 1,524 个有效且距 A 至少 0.15 nm，但正题确认 0/4，对照告警 1/3。** compact 确认 0/4、告警 0/3，继续作为基线。新法在公开留出组改善了目标接触保持，仍未把几何命中和接触保持放在同一段上。原验收未通过。

[家族留出](#coverage) · [局部几何](#geometry) · [告警追溯](#alert) · [题源与预算](#protocol) · [下一步](#next) · [复算与来源](#replay)

<a id="coverage"></a>
## 位移恢复后，哪些改进跨家族成立

[开发与公开留出组](split.csv)按完整 CATH 同源超家族隔离，历史对照 a05 沿用 PGK 标记。两组都去掉 n05、p07。开发 9 正 7 对照，选法后运行的留出组 13 正 12 对照。旧题历史已知，独立盲测单列。下表仅统计正题。

| 组别和方法 | 有效且离 A 达标的原始候选 | 起步匹配三对 / 首帧保住 / 末三帧保住 / 两者均保住 | 两者均保住的家族 | 有探索几何命中的家族 |
|---|---|---|---|---|
| 开发 focus | 55/3,456 | 84 / 37 / 4 / 4 | 3/9 | 0/9 |
| 开发 hinge | 3,453/3,456 | 126 / 91 / 36 / 36 | 5/9 | 1/9 |
| 留出 compact | 4,886/4,992 | 196 / 112 / 14 / 8 | 3/13 | 0/13 |
| 留出 hinge | 4,866/4,992 | 184 / 107 / 27 / 25 | 8/13 | 0/13 |
| 盲测 compact | 1,525/1,536 | 20 / 17 / 4 / 4 | 1/4 | 0/4 |
| 盲测 hinge | 1,524/1,536 | 20 / 9 / 2 / 2 | 1/4 | 0/4 |

[逐家族数据](results/2027-01-01/analysis/families.csv) · [位移与首帧](results/2027-01-01/analysis/departure.csv) · [同段命中](results/2027-01-01/analysis/same_segment.csv)。0.15 nm 是正式末三帧要求，在原始候选上仅作诊断。目标变化指相对 A 打开或闭合、与 B 一致的残基对。“两者均保住”要求起步、首帧和末三帧保持同三对。每题每法 96 次候选起步，三个组分别为 864、1,248、384 次。

留出组的首帧保持数没有超过基线，优势在后续保持。新题中优势消失。hinge 在 y02 的两次保持来自同一个共享起点，y03 起步匹配 18 次，首帧剩 7 次，末三帧归零。y05、y07 从起步就没有三对目标变化。直接和混合分支共享候选，按题、种子、候选号[去重](results/2027-01-01/analysis/unique.csv)，盲测末三帧为 hinge 1/192、compact 3/192。不能把两分支算作独立重现。

<a id="geometry"></a>
## 为什么局部误差和目标保持仍然分离

[生成脚本](design.py)沿用 clasp 的局部转动，在原 32 次几何修正中分四次校正位移，目标区间 0.158–0.189 nm。scale 只做幅度校正，flank 再平滑相邻位移，hinge 额外提高运动片段边界可闭合接触的权重。生成只看 A，不读取 B。六法开发回归均未告警，三个新变体均只在 p05 出现探索命中，没有同段成功。按[预先排序](PLAN.md)，首帧和末三帧均保持的次数为 31、35、36，故选 hinge。[选法表](selection.csv)

- p05 的 11 帧命中来自五段，均因末段太靠近 A 被拒。移动残基最低误差比从 focus 的 0.632 降至 0.545，过 0.60 门槛。但 u01 从 0.629 升至 0.684，满足进入 B 半径且更近 B 的帧数从 2 增至 16。z06 最低为 0.647。[逐段损失](results/2027-01-01/analysis/loss.csv) · [逐帧记录](results/2027-01-01/analysis/lineage.csv)
- z07 的 42 号候选在 hinge 下几何仍合格，匹配闭合从 focus 的 3 对降至 2 对，在第一个探索名额从第 1 降到第 44，未入选。43 号距 B 为 0.1480 nm，超过 0.14 nm。[排名](results/2027-01-01/analysis/ranks.csv) · [原始候选](results/2027-01-01/analysis/raw.csv)
- 新正题每法有 9,600 帧探索记录。hinge 只有 y03 两帧进入 B 半径，距 A 更近，局部误差比 0.773、0.800。compact 无帧进入。hinge 由起步的 378/384 段距离达标降至首帧 353/384、末三帧 133/384。compact 对应 378、354、178 段。[近目标帧](results/2027-01-01/analysis/nearby.csv)

<a id="alert"></a>
## 为什么双复验通过更多仍然淘汰

新正题中，hinge 提名 97 次、双复验通过 31 次，compact 分别为 86、2 次。没有一条匹配目标。[复验统计](results/2027-01-01/analysis/rechecks.csv)显示，局部稳定不能用于判定发现了 B。

**对照 y01 触发六次运行级告警，按题只算一题。** 直接与混合分支各三次，共四个种子。14 条[告警提名](results/2027-01-01/analysis/alerts.csv)均满足双复验与另一根重现。按种子及最早见证的无序候选对去重为五组。各提名与见证起点相距 0.0758–0.0930 nm，末三帧共同保留 6–16 对变化。13 条提名的末三帧相对 A 均方位移最大值落在链内第 8 位。提示不同根可能集中于同一局部运动。这个解释来自揭盲后分析，原告警完整计入，未改判或替换题目。

<a id="protocol"></a>
## 题目如何补齐，预算和揭盲怎样核对

1. [预案 6d74b2de](https://github.com/Zerong-Sun/muscle/commit/6d74b2de)沿用[原准入条件](../v6/PLAN.md)。从[剩余 121 份结构](fetch000.csv)作 [242 次筛查](initial.csv)，两正两对照加上上轮已密封的一正一对照。复查 [CATH 每日分类](https://www.cathdb.info/wiki?id=data%3Aindex)后，[两条余项](daily.txt)因链长排除。
2. [补查登记 1402271d](https://github.com/Zerong-Sun/muscle/commit/1402271d)后按[补查方案](EXTRA.md)取回 [185 份结构](fetch-extra.csv)，[186 次检查](screen.csv)补入两正一对照。前六份起点摘要悉数保留。新增正式题 y02 取自含合成组分的条目，只用 [1HV2 的酵母 A 链](exam/sealed/1HV2.pdb)，B 链不参与。此处评测核磁结构差异，不提供动力学标签。最终[正式组](exam/cases.csv)四正三对照，另有[一正一对照密封未发放](reserve.fernet)，恢复检查通过，密钥仅在本机忽略目录 p0/private/dynamic-b3-reviewer/2027-01-01-v13。
3. [开发选法 5ac726ce](https://github.com/Zerong-Sun/muscle/commit/5ac726ce)先于公开留出结果。留出对照无告警。[封题 d4573166](https://github.com/Zerong-Sun/muscle/commit/d4573166)、[冻结方法 ae86f036](https://github.com/Zerong-Sun/muscle/commit/ae86f036)后只发匿名 A，[420 次预测和回执 554df759](https://github.com/Zerong-Sun/muscle/commit/554df759)提交后揭盲。同机分进程，未经外部第三方认证。[结构和序列排重](results/2027-01-01/analysis/overlap.csv)最大双向 TM 相似度 0.49175，最大序列一致率 25%。[93 道已公开题](results/2027-01-01/analysis/exposed.csv)仅限回归。
4. [原预算与判据](../v4/PLAN.md#budget)不变。每题每法五分支六种子，64 选 6+2，每次 5,120 步、四轮，每轮最多两处提名。开发 2,880 次、留出 1,500 次、盲测 420 次，共 4,800 次、24,576,000 步。[批次成本](results/2027-01-01/analysis/costs.csv)合计 773.72 CPU 核秒，分批墙钟相加 813.83 秒，部分并行，不含筛题和判分。盲测 hinge 和 compact 分别 18.92、18.09 CPU 核秒。按每次 0.5 CPU 核秒[等费用复核](results/2027-01-01/analysis/budget.csv)，两法均完成 840 轮，告警和确认结论不变。

<a id="next"></a>
## 下一轮怎样验证局部重复造成的误报

采样组两周内在公开题上对照同幅度、不同局部方向的候选，按家族统计入选起点间距、主运动位置重叠、首帧和末三帧目标保持及误报。只允许调整由 A 生成候选的方式，不能按 y01 或残基编号写特例。保持原选择器和独立根定义。公开组跨题同段复现且零告警后再动用备用题。正式晋级仍需独立正题全链确认且对照零告警。

<a id="replay"></a>
## 如何复算

Python 3.11、NumPy 2.4.6、tmtools 0.3.0。[十批冻结预测](results/2027-01-01/replay.txt)重新判分一致，21 张分析表从空目录重算一致。无需备用组密钥。

```sh
q=$(mktemp -d)/analysis
python replay.py
python audit.py "$q"
for m in summary register joint lineage stability bottleneck amplitude failures; do python "$m.py" "$q"; done
python raw.py "$q/raw.csv"
python verify.py "$q"
diff -r results/2027-01-01/analysis "$q"
```

[PLAN.md](PLAN.md) · [EXTRA.md](EXTRA.md) · [首批筛查代码](https://github.com/Zerong-Sun/muscle/blob/6d74b2de/molecular_dynamics/database/frontier/b3/v13/panel.py) · [panel.py](panel.py) · [select_method.py](select_method.py) · [blind.py](blind.py) · [summary.csv](results/2027-01-01/analysis/summary.csv) · [failures.py](failures.py) · [verify.py](verify.py)
