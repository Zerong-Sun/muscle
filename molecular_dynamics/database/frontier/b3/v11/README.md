# B3 第十一轮｜双排除后接触保持改善，几何命中与接触仍未在同段复现

2027-01-01。去掉 n05、p07 后，clasp 在 14 道已公开正题中仅 p05、z06 出现探索几何匹配，均未通过双复验。**新盲题上，clasp 和基线 compact 均确认 0/4、告警 0/3。** clasp 保持目标接触的起步段从 3/384 增到 16/384，但没有一帧匹配目标几何。继续保留 compact。

[覆盖](#coverage) · [入选失败](#selection) · [盲测与复验](#blind) · [开发](#dev) · [隔离和预算](#protocol) · [下一步](#next) · [复算和来源](#replay)

<a id="coverage"></a>
## 去掉两道旧题后还能覆盖多少题

下表只统计正题。几何覆盖按至少一帧探索匹配计题。接触保持要求起步时相对 A 至少有三对变化与 B 一致，且同三对变化保持到末三帧。同段命中还须该起步段内有几何匹配。三个指标均为事后诊断，正式确认沿用[原判据](../v4/PLAN.md#budget)。

| 组别 | 方法 | 探索覆盖 · 帧 | 原始有效命中 / 入选命中 | 保持目标接触 | 同段命中 |
|---|---|---|---|---|---|
| 开发 | compact | 1/6 · 1 | 0 / 0 | 2/576 | 0 |
| 开发 | clasp | 1/6 · 20 | 0 / 0 | 32/576 | 0 |
| 公开迁移 | compact | 0/8 · 0 | 0 / 0 | 7/768 | 0 |
| 公开迁移 | clasp | 1/8 · 1 | 2 / 0 | 10/768 | 0 |
| 独立盲测 | compact | 0/4 · 0 | 0 / 0 | 3/384 | 0 |
| 独立盲测 | clasp | 0/4 · 0 | 0 / 0 | 16/384 | 0 |

[总表](results/2027-01-01/analysis/summary.csv) · [同段逐题表](results/2027-01-01/analysis/same_segment.csv) · [起步去重](results/2027-01-01/analysis/unique.csv)。每题每法 384 个原始候选、48 个入选点、96 次直接从候选起步、2,400 个探索存帧。直接与混合分支共享候选。按题、种子、候选号去重后，盲题保持接触的起点为 11/192 对 2/192，公开迁移两法均为 5/384。不能将共享起点的两次起步当作独立复现。

<a id="selection"></a>
## 有效候选在哪里丢失

- **z07 在原始池命中，未入选。** [种子 31901 的候选 42 和 43](results/2027-01-01/analysis/raw.csv)均合法、核心保持率 100%，到 B 分别为 0.1295 和 0.1231 nm，闭合 4 对和 6 对目标接触。上轮[该题唯一命中](../v10/README.md#blind)只有一对。按 A 重新生成的池与冻结数组一致。[原选择器逐槽复算](results/2027-01-01/analysis/ranks.csv)中，两者在六个代表名额中的最好排名分别为第 5、9，在两个探索名额中最好为第 32、22。都没有成为当轮首选。未追加起步，无法判断入选后能否保持。
- **z06 只有一个续跑帧匹配。** [节点 10 第 2 帧](results/2027-01-01/analysis/lineage.csv)距 A 为 0.1409 nm，只改变两对接触，末三帧变化数降至 1、0、0。q 组四道正题全部没有几何匹配。
- **p05 的两次匹配提名来自同一起点。** 种子 31903 的候选 53 在直接和混合分支都匹配末三帧，但相对目标的共同接触变化为零。[两次复验](results/2027-01-01/dev-clasp/clasp/scores/validation.csv)分别因接触不足、靠近 A 被拒绝。20 个匹配帧含共享轨迹，不能累计成 20 次成功。

<a id="blind"></a>
## 复验较少回到起点，为什么仍未确认

四个[精确 B](results/2027-01-01/blind/clasp/scores/reference_gate.csv)均通过原准入条件。每法 1,536 个原始候选均未进入 0.14 nm 目标半径，入选几何命中无改善。以下为 clasp 的[逐级最小距离](results/2027-01-01/analysis/coverage.csv)，单位 nm。

| 盲题 | 原始池 | 入选 | 探索 | 首要损失 |
|---|---:|---:|---:|---|
| u01 | 0.1409 | 0.1461 | 0.1133 | 102 帧进入半径，其中 21 帧比 A 更接近 B，局部误差比最低 0.687，仍高于 0.60 |
| u04 | 0.1515 | 0.1515 | 0.1430 | 未进入目标半径 |
| u06 | 0.1655 | 0.1800 | 0.1297 | 10 帧进入半径，均未比 A 更接近 B |
| u07 | 0.2872 | 0.3084 | 0.2575 | 原始池和探索覆盖均不足 |

[近目标逐帧核对](results/2027-01-01/analysis/nearby.csv)中，局部误差比为移动残基相对 B 的均方根偏差除以这些位置的 A–B 偏差。[目标闭合保持计数](results/2027-01-01/analysis/contacts.csv)从 21 增至 82 对次。按[复验记录](results/2027-01-01/analysis/rechecks.csv)，盲测正题因靠近 A 被拒的比例从 68/92（73.9%）降到 105/292（36.0%）。两法提名数不同，拒绝绝对数增加。clasp 双复验通过 33/146，均未匹配目标。对照也有 36/94 双复验通过，尚无独立重复告警。稳定的非目标结果仍需防范。

<a id="dev"></a>
## 哪些调整保留了，哪些被淘汰

[生成脚本](design.py)将 64 个候选按局部转轴、片段宽度和转向分组，加入角度扰动。只在生成时加强片段边界两侧有机会闭合的接触，积分期间不加约束。clasp 用 32 组、每组两个候选。四个新变体与 cross、compact 共同回归。bundle 在 r01 告警 2 次，latch 在 p01、p02、r01 合计告警 7 次，均淘汰。brace 和 clasp 都仅覆盖 p05，按预案以接触保持 32 对 23 选定 clasp。[选择表](selection.csv) · [逐题结果](results/2027-01-01/analysis/cases.csv)

<a id="protocol"></a>
## 哪些题未揭盲，预算是否改变

1. [预案 f37576af](https://github.com/Zerong-Sun/muscle/commit/f37576af)从旧目录去掉已筛过的前缀、已用家族。取回[399 份结构](fetch000.csv)，按[原门槛](../v6/PLAN.md)完成 [189 次筛查](screen.csv)。保留上轮未发放的一正一对照，加三正两对照用于正式组。另有一正一对照[密封未发放](reserve.fernet)，已验证可恢复，密钥只在本机忽略目录 p0/private/dynamic-b3-reviewer/2027-01-01-v11。
2. [封存 9752d403](https://github.com/Zerong-Sun/muscle/commit/9752d403)后，[选定方法 14eecf88](https://github.com/Zerong-Sun/muscle/commit/14eecf88)再检查 q、z 组。公开迁移无告警，但未复现同段命中。按本轮预案继续探索性盲测。[方法冻结 eae7c96e](https://github.com/Zerong-Sun/muscle/commit/eae7c96e)后仅发匿名 A，[420 次预测 ed44f8c8](https://github.com/Zerong-Sun/muscle/commit/ed44f8c8)及回执全部冻结后才揭盲。同机分进程隔离，未经第三方认证。[来源重建与排重](results/2027-01-01/analysis/overlap.csv)最大双向 TM 0.49936，最大序列一致率 25.54%，接近阈值的条目保留原判定。[79 题](results/2027-01-01/analysis/exposed.csv)只用于回归。
3. 每题每法五分支、六种子、64 选 6+2，每次 5,120 步。开发 2,340 次，迁移 840 次，盲测 420 次，合计 3,600 次、18,432,000 步。[成本](results/2027-01-01/analysis/costs.csv)合计 679.63 CPU 核秒，墙钟分批相加 829.19 秒，部分并行，不含筛题和判分。盲测 clasp 和 compact 分别 16.39、15.82 CPU 核秒。每次限 0.5 CPU 核秒时两法均完成 840 轮，[等费用判分](results/2027-01-01/analysis/budget.csv)不变。

<a id="next"></a>
## 下一轮先解决什么

采样组两周内在公开题上用起点可见的局部几何信息检验候选分组。固定 64 选 6+2，逐组统计代表排名、闭合保持、局部误差和非目标双复验通过数。用按家族留出检查能否覆盖 p05、z06、z07 以外的新结构。B 只用于事后核查。出现跨题同段复现且旧对照零告警后再送评。

<a id="replay"></a>
## 如何复算

Python 3.11、NumPy 2.4.6、tmtools 0.3.0。已复判[十批预测](results/2027-01-01/replay.txt)。在本目录执行，无需备用组密钥。

```sh
q=$(mktemp -d)/analysis
python replay.py
python audit.py "$q"
for m in summary register joint lineage stability bottleneck; do python "$m.py" "$q"; done
python raw.py "$q/raw.csv"
python verify.py "$q"
diff -r results/2027-01-01/analysis "$q"
```

[预案](PLAN.md) · [来源目录](catalog.csv) · [准入](panel.py) · [选法](select_method.py) · [执行](run.py) · [冻结](blind.py) · [正式题目](exam/cases.csv) · [逐段核查](results/2027-01-01/analysis/joint.csv) · [失败分解](bottleneck.py)
