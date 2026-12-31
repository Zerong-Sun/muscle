# B3 第十轮｜去掉 n05 后仅 p07 同段命中，跨题复核和独立盲测均未复现

2027-01-01。新方法 cross 在公开题 p07 的一次起步中保住四对目标接触并有两帧几何命中，但双复验均回到起点附近。**独立盲测 cross 和 compact 均确认 0/4、告警 0/3。** 新题上原始池首次出现一个几何匹配，未入选。暂不替换 compact。

[同段命中](#joint) · [跨题覆盖](#coverage) · [独立盲测](#blind) · [开发和误报](#dev) · [封存与预算](#protocol) · [下一轮](#next) · [复算与来源](#replay)

<a id="joint"></a>
## p07 的同段命中为何未通过

按[预案](PLAN.md)，从入选候选直接起步时，至少三对相对 A 的接触变化也出现在目标 B 中，同样的三对变化都要持续至末三帧。该段还须至少一帧匹配隐藏几何。这是事后诊断，正式确认仍按[原判据](../v4/PLAN.md#budget)。接触变化沿用 0.77–0.83 nm 缓冲带。分支会共享候选，起步次数不能当作独立样本。

[逐帧记录](results/2027-01-01/analysis/lineage.csv)显示，p07 种子 31906 直接分支、节点 18 从候选 22 出发。按链内位置从 1 起算，14–46、14–47、15–46、16–47 四对目标变化保留到末三帧。下表中局部误差比为移动残基到 B 的均方根偏差除以这些残基的 A–B 偏差，要求不高于 0.60。

| 存帧 | 到 A（nm） | 到 B（nm） | 局部误差比 | 几何判定 |
|---|---:|---:|---:|---|
| 3 | 0.1568 | 0.1080 | 0.645 | 局部误差过大 |
| 4 | 0.1511 | 0.0963 | 0.555 | 匹配 |
| 5 | 0.1517 | 0.0969 | 0.546 | 匹配 |

起步段通过公开门槛并获提名。末三帧没有连续匹配，[节点 20 和 21 两次复验](results/2027-01-01/dev-cross/cross/scores/validation.csv)又都因接近 A 被拒绝。续跑节点 26 和复验中零星出现的匹配不能跨段拼接。

<a id="coverage"></a>
## 去掉 n05 后能否覆盖其他题

开发集为上轮十五道回归题去掉 n05。选定方法后，另用上轮已公开的 q 组检查迁移。q 组与开发组均不算新盲题。下面只统计正题。每题每法 384 个原始候选、48 个入选点、96 次直接从候选起步及 2,400 个探索存帧。[总表](results/2027-01-01/analysis/summary.csv) · [同段逐题表](results/2027-01-01/analysis/same_segment.csv)

| 组别和方法 | 原始有效命中 / 入选命中 | 有几何命中的题数 | 匹配帧 | 保住至少三对目标变化 | 同段命中 |
|---|---:|---:|---:|---:|---:|
| 开发 compact | 0 / 0 | 1/7 | 1 | 12/672 | 0 |
| 开发 cross | 2 / 0 | 2/7 | 12 | 26/672 | 1 |
| q 组 compact | 0 / 0 | 0/4 | 0 | 7/384 | 0 |
| q 组 cross | 0 / 0 | 0/4 | 0 | 4/384 | 0 |
| 新盲题 compact | 0 / 0 | 0/4 | 0 | 0/384 | 0 |
| 新盲题 cross | 1 / 0 | 1/4 | 2 | 0/384 | 0 |

cross 在十一道公开正题中仅 p05 和 p07 出现探索几何匹配，分别 8 帧、4 帧。p05 的两次原始匹配都只改变了一对与 B 一致的接触，未入选。q 组没有复现 p07 的同段结果。已知题上的改善不能外推至其他题。

<a id="blind"></a>
## 新盲题的损失分别发生在哪一步

四个[精确 B 均通过准入](results/2027-01-01/blind/cross/scores/reference_gate.csv)。下表为 cross 按去两端各三位后刚体配准的最近距离，单位 nm。[逐级覆盖](results/2027-01-01/analysis/coverage.csv) · [题源和链](exam/cases.csv)

| 正题 | 原始池 | 入选 | 探索 | 失败原因 |
|---|---:|---:|---:|---|
| z04 · 2DY8 | 0.1954 | 0.2282 | 0.1903 | 全程未进 0.14 nm 半径 |
| z05 · 2JUN | 0.1777 | 0.2049 | 0.1605 | 全程未进半径 |
| z06 · 1HYJ | 0.1447 | 0.1618 | 0.1051 | 两帧匹配，但接近 A，目标接触未保留 |
| z07 · 2EXG | 0.1389 | 0.1547 | 0.1450 | 唯一原始匹配未入选，起点改变的接触也不足 |

- [z07 的候选 54](results/2027-01-01/analysis/raw.csv)来自种子 31906，通过合法性检查，核心保留率 100%。原 6+2 选择器没有选它。相对 A 仅两对接触变化，其中一对与 B 一致。即使选入，也不具备本轮诊断要求的三对初始变化。
- [z06 的直接分支](results/2027-01-01/analysis/lineage.csv)在种子 31902、续跑节点 8 的第 3、4 帧匹配。距 A 仅 0.1303、0.1185 nm，接触变化各两对，与 B 一致的为零。未通过起点距离及接触要求。两题的匹配发生在不同阶段。
- 新正题提名 cross / compact 为 135 / 95 次，双复验通过 50 / 4 次，但均未匹配 B。三个对照 1D2L、5Z55、6L6Q 分别检查，合计提名 94 / 63 次，双复验通过 50 / 6 次，均未触发独立重复告警。通过复验的非目标结果较多，需追踪误报风险。[逐题结果](results/2027-01-01/analysis/cases.csv)

<a id="dev"></a>
## 怎样把接触调整限制在运动片段上

用起点 A 的非局部邻居密度给稀疏片段更高抽样概率。在片段端点连线周围转动，或向相邻结构移动。只在受影响的片段附近选择最多六对张开或闭合接触，生成时调整距离，积分不加额外约束。[cross](cross/generator.py)采用局部弧段旋转、轻度向中心移动和 3.5% 整体收缩。该参数只作用于生成阶段。

先比较[局部方向](results/2027-01-01/probe.csv)和[弧段及收缩幅度](results/2027-01-01/sweep.csv)，再对 compact、diffuse、arc、reach、pivot、cross 分别完整运行十四道开发题。没有合并候选池。按[选择表](selection.csv)，pivot 虽有 24 个匹配帧，但在旧对照 r01 种子 31901 直接分支[产生一次告警](results/2027-01-01/dev-pivot/pivot/scores/discoveries.csv)，淘汰。arc 有 14 帧匹配，均未伴随同段目标接触保持。只有 cross 出现一次同段命中，末三帧全匹配次数仍为零。

<a id="protocol"></a>
## 如何补题、封存与核算预算

1. [预案 d3b48075](https://github.com/Zerong-Sun/muscle/commit/d3b48075)排除 n05 和前三批来源。CATH 4.3 [余下 257 份](fetch000.csv)筛得四正零对照。为补对照，在发题前[登记 bb3ec9a4](https://github.com/Zerong-Sun/muscle/commit/bb3ec9a4)，改用 [CATH 4.4 新增 165 份](fetch-extra.csv)，只取对照。两批均全部下载，累计[筛查 507 次](screen.csv)。保留全部首批入选坐标。沿用原物种、链长、同源及几何门槛。正式组包含 v9 密封的 z02、z06。[重建及排重](results/2027-01-01/analysis/overlap.csv)中最大双向 TM 为 0.4359，最大序列一致率为 25%。
2. [题组封存 e4c17ed6](https://github.com/Zerong-Sun/muscle/commit/e4c17ed6)后，[开发选择 a2c0615e](https://github.com/Zerong-Sun/muscle/commit/a2c0615e)先于 q 组复核。[冻结 21cdcd2c](https://github.com/Zerong-Sun/muscle/commit/21cdcd2c)后只发新题匿名 A。[420 次预测 43cdfba7](https://github.com/Zerong-Sun/muscle/commit/43cdfba7)全部提交后才揭盲。同机进程隔离，未经外部第三方认证。[72 道公开题](results/2027-01-01/analysis/exposed.csv)仅限回归。另有一正一对照[密封未发放](reserve.fernet)，已验证可恢复，密钥仅在本机忽略目录 p0/private/dynamic-b3-reviewer/2027-01-01-v10。
3. 五分支、六种子、64 选 6+2，每次 5,120 步。开发 2,520 次，跨题复核 420 次，盲测 420 次，合计 3,360 次、17,203,200 步。[成本](results/2027-01-01/analysis/costs.csv)合计 549.60 CPU 核秒，分批墙钟时间相加 563.01 秒，部分并行，不含选题、静态比较和评分。盲测 cross 与 compact 分别为 17.41、16.64 CPU 核秒，每次限 0.5 CPU 核秒也都完成全部 840 轮。[等费用判分](results/2027-01-01/analysis/budget.csv)相同。三个不调用生成器的分支逐帧相同。新题逐分支确认或告警均 0/6，Wilson 95% 区间 0–39.03%。

<a id="next"></a>
## 下一轮先解决哪些失败

采样组两周内用公开题检验局部旋转和闭合方向。按起点可见信息衡量候选对局部接触变化的支持，检查能否在原 64 选 6+2 下同时增加有效入选和末三帧保持。单列去掉 p07 后的覆盖、复验回到 A 的比例和 r01 误报。隐藏 B 仅作事后诊断。出现跨题同段复现、旧对照无告警后再冻结送评，原确认标准不变。

<a id="replay"></a>
## 如何复核

Python 3.11、NumPy 2.4.6、tmtools 0.3.0、C++17。已[重判全部十批预测](results/2027-01-01/replay.txt)。在本目录执行，无需备用组密钥。

```sh
w=$(mktemp -d)
python replay.py
python audit.py "$w/analysis"
python summary.py "$w/analysis"
python register.py "$w/analysis"
python joint.py "$w/analysis"
python lineage.py "$w/analysis/lineage.csv"
python raw.py "$w/analysis/raw.csv"
python verify.py "$w/analysis"
diff -r results/2027-01-01/analysis "$w/analysis"
```

[原预案](PLAN.md) · [补充记录](ADDENDUM.md) · [题源](catalog.py) · [筛题](panel.py) · [生成方法](design.py) · [选择规则](select_method.py) · [运行](run.py) · [冻结](blind.py) · [逐段数据](results/2027-01-01/analysis/joint.csv) · [拒绝原因](results/2027-01-01/analysis/loss.csv)
