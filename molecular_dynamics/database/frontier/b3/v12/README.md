# B3 第十二轮｜z07 有效候选入选后失效，新题全部候选离起点太近

2027-01-01。只用起始构象 A 搜索隐藏构象 B。**新方法 focus 和基线 compact 在九道家族留出正题均未命中探索几何，在四道全新正题均确认 0/4、三道对照均告警 0/3。** focus 让开发题 z07 的一个有效候选入选，但首帧丢掉三对目标接触。新正题上，focus 原始候选距 A 最远约 0.1322 nm，全部低于 0.15 nm 的离开门槛。保留 compact，B3 未通过。

[覆盖](#coverage) · [候选和局部误差](#selection) · [盲测失败](#blind) · [预算与隔离](#protocol) · [下一步](#next) · [复算与来源](#replay)

<a id="coverage"></a>
## 排除 n05 和 p07 后，方法能否迁移到其他家族

[事先分组](split.csv)采用完整 CATH 同源超家族编号，历史对照 a05 按原登记家族保留。开发组 9 正 7 对照，包含已知失败 z07 和 u01。选法后才运行的公开留出组为 q01–07、z01–05、u02–07，共 9 正 9 对照。两组家族无交叉，历史结果已知。新盲题单独计分。下表只列正题。

| 组别和方法 | 几何达标且有效的候选 / 其中入选 | 有探索几何命中的题数 · 帧数 | 保持目标接触的起步段 | 同段命中 |
|---|---|---|---|---|
| 开发 compact | 0 / 0 | 1/9 · 1 | 2/864 | 0 |
| 开发 clasp | 2 / 0 | 2/9 · 21 | 38/864 | 0 |
| 开发 focus | 1 / 1 | 0/9 · 0 | 4/864 | 0 |
| 家族留出 compact | 0 / 0 | 0/9 · 0 | 10/864 | 0 |
| 家族留出 focus | 0 / 0 | 0/9 · 0 | 1/864 | 0 |
| 新盲题 compact | 0 / 0 | 0/4 · 0 | 4/384 | 0 |
| 新盲题 focus | 0 / 0 | 0/4 · 0 | 1/384 | 0 |

[总表](results/2027-01-01/analysis/summary.csv) · [逐题结果](results/2027-01-01/analysis/cases.csv) · [同段判定](results/2027-01-01/analysis/same_segment.csv)。每题每法 384 个原始候选、48 个入选、96 次从候选起步、2,400 个探索存帧。保持要求起步时相对 A 至少三对变化与 B 一致，且同三对保持到末三帧。同段命中要求同一起步段出现几何命中。直接与混合分支共享起点，按题、种子和候选号[去重](results/2027-01-01/analysis/unique.csv)后，新题保持目标接触为 compact 2/192、focus 1/192。

<a id="selection"></a>
## 为什么解决了一个候选落选，整体覆盖反而下降

[四个变体](design.py)从 clasp 出发，按内部残基的峰值位移缩放运动，比较不同幅度和相邻残基平滑程度。开发时曾用已公开的 z07、种子 31901，只看 A 侧候选排名，按相对集中度缩放未使 42、43 入选，改用绝对峰值。此例参与调试。选择器始终取六个代表和两个探索点。

[六法开发回归](selection.csv)均无告警或同段命中。按[预案](PLAN.md)，只在四个新变体中选法。focus 唯一让几何有效候选入选，因此晋级测试。ridge、curl 各有 1、3 个有效候选，均未入选。blend 的 3 个也全部落选，只有 p05 出现一帧探索命中。旧方法 clasp 在 p05、z06 共命中 21 帧，两个匹配提名均未通过双复验。入选改善没有带来更好的探索结果。

- **z07 的候选 42。** 第七个名额中，排名从 clasp 的 34 升至 focus 的 1。坐标也变了，距 B 从 0.1295 增至 0.1324 nm，局部误差比从 0.466 升至 0.484，匹配闭合从 4 对降至 3 对，仍满足几何要求。候选 43 原有 6 对匹配闭合，调整后距 B 达 0.1800 nm，失去命中。[排名](results/2027-01-01/analysis/ranks.csv) · [命中候选](results/2027-01-01/analysis/raw.csv)
- **从入选到首帧。** 42 在直接和混合分支首帧距 B 分别为 0.1439、0.1474 nm，均超过 0.14 nm，两条分支的目标接触变化都从 3 对降为 0。末三帧均未保住三对，未获提名。[逐帧记录](results/2027-01-01/analysis/lineage.csv)
- **u01 的局部几何。** 在进入 0.14 nm 且更靠近 B 的帧中，移动残基相对初始误差的最低比值从 clasp 的 0.687 降至 focus 的 0.629，仍超过 0.60。满足前两项的帧从 21 降至 2，最低误差无法代表整体覆盖改善。[近目标帧](results/2027-01-01/analysis/nearby.csv)

<a id="blind"></a>
## 新正题为什么没有一次成功

[逐题位移](results/2027-01-01/analysis/departure.csv)显示，focus 在开发、留出、盲测中距 A 至少 0.15 nm 的原始候选依次为 55/3,456、46/3,456、0/1,536。compact 对应为 3,398、3,369、1,517 个。0.15 nm 是末三帧的正式要求，此处前移到候选用于诊断。新题上即便改选其他候选，池中也没有达到该距离的起点。位移缩小与失败一致，尚未单独分离缩放、平滑和闭合项的贡献。

| 新正题诊断 | compact | focus |
|---|---|---|
| 距 A 达标的起步 / 首帧 / 末三帧，每列共 384 段 | 374 / 320 / 147 | 0 / 0 / 0 |
| 起步匹配至少三对目标变化 / 同三对保持到首帧 / 保持到末三帧 | 76 / 42 / 4 | 66 / 12 / 1 |
| 探索进入 B 半径 / 其中比 A 近，每法共 9,600 帧 | 13 / 0 | 22 / 0 |
| 提名 / 双复验通过 / 其中匹配 B | 110 / 9 / 0 | 0 / 0 / 0 |

focus 的 384 个起步段均因过近 A 失败，120 次正题运行均无提名。compact 有 9 次双复验通过，均偏离目标。focus 在开发、留出正题分别有 21、6 次非目标双复验通过，盲测对照另有 2 次，未满足正式告警条件。没有提名时无法估计复验稳定性。[复验分解](results/2027-01-01/analysis/rechecks.csv) · [逐段记录](results/2027-01-01/analysis/joint.csv)

<a id="protocol"></a>
## 如何隔离新题并保持原预算

1. [预案 fd6fa035](https://github.com/Zerong-Sun/muscle/commit/fd6fa035)沿用[准入条件](../v6/PLAN.md)。按原序取回剩余 [222 份核磁结构](fetch000.csv)，[166 次筛查](screen.csv)选出四正三对照。加上上次密封的一正一对照，正式组四正三对照，另[密封一正一对照](reserve.fernet)未发放。已验证可恢复，密钥只留本机忽略目录 p0/private/dynamic-b3-reviewer/2027-01-01-v12。
2. [封题 6b147379](https://github.com/Zerong-Sun/muscle/commit/6b147379)后，[开发选法 85536068](https://github.com/Zerong-Sun/muscle/commit/85536068)先于家族留出。留出无告警，虽无跨题复现，仍按预案进行探索性盲测。[冻结方法 3f8e1bc3](https://github.com/Zerong-Sun/muscle/commit/3f8e1bc3)后仅发匿名 A，[预测和回执 fb0c14d7](https://github.com/Zerong-Sun/muscle/commit/fb0c14d7)提交后才揭盲。同机分进程，未经外部第三方认证。[重建与排重](results/2027-01-01/analysis/overlap.csv)最大双向 TM 结构相似度 0.49809，最大序列一致率 25%。[86 道公开题](results/2027-01-01/analysis/exposed.csv)仅限回归。
3. [原判据](../v4/PLAN.md#budget)不变。每题每法五分支、六种子、每池 64 选 6+2，每次 5,120 步、四轮，每轮最多两处提名。提名、两次复验、另一根重现均须达标。开发 2,880 次、留出 1,080 次、盲测 420 次，共 4,380 次、22,425,600 步。[成本](results/2027-01-01/analysis/costs.csv)合计 802.07 CPU 核秒，分批墙钟相加 945.61 秒，部分并行，不含筛题和判分。盲测 focus 和 compact 分别 16.04、15.21 CPU 核秒，按每次 0.5 CPU 核秒[等费用复核](results/2027-01-01/analysis/budget.csv)，两法均完成 840 轮，结论不变。

<a id="next"></a>
## 下一轮先恢复位移覆盖，再评估接触保持

采样组两周内用已公开题比较只调整运动方向、保留原位移幅度与当前缩放的差异。生成只读 A，固定 64 选 6+2。先报告每家族距 A 达标的有效候选数和末三帧保持数，再检查局部误差、同三对接触从起步到首帧的损失及非目标双复验。评测组保管备用题。公开跨题同段复现、对照无告警后再送评，最终仍需独立正题完整确认和零告警。

<a id="replay"></a>
## 复算与来源

Python 3.11、NumPy 2.4.6、tmtools 0.3.0。已[重判十批预测](results/2027-01-01/replay.txt)，另从空目录重建 19 张分析表并逐字节核对。无需备用密钥。

```sh
q=$(mktemp -d)/analysis
python replay.py
python audit.py "$q"
for m in summary register joint lineage stability bottleneck amplitude; do python "$m.py" "$q"; done
python raw.py "$q/raw.csv"
python verify.py "$q"
diff -r results/2027-01-01/analysis "$q"
```

[PLAN.md](PLAN.md) · [split.py](split.py) · [catalog.csv](catalog.csv) · [panel.py](panel.py) · [select_method.py](select_method.py) · [run.py](run.py) · [blind.py](blind.py) · [exam/cases.csv](exam/cases.csv) · [amplitude.py](amplitude.py) · [verify.py](verify.py)
