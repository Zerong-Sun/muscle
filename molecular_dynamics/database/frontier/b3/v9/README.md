# B3 第九轮｜横向联动改善单题覆盖，七道新题仍未确认终态

2027-01-01，维持原预算和判据。原 opening 提高了回归中的目标接触保持，但有效几何命中从 2 降到 1。改进版 diffuse 增至 13，全部集中在 n05。**独立盲测中 diffuse 与原基线 compact 均确认 0/4，告警 0/3。** 保留 compact。下一轮首先查明为什么几何接近目标的片段没有同时保住目标接触。

[盲测](#blind) · [接触与几何](#joint) · [回归选择](#dev) · [封存与预算](#protocol) · [下一步](#next) · [复算与来源](#replay)

<a id="blind"></a>
## 盲测在哪一步失败

四道正题的[精确终态均通过原准入](results/2027-01-01/blind/diffuse/scores/reference_gate.csv)。每法共 1,536 个原始候选、192 个入选点，均未进入目标 B 的 0.14 nm 半径。每法的 9,600 个探索存帧均未通过完整隐藏几何判据。下表按 diffuse / compact 给出内部均方根偏差，单位 nm，去两端各三位后刚体配准。[逐级覆盖](results/2027-01-01/analysis/coverage.csv) · [题源](exam/cases.csv)

| 正题 | 原始池最近距离 | 探索最近距离 | 至少三对目标变化保持至末三帧的次数，各 96 次起步 |
|---|---:|---:|---:|
| q01 · 2E5R | 0.2058 / 0.2152 | 0.1563 / 0.1563 | 0 / 0 |
| q03 · 2JXD | 0.2073 / 0.1962 | 0.1371 / 0.1425 | 5 / 3 |
| q04 · 1SJU | 0.1994 / 0.1804 | 0.1438 / 0.1438 | 0 / 0 |
| q07 · 1U2N | 0.2354 / 0.2252 | 0.1576 / 0.1576 | 3 / 4 |

唯一进入半径的是 q03 混合分支种子 31902、节点 27 的第 4 帧。它来自后续分支，距起点 A 仅 0.0772 nm，仍比距 B 更近。正题提名 163 / 133 次，双复验通过 15 / 17 次，均未匹配 B。三个近同态对照 4KMP、1NYP、1DGN 合计提名 68 / 74 次，双复验通过 11 / 5 次，均未触发原告警规则。小样本不支持推断总体误报率。[逐题结果](results/2027-01-01/analysis/cases.csv) · [原判据](../v4/PLAN.md#budget)

<a id="joint"></a>
## 保持的接触是否与几何命中同时出现

对直接从候选出发的探索段，比较相对 A 跨过 0.77–0.83 nm 缓冲带的残基对，要求起始变化在末三帧都保留，并核对 B 是否也有同一变化。直接和混合两分支共用候选，次数不能视为独立样本。以下均为揭盲后诊断。[逐题接触](results/2027-01-01/analysis/contacts.csv) · [同段核对](results/2027-01-01/analysis/joint.csv)

| 四道新正题，各 384 次起步 | diffuse | compact |
|---|---:|---:|
| 至少三对初始变化保持到末三帧 | 184 | 125 |
| 其中至少三对还与 B 一致 | 8 | 7 |
| 上述目标相关片段内曾匹配几何 | 0 | 0 |
| 与 B 一致的张开 / 闭合，按残基对出现次数 | 49 / 28 | 34 / 36 |
| 全部保持的变化中与 B 一致 | 77/1,360（5.7%） | 70/992（7.1%） |

增加的张开伴随闭合减少。8 次目标相关保持都来自 q03 和 q07，其最近距离仍有 0.1588 nm。回归中原 opening 的 29 次、diffuse 的 19 次和 compact 的 12 次目标相关保持也都没有同段几何命中。分别优化两个总数会掩盖这个问题。

<a id="dev"></a>
## 为什么选择改进版而未直接采用原 opening

用[既有八题](../v8/README.md#regression)和[上轮七题](../v8/exam/cases.csv)做回归，八正七对照。每法每个种子的原始池只计一次。先看[幅度与力度](results/2027-01-01/static.csv)、[方向联动](results/2027-01-01/paired.csv)及[方向分组](results/2027-01-01/cluster.csv)，再实跑下列六法，各自独立。静态筛查用于开发，未合并或追加任何一次运行的候选。下表来自[冻结选择表](selection.csv)，六法均无确认及告警。

| 回归方法 | 有效几何命中 / 3,072 | 入选命中 / 384 | 末三帧均几何命中的段数 | 至少三对目标变化保持 / 768 |
|---|---:|---:|---:|---:|
| [compact](../v7/compact/generator.py) | 2 | 1 | 1 | 12 |
| [opening](../v8/opening/generator.py) | 1 | 1 | 1 | 29 |
| [bend](bend/generator.py) | 12 | 1 | 3 | 24 |
| [blend](blend/generator.py) | 8 | 1 | 2 | 19 |
| [quartet](quartet/generator.py) | 13 | 2 | 2 | 19 |
| [diffuse](diffuse/generator.py) | 13 | 2 | 2 | 19 |

opening 在生成时推动最多六对序列间隔至少八位的弱接触张开。diffuse 在起点接触图的第一运动方向的垂面取四个方向，让两个最低非平移模式同向或反向联动，再按第一、第三特征值之比减弱易弯曲骨架上的张开力度。探索时不加约束。quartet 只在比值低于 0.25 时切换方向。两法按[预案](PLAN.md)同分，未预定同分细则，按[程序顺序](DECISION.md)取 diffuse。

n05 上，原 opening 最后三帧的接触变化为 4、3、0 对。diffuse 两段连续几何命中时分别为 0、0、0 和 1、0、1 对。p05 中 diffuse 有六帧几何匹配，所在段均回到起点附近。[失败明细](results/2027-01-01/analysis/loss.csv)显示两题均未完成合格提名。

<a id="protocol"></a>
## 盲题如何隔离，预算如何核对

- [预案及目录 58861bc8](https://github.com/Zerong-Sun/muscle/commit/58861bc8)先于新题下载。[480 份新结构](fetch000.csv)全部取得，[筛查 434 次](screen.csv)，新选三正两对照进入正式组，另留一正一对照。上轮密封的 q01、q05 加入正式组。按家族、来源、序列与双向结构比对筛查，揭盲后[重建七题](results/2027-01-01/analysis/overlap.csv)，最大 TM 为 0.4904，最大一致率约 20.5%。四道正题均为核磁结构，对照含两道核磁题和一道晶体题。
- [封存 c77163d5](https://github.com/Zerong-Sun/muscle/commit/c77163d5)先于方法选择。[方法冻结 88a9dcff](https://github.com/Zerong-Sun/muscle/commit/88a9dcff)后搜索进程只接收匿名 A。[420 次预测 72c9ba65](https://github.com/Zerong-Sun/muscle/commit/72c9ba65)全部锁定后一次揭盲。同机分程序，未经外部第三方认证。当前[65 道公开题](results/2027-01-01/analysis/exposed.csv)仅限回归。[未发放的两题](reserve.fernet)已验证可恢复，密钥仅在本机忽略目录 p0/private/dynamic-b3-reviewer/2027-01-01-v9。
- 五分支、六个配对种子、64 选 6+2、每次 5,120 步。三个不调用生成器的分支逐帧一致。2,700 次回归和 420 次盲评共 15,974,400 步，[分批成本](results/2027-01-01/analysis/costs.csv)合计 568.81 CPU 核秒，分批墙钟时间相加 591.69 秒，部分批次并行。不含选题、静态筛查和判分。盲测 diffuse、compact 分别为 17.40、17.27 CPU 核秒，每次 0.5 CPU 核秒时均完成全部 840 轮。[等费用比较](results/2027-01-01/analysis/budget.csv)结果不变。两法各题各分支均为 0/6，Wilson 95% 区间为 0–39.03%。首次确认费用仍未知。

<a id="next"></a>
## 下一轮先检验跨题覆盖与同段保持

采样组两周内在公开题上按题留出，分开检查张开与闭合。先比较去掉 n05 后的入选覆盖，再追踪同一次起步能否同时接近 B 并保住目标接触。起点前两个模式对 n05 位移的事后线性解释比例为 78.6%，四道新正题仅 4.1%–23.9%（[线性拟合](results/2027-01-01/analysis/span.csv)）。可优先研究由起点决定的多方向局部运动。这个诊断不能用于盲题选向。跨题覆盖和同段保持改善且旧对照无告警后，再冻结方法交独立评测，沿用原确认要求。

<a id="replay"></a>
## 如何复核研究记录

Python 3.11、NumPy 2.4.6、tmtools 0.3.0 和 C++17。已[复算六次回归和两份盲评](results/2027-01-01/replay.txt)。在本目录运行下列命令，评分复算读取冻结轨迹，无须解封备用组。

```sh
w=$(mktemp -d)
python replay.py
python audit.py "$w/analysis"
python summary.py "$w/analysis"
python register.py "$w/analysis"
python joint.py "$w/analysis"
diff -r results/2027-01-01/analysis "$w/analysis"
```

[原始索引摘要](inputs.txt) · [筛题程序](panel.py) · [封存](locks.json) · [变体生成](design.py) · [开发筛查](probe.py) · [运行](run.py) · [冻结及揭盲](blind.py) · [回执](results/2027-01-01/blind/receipts.json) · [汇总](results/2027-01-01/analysis/summary.csv) · [同段检查](joint.py) · [原始评分依据](../v1/PROTOCOL.md)
