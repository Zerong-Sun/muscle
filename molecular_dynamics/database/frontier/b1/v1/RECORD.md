# B1 v1 研究记录｜复算 25 个条件的慢变量、候选寿命与撤回理由

2026-12-29，UTC+8。[首轮结论](../README.md)是保留每个条件的一维投影，暂不启用离散态或时钟。本文记录从开发、冻结、留出检验到跨组核对的过程。实验以本地归档为输入，新增计算均为 CPU 离线回放。未新增生产轨迹，未测试加速倍数。

[过程](#log) · [比较](#methods) · [失败与限制](#failures) · [交接](#transfer) · [开销](#cost) · [复算](#rerun) · [来源](#sources)

<a id="log"></a>
## 哪些选择发生在看结果之前

| 本地时间 | 执行内容 | 证据与决定 |
|---|---|---|
| 22:03–22:07 | 核对来源、划分副本，开发两核心确认、再访、删失和松弛计算 | [开发程序](fixtures.py)以种子 1709 检查 2 组正例、6 组负例。快速噪声可主导方差。只让外部观测切换时，几何模型通过，接触复核失败，因此保留跨特征检查 |
| 22:05–22:11 | 核验五份原始文件，提取分段距离、朝向、主链扭转和溶剂暴露，逐帧复查接触 | [58,930,000 个接触判定](inputs/audit.csv)与旧归档一致。缺逐帧水分子，无法算水占位。分段朝向仅近似描述小结构域内部的相对运动 |
| 22:10–22:12 | 开发评分与正式冻结 | [开发复跑](results/2026-12-29/01-dev/scores.csv)分类 8/8，非对称双态的短寿命区间漏掉真值。记录限制，保持既定门槛。[冻结方案](PROTOCOL.md)与[代码清单](LOCK.sha256)先于正式留出运行 |
| 22:12 | 运行 01 开发复算、02 新种子、03 真实回放 | [预测冻结](results/2026-12-29/02-controls/freeze.json)后才由单独评分进程读取合成答案。[正式评分](results/2026-12-29/02-controls/scores.csv)全部分类正确。真实条件单独报告，无真值准确率 |
| 22:13 | 04 事后检查副本划分敏感性 | 主划分中 1kwgA03 的 320 K 有初筛信号。保持算法与所有阈值不变，枚举五条中取两条拟合的 10 种组合。[250 次](results/2026-12-29/04-resplit/splits.csv)含原定 25 次，不追加到正式样本数 |
| 22:35–22:38 | 复核归档、跨组接口和正式结论 | [整批复算](verify.py)重建 01–04，匹配投影、标签、事件、区间、判定与评分。[05 交接核对](results/2026-12-29/05-handoff/crosswalk.csv)逐条件比对来源和接收方 |

[A2 数据清单](../../a2/v1/results/2026-12-29/run-01/records.parquet)就绪后，再按已写出的 Parquet 文件核对编号、帧序号、输入散列、温度和时间标志。[127 条记录均为回归用途](results/2026-12-29/05-handoff/release.json)。这一步独立于前面的来源接口核对。

本次运行的仓库基线是 `36ae852f164afec9d1c0d54aa8d03f21d1ec8626`，工作区已有未提交的研究资料，单靠提交号无法还原。以各次清单中的文件散列为准。[04 原始脚本](results/2026-12-29/04-resplit/resplit.py.txt)与[当前脚本](resplit.py)仅差一个未使用局部变量的名称。原始结果未被复算覆盖。

<a id="methods"></a>
## 三种投影保留多少短时信息

[逐条件 325 条配置结果](results/2026-12-29/03-md/variants.csv)含 25 个条件各 13 组。相关系数先在每条留出副本内部计算，三条等权，再对 25 个条件等权。下表的确认换侧指经连续核心确认后，前后访问落在异侧。即使换侧也可能因连续漂移或阈值抖动而产生。

| 观测和方法 | 4 ns 相关均值 | 穿过零点次数 | 确认换侧次数 | 通过单配置判据 |
|---|---:|---:|---:|---:|
| 几何主成分分析（PCA） | 0.6396 | 3,395 | 240 | 1/25 |
| 几何时间滞后独立成分（tICA，主方法） | 0.6813 | 2,776 | 121 | 1/25 |
| 几何马尔可夫过程变分法（VAMP） | 0.6789 | 2,772 | 120 | 1/25 |
| 接触 tICA | 0.6795 | 1,774 | 63 | 1/25 |
| 主投影在每条副本内打乱顺序 | −0.0080 | 8,704 | 105 | 0/25 |

几何 tICA 与 VAMP 的平均相关相近。仅从跨零次数无法判断稳定性，打乱后仍有 105 次确认换侧。主方法在 17/25 组中达到四项边界扰动的交并比要求，只有 4/25 组与接触特征的交并比达到 0.65。通过单项不代表通过联合检验。[投影实现](modes.py) · [逐项判据](experiment.py)

<a id="failures"></a>
## 哪些情况触发撤回

- **真实数据。** 主投影 24/25 组未通过双峰间低密度检查。50 个候选侧中，41 个能估计中位驻留，36 个能同时估计松弛和驻留，只有 13 个能给出二者比的区间。未能估计的一律保留空值。三条留出副本有 27 种有放回有序重采样，任一抽法无法识别时，区间就不报告。[候选寿命](results/2026-12-29/03-md/lifetimes.csv) · [估计方法](VISITS.md)
- **320 K 最接近通过的案例。** [1kwgA03 两侧](results/2026-12-29/03-md/lifetimes.csv)的驻留与松弛比为 45 和 25，描述区间各为 10–65 和 23–32。局部松弛均在第一个保存间隔就达到阈值，低于 1 ns 的变化分辨不出。拟合滞后改至 8 ns 后，方向翻转，变体的 0 对应主模型的 1。比值下限从 23 降至 2.5。接触模型中央与较小侧窗的帧数比为 0.727，高于 0.50。[状态匹配与区间](results/2026-12-29/04-resplit/perturbations.csv) · [交并比与拒绝理由](results/2026-12-29/03-md/variants.csv)
- **348 K 的偶然通过。** 1kwgA03 原定划分的中央比为 0.642，未通过。十种划分里六种过初筛，仅一组全通过，不能替换原定结果。模型正负号和状态编号只对同一条件、同一拟合版本有效。不同温度的同编号没有必然对应关系。
- **合成寿命。** [留出五个种子](results/2026-12-29/02-controls/scores.csv)的双态逐帧正确率范围为 99.58%–99.96%，每个条件 4 条副本各 1,200 步。20 个中位驻留与理论值的平均绝对差为 14.85 步。有 4 个描述区间未覆盖理论中位数。确认机制会漏掉很短的停留，只有四条副本时，整副本重采样也难以准确衡量尾部不确定性。
- **输入和运行。** [特征核验](FEATURES.md#cost)记录了中止重复下载、表面积分批差异及按整条轨迹复查。正式 01–03 的七个子进程全部正常退出。证据不足与程序失败分开记录。

<a id="transfer"></a>
## 哪些数据能交给后续方向

[states.json](results/2026-12-29/03-md/states.json)中按 `case` 区分结构域和温度。`fit`、`held_out` 分别列出拟合和留出副本，`feature_order` 对应 [geometry 列](FEATURES.md#columns)。按原始量纲用权重做点积再加偏移。`failed` 列出未通过的配置，`unstable` 列出与主标签不一致的配置。两者都应检查。[summary.csv](results/2026-12-29/03-md/summary.csv)中的 `primary_failures` 为空只表示初筛通过。

[projections.npz](results/2026-12-29/03-md/projections.npz)的键为条件名加 `_q` 或 `_labels`。每个数组为 3 条留出副本 × 400 帧。`q` 是无量纲投影，可超出 0–1 范围，不能当成到达概率。试分标签只供复核。[events.csv](results/2026-12-29/03-md/events.csv)中 `visit=0` 为该副本首次确认，帧号从零开始。463 次访问含 371 段完整访问、58 段左删失和 42 段右删失，其中 8 段两端都截断。76 次再访发生在同一轨迹内，重复性按出现再访的不同副本数计。

[交接脚本](handoff.py)核对 [A2 原始记录接口](../../a2/v1/sources.py)的 125 条 mdCATH 和 2 条 Villin 数据，未把 A2 的片段内时钟升级为 B1 的跨态时钟。A1 的隐藏答案不参与这次回放。B1 的合成测试自备答案，与 A1 独立盲测分开。[C3](../../c3/v1/RECORD.md#handoff)对 25 个条件均未启用时间，Villin 无对应事件。[C4](../../c4/METHODS.md#handoff)核对 75 条留出副本，其中 54 条覆盖两侧核心和中间区域。全部 26 项暂缓报告物理概率和时间。[核对清单](results/2026-12-29/05-handoff/audit.json)

<a id="cost"></a>
## 每次运行花费多少

本机 Apple M2 Pro，Python 3.11.5。离线回放用 NumPy 2.4.6。费用单价未知，未折算货币。下表中 01–03 按子进程统计，含进程启动。04、05 是程序内实测。不同口径分列，不与原始模拟或日后复算相加。

| 任务 | 墙钟秒 | CPU 核秒 | 原始记录 |
|---|---:|---:|---|
| 首次核对和提取 | 各域并行，未测统一墙钟 | 242.617 | [逐域计时](inputs/audit.csv) |
| 01 开发复算 | 0.552 | 0.52 | [逐配置](results/2026-12-29/01-dev/costs.csv) |
| 02 合成留出 | 1.592 | 1.57 | [逐配置](results/2026-12-29/02-controls/costs.csv) |
| 03 真实回放与短窗检查 | 1.281 | 1.25 | [逐配置](results/2026-12-29/03-md/costs.csv) |
| 04 换划分及扰动区间 | 8.502 | 8.403 | [逐划分](results/2026-12-29/04-resplit/costs.csv) · [总计](results/2026-12-29/04-resplit/log.json) |
| 05 跨组核验 | 0.806 | 0.774 | [审计](results/2026-12-29/05-handoff/audit.json) |
| 05 追加 A2 文件核验 | 0.267 | 0.282 | [清单核验](results/2026-12-29/05-handoff/release.json) |

[01–03 子进程合计](results/2026-12-29/costs.csv)为 3.425 墙钟秒、3.34 CPU 核秒。逐配置记录复用同一条件的投影，不能按独立冷启动解读。五个压缩几何输入共 8,888,063 字节，01–03 结果写入运行元数据前共 [2,692,560 字节](results/2026-12-29/run.json)。原模拟、开发交互、调试、环境配置、文件查找与源数据下载没有完整计时。GPU 新增用量为零，不能推断生产数据的端到端成本。

<a id="rerun"></a>
## 怎样复算并检查原件

从仓库根目录执行。首组在临时目录复算 01–04，核对原始版本、成本文件散列、预测、逐段边界及结果。再读 A2、C3、C4 的本地资料独立生成交接表。数据文件需为完整内容，不能只保留 Git LFS 指针。

```sh
b1=molecular_dynamics/database/frontier/b1/v1
.venv/bin/python -B -m unittest discover -s "$b1" -p 'test*.py'
.venv/bin/python -B "$b1/verify.py"
work=$(mktemp -d)
.venv/bin/python -B "$b1/handoff.py" "$work/05-handoff"
cmp "$b1/results/2026-12-29/05-handoff/crosswalk.csv" "$work/05-handoff/crosswalk.csv"
```

追加清单核验用到 PyArrow，运行 `.venv/bin/python -B "$b1/check_release.py"` 即可。见 [check_release.py](check_release.py)。

如需另存全量结果，以下命令在新目录写入 01–04，拒绝覆盖已有运行。逐步命令、子进程和时间字段见 [reproduce.py](reproduce.py)。01–04 使用归档输入只需 NumPy 和标准库。需要重建原始几何时，另按 [FEATURES.md](FEATURES.md#rebuild) 准备 MDTraj 和 h5py。

```sh
b1=molecular_dynamics/database/frontier/b1/v1
out=$(mktemp -d)/replay
.venv/bin/python -B "$b1/reproduce.py" "$out"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 .venv/bin/python -B "$b1/resplit.py" "$out"
```

<a id="sources"></a>
## 依据、程序和原始记录

- 项目要求见 [dynamic_protein_generation.md §B1](../../../../../prd/dynamic_protein_generation.md#b1)、[dynamic_protein_tracks.csv](../../../../../prd/dynamic_protein_tracks.csv)。输入见 [source.csv](../../sampling/source.csv)、[observations.npz](../../sampling/observations.npz) 和 [conformations.npz](../../internal/results/conformations.npz)。
- 方法与出处见 [PROTOCOL.md](PROTOCOL.md)、[protocol.json](protocol.json)、[FEATURES.md](FEATURES.md)、[VISITS.md](VISITS.md)。程序见 [features.py](features.py)、[modes.py](modes.py)、[visits.py](visits.py)、[experiment.py](experiment.py)、[fixtures.py](fixtures.py)、[run.py](run.py)、[score.py](score.py)、[resplit.py](resplit.py)、[handoff.py](handoff.py)。
- 原件见 [开发清单](results/2026-12-29/01-dev/freeze.json)、[合成清单](results/2026-12-29/02-controls/freeze.json)、[评分清单](results/2026-12-29/02-controls/scoring.json)、[真实回放清单](results/2026-12-29/03-md/freeze.json)。验证见 [test_visits.py](test_visits.py)、[test_pipeline.py](test_pipeline.py)、[verify.py](verify.py)。
