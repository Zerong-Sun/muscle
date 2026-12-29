# C5 研究记录｜怎样区分水构型、力场和观察期的影响

2026-12-29，分子物理方向。为判断哪些近似适合生成候选，本轮先核对短轨迹与校正轨迹，再固定同一蛋白的出发坐标，分别改变环境和观察期。上游没有可以独立计时的状态对。**所有真实体系结果只用于短时响应和候选筛查。** [一页结论](../README.md) · [首轮交接文件](results/2026-12-29/C5-release-001/decision.json)

[上游证据](#upstream) · [研究过程](#work) · [测量与局限](#limits) · [成本与失败](#cost) · [复算](#rerun) · [来源](#source)

<a id="upstream"></a>
## 哪些记录能回答出口问题

[A2 原始表](../../a2/v1/results/2026-12-29/run-01/records.parquet)共 5,128 行。735 个片段保留段内时差。按[协议分类](handoff/results/2026-12-29/C5-handoff-001/protocols.csv)，没有同时提供完整环境坐标和有效出口标签的记录。不能从接触位图或主链坐标恢复当时的水与离子位置。本轮重新从 Villin 全原子盒出发。

[B1 原划分](../../b1/v1/results/2026-12-29/03-md/states.json)的 25 个 mdCATH 条件未通过状态验收，Villin 也因副本数和窗口不足而拒判。[250 种划分](../../b1/v1/results/2026-12-29/04-resplit/splits.csv)中仅 1kwgA03 在 348 K 用副本 2、4 拟合时通过一次，各划分共享数据。未据此改写原划分。将 [26 个条件](handoff/results/2026-12-29/C5-handoff-001/cases.csv)与稍后发布的 [B1 正式交接表](../../b1/v1/results/2026-12-29/05-handoff/crosswalk.csv)逐项核对。匹配的 127 条记录均属回归集，没有独立状态时钟。[release.json](../../b1/v1/results/2026-12-29/05-handoff/release.json)与[初查摘要](handoff/results/2026-12-29/C5-handoff-001/meta.json)中的数据和边界文件校验值一致。

[A2 实验核查](../../a2/v1/results/2026-12-29/run-01/experiment_audit.json)中的 87 条测定和 14 条文献观测没有可用的运行关联。该结论仅覆盖本地两张表。没有把本轮模拟当成实验留出集，也没有用事后挑选的边界补充标签。

<a id="work"></a>
## 如何从已有证据走到独立复验

以下时间为当日北京时间。每批的逐项数字、软件版本和来源摘要保存在日期及运行编号目录中。

| 时间 | 交付与决定 |
|---|---|
| 22:38–22:39 | [历史回放](archive/README.md)找到 15 组同协议、同窗口对照，另对两条参考交叉缩窗。对齐母坐标、种子与保存时刻。历史档案缺少约束后的初速，补做逐项核验的新发射。 |
| 22:41 | [离散链六项对照](controls/README.md)通过。两侧最终出口概率同为 60% 时，平均等待仍可为 20 和 4 步。截到 4 步后有 18,403 次未决，观察到的命中比例相差 28.89 个百分点。 |
| 22:42:09–22:42:37 | [首轮预案](physical/PROTOCOL.md)和[输入版本](physical/results/2026-12-29/C5-physical-001/inputs.json)先保存。32 条开发轨迹用于选取半径，随后[冻结半径](physical/results/2026-12-29/C5-physical-001/freeze.json)，不再用于估计正式效应。 |
| 22:42:37–22:54:01 | 生成正式批次。坐标在最后一批结束后统一封存。期间补记[评分细则](physical/ANALYSIS.md)、[代码校验值](physical/scoring.lock)和[零分歧时的精度界限](physical/POWER.md)。[温度回放](temperature/README.md)在 22:46 完成。 |
| 22:54 | [首轮评分](results/2026-12-29/C5-001/manifest.json)后发现逐对剔除有 7 次区间覆盖零。删去第 10 对时估计从 19.14 降到 14.06 个百分点。编号从 0 起算。所有原始样本保留。 |
| 22:55:30 起 | [另定复验](replication/PROTOCOL.md)后记录[种子范围与输入](replication/results/2026-12-29/C5-water-002/freeze.json)。增加 48 对独立水环境，逐对仍为 12 套初速。新批次单报，逐对剔除只作诊断。 |

<a id="limits"></a>
## 这些比较可以支持什么判断

**水与离子。** 在 [warm.gro](../../../../data/v1/warm.gro) 中保留 582 个蛋白原子、2 个氯离子和 2,761 个水分子。水对照固定蛋白和离子，让整盒水独立演化 0.4 ps。离子对照固定蛋白和水，让离子独立演化 0.1 ps。正式观察前解除固定并重设配对初速。各对可追溯至[环境坐标](physical/results/2026-12-29/C5-physical-001/baths.npz)、[准备种子和势能](physical/results/2026-12-29/C5-physical-001/environments.csv)及[共同起点](physical/results/2026-12-29/C5-physical-001/start.npz)。这些环境是短时扰动样本，没有证明它们覆盖了给定构象下的平衡分布。

[首轮微观状态核对](results/2026-12-29/C5-001/microstates.csv)显示，距任一 Cα 不超过 0.45 nm 的水氧成员每对改变 23–44 个，按进出集合的总数计。两个氯离子的位移范围合计为 0.00182–0.04320 nm。水对照同时改变近邻和远处水坐标，不能把效应归给某个水位点。两种准备时长和背景不同，不据此将水与离子排序。

**越界事件。** 以 300 K 分布赋初速，固定质子化，不加恒温器。用 2 fs 步长积分 100 步。每 0.02 ps 刚体对齐 35 个 Cα，记录它们相对初始位置的均方根偏差。任一次达到开发半径就记为命中。[逐条观测表](results/2026-12-29/C5-001/observables.csv)中首次观察时刻以飞秒计，空白表示截至该窗口仍未观察到越界。评价的是固定时限内的二元事件，没有验证连续首达、持续驻留或独立再访。

每对内初速相同，环境独立准备。U 通过交叉相乘不同初速的事件差，扣除直接平方带来的正偏差。以环境对为单位重采样 20,000 次，报告 U 的 1.25% 与 98.75% 分位，开方后以百分点表示。区间条件于开发半径，不包含跨起点和跨蛋白误差。单项 97.5% 区间采用两项 Bonferroni 校正，重采样覆盖率是近似值。[条件精确检验](physical/ANALYSIS.md#micro)另核对零差假设。方向相反的事件差可能相互抵消，因此均方根差与两边总命中率之差不能混用。

**单因素与整套协议。** [模型摘要](physical/results/2026-12-29/C5-physical-001/models.json)显示，三个隐式模型中的质量和约束经建模程序核对，比较 OBC1 和 OBC2 时只有隐式溶剂力项不同，比较 Amber99SB-ILDN 和 Amber99SB 时只有周期扭转项不同。对比显式与隐式还改变离子、周期处理和参数来源，96 对的初始坐标及约束后速度均未逐字节相同。因此只记录整套协议差，不作单独归因。不同模型没有分别重新平衡。

[首轮质量核查](results/2026-12-29/C5-001/quality.json)显示，其余六类配对的蛋白坐标与初速摘要全部一致。24 个 water0 首套初速复跑的事件一致，最大峰值差为 2.13 × 10⁻⁷ nm。这项检查只覆盖抽查组。短窗能量首尾变化见[原始能量账](physical/results/2026-12-29/C5-physical-001/runs.csv)，不能用来外推长时能量漂移。多项比较共享发射，不将配对表各行相加当作独立样本数。

**未扩展的分支。** 按[总计划第 11 节](../../../../../prd/dynamic_protein_generation.md)优先完成协议拆分。以下三项只核对方法假设。

- [粗粒化玻尔兹曼生成器](https://arxiv.org/abs/2602.10637v2)的目标是粗粒化坐标的平衡分布。重要性权重与 exp(−βF) 除以提议密度成正比，F 为学习得到的平均力势，β 为热能的倒数。即使平衡边缘分布准确，离散链反例仍说明等待时间需要单独验证。本轮没有重建侧链、关键水或拟合摩擦记忆。
- [恒 pH 模拟研究](https://pubmed.ncbi.nlm.nih.gov/39919102/)讨论质子化与构象变化的耦合。原盒固定质子化，缺少可对应的 pH 观测。离散链的静态混合与动态切换仅用于核对推断逻辑，没有模拟多个质子化状态或恒 pH。温度回放也不提供常温速率。
- [四种增强采样方法的比较](https://www.nature.com/articles/s41467-026-74165-y)区分内部收敛和参照一致性。现有条件缺少独立确认的反应坐标及相应留出实验。本轮没有进行伞形采样或其他增强采样的正确性排名。

<a id="cost"></a>
## 每批用了多少资源，哪些地方失败过

[首轮汇总账](results/2026-12-29/C5-release-001/costs.csv)保留秒级原值，表中四舍五入。GPU 栏只记录进程使用的设备数。并发负载不可控，没有测 GPU 活跃时长、功耗或货币费用。墙钟为各脚本内部测量，不含环境安装、排队、复核和作图。已归档运行的成本不计入新增开销。

| 日期均为 2026-12-29 | 墙钟，秒 | CPU，秒 | GPU，张 | 逐项依据 |
|---|---:|---:|---:|---|
| 六体系历史复核 | 0.377 | 0.374 | 0 | [历史配对与逐次冷启动成本](archive/results/2026-12-29/C5-archive-001/runs.csv) |
| 上游交接 | 0.059 | 0.064 | 0 | [两份实验表与来源摘要](handoff/results/2026-12-29/C5-handoff-001/meta.json) |
| 随机游走 163,840 次新发射 | 2.110 | 2.087 | 0 | [逐区块成本](controls/results/2026-12-29/C5-controls-001/costs.csv) |
| 温度回放 125 条 | 0.129 | 0.128 | 0 | [温度回放摘要](temperature/results/2026-12-29/C5-temperature-001/meta.json) |
| 开发 32 条及正式 1,560 条 | 711.814 | 121.354 | 1 | [逐次成本](physical/results/2026-12-29/C5-physical-001/costs.csv) · [封存摘要](physical/results/2026-12-29/C5-physical-001/sealed.json) |
| 首轮评分 | 2.228 | 1.191 | 0 | [评分摘要](results/2026-12-29/C5-001/manifest.json) |
| 水复验 1,200 条 | 294.062 | 100.277 | 1 | [逐次成本](replication/results/2026-12-29/C5-water-002/costs.csv) · [封存摘要](replication/results/2026-12-29/C5-water-002/sealed.json) |
| 复验评分和两批逐对剔除 | 5.761 | 5.251 | 0 | [评分摘要](replication/results/2026-12-29/C5-check-002/manifest.json) |

- 首轮含 96 次环境准备、32 次开发和 1,560 次正式发射。复验新增 96 次环境准备、1,152 次配对发射和 48 次同输入复跑。两批共 2,792 条轨迹，27,920 个 Cα 采样帧。两份逐次账均无失败，无重跑替换。不能把相互独立的短观察段拼成一条连续轨迹。
- 首轮离子组的 U 没有块间变异，区间退化。每个出现分歧的区块都只有一次分歧，交叉乘积全为零。原表保留零值，结论标为未知。[零分歧核查](physical/POWER.md)的固定环境界限不适用。两种协议之间的整套对照未通过等效判断，跨协议转换限制为候选提案。
- 首次汇总运行 pytest 出现两个同名测试模块冲突，给归档和交接目录各加包入口后通过。运行原件 [simulate_C5-physical-001.py.txt](physical/history/simulate_C5-physical-001.py.txt) 与 [sample_C5-water-002.py.txt](replication/history/sample_C5-water-002.py.txt) 留档。封存后首轮脚本删除未用赋值，复验脚本只调整导入顺序。评分时检查原件摘要和改动范围，复算不把回放计为新观测。

<a id="rerun"></a>
## 怎样复核评分和原始输入

从仓库根目录执行。评分用 Python 3.11.5、NumPy 2.4.6 和 PyArrow 21.0.0。默认使用首轮和复验封存的坐标，无需 GPU。两批发射的评分分别在临时目录重建，核对逐表摘要。严格字节比对依赖记录的软件和线性代数环境。

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
P=.venv/bin/python
V=molecular_dynamics/database/frontier/c5/v1
M=molecular_dynamics.database.frontier.c5.v1
"$P" -B "$V/handoff/review.py"
"$P" -B -m "$M.archive.review"
"$P" -B -m "$M.temperature.review"
"$P" -B -m "$M.controls.run" --replay
"$P" -B -m "$M.physical.score"
"$P" -B -m "$M.release"
"$P" -B -m "$M.replication.review"
"$P" -B -m pytest -p no:cacheprovider -q "$V"
.venv/bin/ruff check "$V"
```

2026-12-29 23:02 在仓库根目录依次复核以上命令。两批评分共 13 份结果文件逐字节一致，合成发射、历史配对、温度表及上游交接均复核通过。25 项测试与 Ruff 检查通过。[交付测试](test_delivery.py)包含篡改拒绝、两批种子隔离和来源校验。

如本机保有 A2 的实验表，在第一条复核命令后加 `--rebuild` 可重新核对实验关联。本次已执行。默认读取实验摘要。两个版本的轨迹和准备环境均已封存，只保存起始全原子坐标、环境变化部分与生产段 Cα 坐标。速度以种子和初速摘要留证，没有保存逐帧全原子轨迹。

如需重建首轮，以下命令在新目录发射并另存评分。原运行使用 macOS 26.5.2、Apple M2 Pro、OpenCL 单精度、Python 3.13.5、OpenMM 8.6.1 和 NumPy 2.5.5。[依赖清单](../../../../requirements.txt)安装在工作区忽略的独立环境内。GROMACS 参数目录由 GMX_INC 指定。[复验发射](replication/sample.py)固定核对首轮已封存的起点和模型，使用同一独立环境。新发射可能有单精度差异，字节级重放只适用于已保存坐标。

```sh
unset OPENMM_PLUGIN_DIR
export GMX_INC=/opt/homebrew/share/gromacs/top
X=outputs/dynamic/c5/env/bin/python
D=$(mktemp -d)
"$X" -B -u -m "$M.physical.simulate" --out "$D/first"
"$P" -B -m "$M.physical.score" --raw "$D/first" --out "$D/first-score"
"$X" -B -u -m "$M.replication.sample" --out "$D/water"
```

<a id="source"></a>
## 原文件和评分入口

- [项目要求](../../../../../prd/dynamic_protein_generation.md#c5) · [分工表](../../../../../prd/dynamic_protein_tracks.csv) · [原始拓扑](../../../../data/v1/topol.top) · [输入校验清单](../../../../data/v1/SHA256SUMS)。
- [历史复核程序](archive/review.py) · [上游核查](handoff/review.py) · [温度复核](temperature/review.py) · [合成对照](controls/run.py) · [首轮交接核验](release.py)。
- [首轮发射](physical/simulate.py) · [计算设置](physical/physics.py) · [首轮坐标](physical/results/2026-12-29/C5-physical-001/frames.npz) · [评分程序](physical/score.py) · [统计公式](physical/statistics_c5.py)。
- [复验坐标](replication/results/2026-12-29/C5-water-002/frames.npz) · [复验环境](replication/results/2026-12-29/C5-water-002/baths.npz) · [复验评分](replication/review.py) · [逐对剔除](replication/results/2026-12-29/C5-check-002/influence.csv) · [作图程序](figure.py)，使用系统 Python、Matplotlib 3.8.2 和 NumPy 1.26.2。
- 方法文献见 [Chen 等，2026，粗粒化平衡分布](https://arxiv.org/abs/2602.10637v2)、[恒 pH 与构象耦合](https://pubmed.ncbi.nlm.nih.gov/39919102/)和[增强采样的独立比较](https://www.nature.com/articles/s41467-026-74165-y)。
