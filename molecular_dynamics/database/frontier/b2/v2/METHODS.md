# B2 v2 复算指南｜核对缩幅、等费复验与跨溶剂名单

2026 年 12 月 29 日，五个开发域使用相同的十组原始候选。本文说明如何验证[主比较](results/2026-12-29_B2_002/comparison.csv)，以及怎样从[首轮 17 个起点](../v1/results/2026-12-29_B2_001/review.csv)逐一核对[最终 12 个结构](results/2026-12-29_B2_002/supported.csv)。后者仅限后续结构复核。

[离线核验](#offline) · [新建轨迹](#fresh) · [缩幅与校正](#scale) · [成本和区间](#cost) · [交叉复核](#check) · [原件](#source)

<a id="offline"></a>
## 怎样从归档数据复核

在仓库根目录执行。分析环境使用 Python 3.11.5、NumPy 2.4.6、PyArrow 21.0.0、pytest 9.1.1。首次使用可在单独的虚拟环境安装这三个包，将 CPU 设为相应解释器的绝对路径。

```sh
set -eu
CPU="$PWD/.venv/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cd molecular_dynamics/database/frontier/b2/v2
"$CPU" -B -m pytest -p no:cacheprovider -q test_v2.py test_export_b2.py
"$CPU" -B water/score.py
"$CPU" -B water/check.py
"$CPU" -B verify_v2.py
```

[verify_v2.py](verify_v2.py)先检查两版文件摘要，再查 10 套候选、每次重试与入选、轨迹完整性、实际种子及复验分支。最后在临时目录重新生成 15 张 CSV 和两份 Parquet，与原件逐表比较。跨版本表只对这批固定坐标生成。显式水另核对四张表。第一轮的计算和回归检查见 [v1/METHODS.md](../v1/METHODS.md#commands)。

<a id="fresh"></a>
## 如何另起一批重跑

继续在 v2 目录执行。第一步只需 v1 的归档输入。物理校正使用 Apple M2 Pro、OpenCL 单精度、Python 3.13.5、OpenMM 8.6.1 和 NumPy 2.5.5。新批次写入空目录，计时、轨迹和名单可能有变化。

```sh
work=$(mktemp -d)
python3.13 -m venv "$work/env"
GPU="$work/env/bin/python"
"$GPU" -m pip install -r ../../../../requirements.txt
unset OPENMM_PLUGIN_DIR
out="$work/replay"
"$GPU" -B scale.py "$out"
"$GPU" -B simulate.py "$out"
"$GPU" -B relaunch.py "$out"
"$CPU" -B analyze.py "$out"
"$CPU" -B export_b2.py --root "$out" "$out"
"$CPU" -B verify_v2.py "$out"
```

[显式水独立复跑](water/METHODS.md#rerun)使用 CPU。它读取首轮固定名单，和本轮缩幅对照分开。若有任务失败，保留输出并检查对应的 JSON，不能用其它候选补位。离线核验要求归档分支齐全且无失败。

<a id="scale"></a>
## 哪个因素发生了改变

[方案](protocol.json)锁定两组。每域使用 22001、22002 两个生成种子，每次 64 个全原子候选。固定组沿用 v1 的 mixed 池。缩幅组只处理其中因碰撞被拒的铰链、弹性模态、多尺度、随机提案。局部扭转和旧式定向提案保留原样。

[scale.py](scale.py)用键两侧原子还原主链和侧链转角，先验算全幅坐标。随后按原转角的 85%、70%、55%、40%、25% 依次尝试，每次重新闭合二硫键。投影还需要缩幅时拒绝该档。沿用[首轮几何门槛](../v1/METHODS.md#generate)，取首个合格结果。全失败则保留原拒绝坐标。主链直线插值用于检查穿链风险，不能保证真实路径可达。调整会改变池的分布，因此两组各自重算代表与探索名单，缺口清单和排序规则相同。[尝试记录](results/2026-12-29_B2_002/attempts.csv) · [全部候选](results/2026-12-29_B2_002/candidates.csv) · [几何失败和未获名额](results/2026-12-29_B2_002/rejections.csv)

[simulate.py](simulate.py)核对冻结摘要，合并两组及六种配额的相同候选编号。只有原本不合格者允许改坐标，因此共用分支总是同一结构。每个域与种子在同一上下文按编号跑，温控随机流连续，重新赋初速。沿用 320 K 隐式溶剂和每步 0.002 ps 的[首轮物理校正](../v1/physical.py)，新一轮使用独立的随机流。每种配额共 800 步，八槽取第 20、40、60、80、100 步，四槽取第 40、80、120、160、200 步。

[初筛](select_checks.py)要求原提案、准备后及末三帧都留下相同方向的变化。接触距离从小于 0.77 nm 到至少 0.83 nm 算打开，反向算闭合。链两端各排除三位，序号差至少四位，至少两对涉及四个不同位点，回转半径变化不超过 12%。[两次复验](relaunch.py)从准备后坐标分别启动 500 步。第 460、480、500 步继续与原窗口求共同变化。大幅另要求所有受检帧在链内配准后最大 Cα 位移超过 0.30 nm。最大值的位点可以不同。

<a id="cost"></a>
## 怎样按总费用和家族比较

[逐名额耗时](results/2026-12-29_B2_002/costs.csv)用秒。每个结构域、种子、方案从[原始预热费用](../../internal/results/controls.csv)起算，加入 v1 建池、筛查、缺口和写盘耗时，再加入各自的缩幅、名单重算、增量写盘及上下文初始化。名单重算包含六种配额的排序。依次计入准备、积分和输出。若只用 200 步分支的前 100 步，扣掉后 100 步积分时间，保留完整写盘费。每个初筛通过者计入两次复验，首次另计两个复验上下文初始化。

从第一名开始，超过上限即停，不跳过耗时较长的名额。每个名额需完成适用的复验才能计入。共享计算按各方案独立使用时计费。[预算表](results/2026-12-29_B2_002/budgets.csv)的 spent_s 为完成前缀的估算费用，不含未完成的尾部、脚本启动、离线评分和显式水复核。比较反映本机并发负载下的费用回放。不同方案的费用不可相加，不能折算为独占设备加速倍数。

主比较是 6 个代表加 2 个探索，每域每种子 20 秒，按准备后全原子坐标去重。另报六档预算和跑满名额的结果。对[四个超家族](../../a2/v1/classification.csv)有放回抽样，家族内成对重采两个生成种子，两组共享索引。1gcyA02、1kwgA03 始终一起抽取。每次按抽中域和种子的实际总数计算平均差，取 10,000 次结果的 2.5% 和 97.5% 分位数。仅当主比较区间下端大于零且产出合格起点的家族数不降才采用缩幅。样本有限，区间仅作开发诊断。[实现](analyze.py) · [逐项误差](results/2026-12-29_B2_002/accuracy.csv) · [分域和种子范围](results/2026-12-29_B2_002/domains.csv)

<a id="check"></a>
## 怎样核对同一结构和同一组变化

[跨版本检查](concordance.json)是在看到第二轮隐式结果后加做的描述性分析。只取首轮 17 个起点，逐个核对域、种子、编号和准备后全原子摘要。固定使用第二轮固定组的 100 步窗口，禁止换成长窗口补救。再与[独立补水复验](water/README.md)取同一组接触的交集。方向都相对同一 A 确定。各次分别合格、交集仍有两对四位点且同域 A 未在指定位置复现，才进入[交接名单](results/2026-12-29_B2_002/supported.csv)。其中 large_all 标明三次都大幅移动者，start 为坐标文件，array_key 指向准备后坐标，单位 nm。每行还列出拓扑和六条复验轨迹，路径以该表目录为基准。

[17 个起点的全表](results/2026-12-29_B2_002/concordance.csv)保留落选者。[第二轮窗口结果](results/2026-12-29_B2_002/reviews.csv)和[第二轮独立名单](results/2026-12-29_B2_002/handoff.csv)覆盖两组及四槽、八槽，不能直接与首轮名单相加。所有通过均限于采样窗口，不推断路径、稳定寿命或平衡概率。

<a id="source"></a>
## 原始文件与其他入口

- [研究记录 LOG.md](LOG.md) · [B2 结论](../README.md) · [结构交接和来源 EXPORT.md](EXPORT.md) · [文件校验 SHA256SUMS](SHA256SUMS)
- [原池与独立复验计划](../v1/results/2026-12-29_B2_001/) · [冻结清单](results/2026-12-29_B2_002/frozen.json) · [物理记录](results/2026-12-29_B2_002/physical.json) · [复验清单](results/2026-12-29_B2_002/challenge/plan.json)
- [crosscheck.py](crosscheck.py) · [test_v2.py](test_v2.py) · [test_export_b2.py](test_export_b2.py) · [水中原始坐标与记录](water/results/2026-12-29_B2_water_001/)
