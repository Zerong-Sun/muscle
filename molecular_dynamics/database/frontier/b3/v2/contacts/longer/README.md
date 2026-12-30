# 30 ps 接触组探索性诊断有 6 组重复出现，复验的 4 组均未保持到 5 ps 末窗

2026 年 12 月 29 日。6 条从 A 出发的轨迹中，滑动窗口找到 22 个三元组，6 组由至少两个副本支持。按[预定规则](PLAN.md)选前 4 组分别重赋两次初速，8 条复验均有效，但末四帧均未保留原组。第 4 组也见于 3 条独立长窗参照。现有证据支持某些接触变化会重复出现，不能据此认定有稳定新构象。该离线分析单列，未并入主比较或 χ1 计分。

[窗口比较](#windows) · [复验和长窗](#shots) · [成本与复核](#audit)

<a id="windows"></a>
## 固定时点与滑动窗口的观察机会不同

依据[接触判据](../PROTOCOL.md)，取 4–32 位 Cα，相隔至少 4 位。相对 A，接触从 ≤0.77 nm 到 ≥0.83 nm 记为失去（−），反向记为新增（+）。同组三对须在连续 4 个保存帧同时达标。每 0.1 ps 存一帧，排除起点。原点窗口从 A 计时，只看指定时点的末四帧。滑动窗口检查截至该时点的所有连续四帧，同组在同一副本中只记一次支持。

| 从 A 起算（ps） | 固定末窗组数 | 滑窗数／副本 | 滑窗检出副本数／6 | 滑窗组数 | 至少两副本支持的组数 |
|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 7 | 0 | 0 | 0 |
| 5 | 0 | 47 | 0 | 0 | 0 |
| 10 | 0 | 97 | 2 | 2 | 0 |
| 20 | 0 | 197 | 5 | 12 | 2 |
| 30 | 0 | 297 | 5 | 22 | 6 |

数据见 [prefix.csv](results/2026-12-29/r01/selection/prefix.csv)、[windows.csv](results/2026-12-29/r01/selection/windows.csv) 和 [groups.csv](results/2026-12-29/r01/selection/groups.csv)。滑窗重叠且可包含多组三元组，前缀也共用同一批轨迹，组数不能当作独立样本数。

<a id="shots"></a>
## 4 个入选中心的双初速复验均未通过

按 30 ps 内支持副本数降序，同数按三元组字符串升序。[选取清单](results/2026-12-29/r01/selection/centers.csv)及其[哈希](results/2026-12-29/r01/selection/freeze.json)在发射和本次参照比对前写入。每组从最早达标窗口末帧无引导发射两条，各 5 ps。此前分析已看过参照汇总，本次只对固定名单比对，不构成新盲测。

| 序号 | 三对变化 | 支持／6 | 中心副本与时刻（ps） | 末窗保持／2 | 长窗支持／4 |
|---:|---|---:|---|---:|---:|
| 1 | 10–28+、10–29+、18–25− | 3 | 4，11.7 | 0 | 1 |
| 2 | 04–13−、10–32+、18–25− | 2 | 3，10.5 | 0 | 1 |
| 3 | 05–09−、06–11−、10–28+ | 2 | 4，8.3 | 0 | 0 |
| 4 | 10–28+、10–29+、10–32+ | 2 | 5，26.3 | 0 | 3 |

[复验明细](results/2026-12-29/r01/audit/shots.csv)显示，8 条中的 5 条途中仍有同组滑窗，末窗各自只保留 0 或 1 对。其余两组重复候选未发射，与已复验组分开记录。4 条[长窗参照](../../atomic/reference/sealed/results/2026-12-29/r01/samples.npz)各去掉第 0 步，余 500 帧，每 100 步保存，分别检查 497 个窗口。各副本首次支持步数见 [reference.csv](results/2026-12-29/r01/audit/reference.csv)，跨副本汇总见 [summary.csv](results/2026-12-29/r01/audit/summary.csv)。

<a id="audit"></a>
## 额外复验耗时与复核命令

[来源轨迹](../../atomic/results/2026-12-29/returns/costs.csv)合计 90,000 步、180 ps、391.78 CPU 秒。[新增 8 条复验](results/2026-12-29/r01/shots/costs.csv)合计 20,000 步、40 ps、113.01 CPU 秒，最多并发 3 个单线程任务，整批实际耗时 46.22 秒。每条存初始坐标、50 个全原子坐标帧（nm）、能量、末速度。种子与哈希在成本表中。以上不含既有独立参照的模拟成本，核算见 [audit.json](results/2026-12-29/r01/audit/audit.json)。

在本目录运行以下命令。使用 Python 3.13.5、NumPy 2.5.5。前两条校验文件并从坐标复算，后两条仅供使用 OpenMM 8.6.1 在新目录另做模拟，可能有浮点差异并增加成本。

```sh
shasum -a 256 -c manifest.sha256
python -B audit.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENMM_CPU_THREADS=1 python -B replay.py results/2026-12-29/r02
python -B audit.py results/2026-12-29/r02
```

脚本和规则见 [replay.py](replay.py)、[audit.py](audit.py)、[PLAN.md](PLAN.md)、[explore.py](../explore.py)、[holdout.py](../holdout.py)、[return_runs.py](../../atomic/return_runs.py) 和 [search_atomic.py](../../atomic/search_atomic.py)。
