# B2 v1 复算指南｜按候选编号核对每次校正和复验

数据批次为 2026-12-29_B2_001。要核实结论，先运行离线核验。需要新轨迹时，在空目录独立重跑，使用与归档一致的设备和软件。正式记录保存在 [results/2026-12-29_B2_001](results/2026-12-29_B2_001/)。

[复算](#commands) · [生成与筛选](#generate) · [存留与复验](#test) · [成本](#cost) · [字段与来源](#files)

<a id="commands"></a>
## 如何重算并确认没有覆盖原始记录

从仓库根目录执行。离线环境用 Python 3.11.5、NumPy 2.4.6、PyArrow 21.0.0。默认核验文件摘要、旧池回放、配额、种子、轨迹、坐标与 A2 父记录，并在临时目录重算 19 张表和两个 Parquet 文件。

```sh
CPU="$PWD/.venv/bin/python"
cd molecular_dynamics/database/frontier/b2/v1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
"$CPU" -B -m unittest test_b2
"$CPU" -B verify_b2.py
```

如需全流程重跑，继续在同一终端的 v1 目录执行。GPU 是 Apple M2 Pro，使用单精度原生 OpenCL、Python 3.13、OpenMM 8.6.1 和 NumPy 2.5.5。下方在临时目录创建独立环境。也可直接把 GPU 设为已安装相同版本的解释器。新计时和新轨迹另行归档，离线摘要核对只适用于原件。

```sh
set -eu
work=$(mktemp -d)
python3.13 -m venv "$work/env"
GPU="$work/env/bin/python"
"$GPU" -m pip install -r ../../../../requirements.txt
unset OPENMM_PLUGIN_DIR
out="$work/run"
for pool in cross mixed
do
    "$GPU" -B freeze.py "$out" "$pool"
    "$GPU" -B physical.py "$out" "$pool"
done
"$CPU" -B evaluate_b2.py "$out"
"$GPU" -B challenge.py "$out"
"$CPU" -B validate_b2.py "$out"
"$CPU" -B diagnostic.py "$out"
"$CPU" -B transfer_b2.py "$out"
"$CPU" -B verify_b2.py "$out"
```

[freeze.py](freeze.py) 不读独立参考帧。[physical.py](physical.py) 先查锁定摘要再跑物理分支。[evaluate_b2.py](evaluate_b2.py) 在两池结果锁定后才加载参考。[challenge.py](challenge.py) 只取所有八槽存留分支，名单与首次 selections.csv 的摘要一起保存。[validate_b2.py](validate_b2.py) 在历史初稿存在时额外核对八槽逐行相同。两次运行用相同种子仍须重新检查数值、硬件负载和费用。

<a id="generate"></a>
## 怎样从一个起点生成两批 64 个提案

每域每池分别用 22001 和 22002。五份[预热坐标](inputs/)保留原子顺序，连键和封端来自 [internal/data](../../internal/data/)。二硫键在提案计算中临时切开，再用四个跨键距离做牛顿迭代闭合，并检查方向，物理系统保留全部键。

- **旧池 cross** 用原 [crossing.py](../../internal/crossing.py) 的角度与投影重建全原子坐标。用[历史表](../../internal/results/transfer.csv)的 long 行和位置编号复现遗漏清单，方向由 A 决定，不读取答案占比。这是开发回放。八代表名单和八探索名单分别核对 [allocation.csv](../../internal/results/allocation.csv) 和 [coverage.csv](../../selection_replay/coverage.csv)。
- **新池 mixed** 只从 A 生成。[collective_b2.py](collective_b2.py) 包含 12 个限幅相关扭转、8 个旧式阈值定向、12 个铰链转动、12 个多尺度、8 个随机方向和 12 个弹性模态提案。铰链从跨界旧接触少、两侧各至少约五分之一链长的切点中抽取。单轴转动保持两侧片段刚性，二硫键闭合时容许补偿转动。多尺度分支另扰动局部主链和最多三个侧链。模态分支按弹性代价下链内位移大小选方向，分三段重新估计约束和模态，优先推动相容的成组接触开合。这是小结构域内的片段近似，未验证真实多域铰链。
- 最大键长误差超过 10⁻⁷ nm、闭合失败或额外重原子压缩超过 0.05 nm 时拒绝。压缩量以起点距离和 0.24 nm 中较小者为基线，检查初距大于 0.22 nm 的重原子对。新池取消旧版 0.84 nm 远距截断，另查 Cα 手性和主链直线插值中非邻接顶点的最小距离。直线检查只是穿链风险筛查，不能证明真实路径可达。使用隐式溶剂，没有显式补水实验。

[筛选规则](shortlist.py)先用 [moment.py](../../internal/moment.py) 得到 8 个等权代表，按返回顺序截取前 6、4 或 3 个。探索逐个选择能补最多尚未覆盖缺口的候选，同分取编号最小者，排除已选和不合格者。没有正增益也按相同顺序填满。新池缺口为局部对照从未跨过 0.8 nm 的链内残基对，探索要求在两侧各跨过 0.03 nm。四槽策略使用八代表的前缀，未另做四点优化。不同池同时改变了候选和缺口定义，只有同池配额对照单独改变筛选。

<a id="test"></a>
## 什么算同一变化，怎样排除瞬时抖动

[存留判据](survival.py)对两端各排除三个残基，序号差至少 4。起点距离小于 0.77 nm 的对须到至少 0.83 nm，反向要求从至少 0.83 nm 到小于 0.77 nm。至少两对同向变化涉及至少四个不同位点，整条链的回转半径偏离 A 不超过 12%。原始、准备后及末三帧要有共同的变化对，不能用新出现的另一对替代。链内最大 Cα 位移按剔除链端后再做刚体配准计算。大幅条件只要求每次最大值都超过 0.30 nm，最大值所在位点可以不同。历史 560 对按旧版单阈值另算，合并种子时按域及位点对去重。

[原有投影](../../generation/produce.py)在约束下尝试下坡修正，失败则振幅减半，最多四档。每域每种子每池一套上下文，按候选编号升序，每个起点换速度，池内恒温器随机流连续。沿用 [system_md.py](../../internal/system_md.py) 的 ff14SB、OBC2、320 K、LangevinMiddle、摩擦 1 ps⁻¹、步长 2 fs。每 20 步存一次。八槽取第 20、40、60、80、100 步，四槽取第 40、80、120、160、200 步。多策略共用前缀。未把生成 A 到候选的跳跃计成连续时间。

追加复验从相同准备后坐标重启两次，每次 500 步。复验检查第 100、200、500 步结束的三个窗口，每窗都取最后三个相隔 20 步的样本。原分支和两条复验分支必须共享同一组变化。窗口之间容许离开再进入，不能据此推断连续驻留或独立再访。复验通过按原分支编号计数，另按准备后全原子坐标 SHA-256 去重。[复验详情](results/2026-12-29_B2_001/replicated.csv)

[accuracy.py](accuracy.py) 复用 [assess.py](../../internal/assess.py)。各槽等权、槽内五帧等权，只作误差诊断。分别与同协议的两条 10 ps 本机参考、异协议的五条 320 K 显式水长窗参考比较。初始接触和邻近新接触的平均绝对误差在 CSV 中为比例，乘 100 得百分点。逐位均方根波动量（RMSF）和回转半径（Rg）误差用 nm。各项均不高于参考互差才算联合通过。[120 个配额组合的逐阶段精度](results/2026-12-29_B2_001/accuracy.csv)中，两套参考最终均为 0/120。每域只列两种子的最小至最大值，不按帧数做显著性检验。

<a id="cost"></a>
## 怎样核算共享计算和等费用

| 任务，2026-12-29 | 新执行步数 | 墙钟秒 | CPU 核秒 |
|---|---:|---:|---:|
| [20 次候选池生成、筛选及写入](results/2026-12-29_B2_001/runs.csv) | 0 | 7.76 | 7.57 |
| [旧池校正](results/2026-12-29_B2_001/cross.clock.json) | 18,900 | 95.73 | 7.87 |
| [新池校正](results/2026-12-29_B2_001/mixed.clock.json) | 17,300 | 47.93 | 9.04 |
| [追加双初速复验](results/2026-12-29_B2_001/challenge/clock.json) | 36,000 | 139.33 | 7.49 |
| [停用评分](results/2026-12-29_B2_001/history/score-v0/analysis.json)及[更正评分](results/2026-12-29_B2_001/analysis.json) | 0 | 34.17 | 33.03 |

总计 72,200 步。生成计时从读入起点到名单落盘，主校正计至物理文件摘要完成，追加复验计至最后一组读回与落盘，不含开发和后续核验。GPU 进程墙钟包含主机操作，不能换算成纯内核设备时。两条 V17 任务同时运行，另有 E1 共享设备。[新池部分并发记录](results/2026-12-29_B2_001/concurrency.csv)和[追加复验采样](results/2026-12-29_B2_001/challenge_load.csv)未覆盖整个时段。无设备单价，不报货币开销或加速倍数。

单方案时间按[成本表](results/2026-12-29_B2_001/costs.csv)重组。每次计一次公用准备、生成、资格和代表筛选、缺口计算、该方案选位、落盘和上下文启动，再加所用候选的投影、积分与读回。若只用 100 步，扣掉后 100 步积分，仍保守计整个文件的检查与写入。共用的[五次历史准备](../../internal/results/controls.csv)合计 30.55 秒，本次未重跑。各方案不是单独启动的新进程，不可累加 120 行作为实际开销。

- **已具备历史缺口**时，按同池六方案最短完整耗时截断。只计按名额顺序能完整跑完的候选，不用未完成的尾段。该比较不含后续统一安排的双初速复验。
- **从零获取历史缺口**时，旧池含探索的方案另加本域前三轮生成和校正进程时间，五域合计 407.90 秒，未计下载和历史离线制表。新池只看 A。按 6–150 秒的九档[固定预算表](results/2026-12-29_B2_001/budget.csv)另算。新池每次统一给 10 秒时，8＋0、6＋2、4＋4 和全探索各留下 18、20、21、19 个名额。费用为当前共享设备的经验估计。

<a id="files"></a>
## 怎样回读结构和追溯版本

- [原始提案](results/2026-12-29_B2_001/proposals.parquet)与[轨迹分支](results/2026-12-29_B2_001/segments.parquet)均以表所在目录解析 data_path，offset 从 0 开始，默认 array_key 指向 ca_xyz，单位 nm。pool.npz 的 xyz 保留全原子候选。每个 md 文件另含 placed、全原子 xyz、温度和势能。复验文件只存 Cα、势能和全原子末帧。[review.csv](results/2026-12-29_B2_001/review.csv) 的 data_path 与 placed 可直接取准备后的全原子起点，位点对从 1 开始。
- [A2 父记录映射](results/2026-12-29_B2_001/parents.csv)按 [records.parquet](../../a2/v1/results/2026-12-29/run-01/records.parquet) 校验。沿用上游列类型，B2 的 split 为 development，A2 原件仍是 regression。保留相同 root_id，禁止跨集拆开。未知 pH、配体、装配保持空值，valid_population、valid_time、valid_force 全部关闭。有效结构仅表示通过本轮几何门槛。[交接程序](transfer_b2.py)
- 输入来源为 [mdCATH 固定版本与许可证](../../internal/METHODS.md#replay)和[源文件校验表](../../sampling/source.csv)。五份预热文件来自 [baseline.py](../../internal/baseline.py)，本轮直接保留上轮全原子起点。仓库基线为 `36ae852f164afec9d1c0d54aa8d03f21d1ec8626`，当时尚未提交的输入和实现以[逐文件摘要](SHA256SUMS)为准。[过程与修正](LOG.md) · [返回结论](../README.md)
