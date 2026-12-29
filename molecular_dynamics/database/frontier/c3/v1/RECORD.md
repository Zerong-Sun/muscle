# C3 v1 研究记录｜三套事件核的拟合、留出判断与复算

2026-12-29，本机 CPU。开发编号 `dev-001`，正式编号 `c3-001`。本轮完成可拒答的事件模拟器和三组合成验证。三组都找到了可同时预测下一态和等待时间的模型。**当前可交给下游的是合成反例、模拟器和判分方法。真实蛋白的状态与计时证据仍不足。** [一页结论](../README.md)

[研究过程](#log) · [反例与失败](#failures) · [输入资格](#handoff) · [成本与版本](#cost) · [复算方法](#rerun) · [文件与来源](#refs)

<a id="log"></a>
## 如何从观察记录得到判断

| 本机时间，UTC+8 | 操作和结果 |
|---|---|
| 22:02–22:07 | 按入口列出双阱 8 种、普通三阱和带记忆三阱各 24 种条件。分别实现基准抽样与候选模拟。基准反演累积风险，模拟器让出口时钟竞争，最早的事件给出等待和下一态。|
| 22:07–22:10 | 两份独立参考互比，共 24 对。[开发集](results/2026-12-29/dev-001/noise.csv)最差的一对出口总变差为 0.0581。双阱出口恒定，计算相关系数时出现除零警告，改为标记不适用。补上覆盖率、无记忆复合检查及快钟反例，锁定[预案](PROTOCOL.md)。|
| 22:11 | 先保存训练观察与全部预测，再对输入、程序和预测做 [SHA-256 校验](results/2026-12-29/c3-001/freeze.json)。独立进程检查后才生成留出发射，按相同入口评分。9 组主比较中 6 组可联合生成，3 组拒答。另 3 组快钟反例中 1 组仅报出口、2 组拒答。[逐项结果](results/2026-12-29/c3-001/decisions.csv) |
| 22:12–22:13 | 12 项单元测试通过。在全新临时目录复算，逐个数组、开发集、评分表和事件核均一致。两次预测冻结清单的 SHA-256 均为 `9973684fa49fa516d94b6302fcbbb3d43ed57c279703a0823e58177d132d0c22`。|
| 22:14–22:16 | 画出等待曲线，追加帧间漏检、比例区间和 B1/B3 资格检查。首次读取 B3 将无目标的空值转成整数时报错，修正后对单阱保留空值，对有目标的组统计删失，全部重读通过。补充检查与正式判据分开保存。|

**投入和统计单位。** 共 2,064,384 条已知入口的训练记录，其中 529,926 条到截止时仍未退出。另存 172,032 条入口时刻未知的首段。独立留出 2,752,512 条，三种模型及快钟反例共享同批输入和答案。每个入口、每次重复有 2,048 条留出发射。[逐次计数](results/2026-12-29/c3-001/controls.csv)与[随机流、样本量及阈值](results/2026-12-29/c3-001/protocol.json)可复核。

**怎样读时间。** 风险率是已停留至当前时刻的条件下，单位时间从某出口离开的概率密度。每段内风险率恒定，生存概率是累计总风险取负后的指数。给定入口，下一态 j 及其等待 t 的联合密度为生存概率乘 j 的风险率。首达时间按每个入口的平均等待，加上未命中时下一入口的期望剩余时间求解，目标态边界为零。基准还逐条模拟到实际命中。所有入口均刚进入时起算，不能解释为平衡抽帧后的剩余等待。

**怎样读区间。** 验收用 [scores.csv](results/2026-12-29/c3-001/scores.csv) 的 `upper95`。每次重抽保留全部入口与模型配对，以 24 次独立重复为样本，标准误固定为原始重复的均值标准误。普通双侧 95% 分位区间和相对指数模型的配对差仅作描述。逐入口表和曲线的上下界是跨重复均值的逐点 t 区间，不能作同时保证。等待预测区间回答单次等待落在哪里，其覆盖率按新发射计算。三者含义不同。

<a id="failures"></a>
## 哪些反例拦住了错误时钟

- **忽略删失。** 各入口等权时，双阱历史模型平均等待为 5.00，删除未退出样本后仅 2.34，留出为 5.01。普通三阱由 2.65 降至 2.10，带记忆三阱由 2.32 降至 1.70。将未知起点误作新入口，三组逐入口平均等待相对原拟合的绝对变化均值分别为 0.73%、2.32%、1.97%。这是本次截断设计下的敏感性。[controls.csv](results/2026-12-29/c3-001/controls.csv)
- **把正确出口配给错误时间。** 普通三阱逐入口打乱等待与出口的对应关系，二者边际分布不变，最差早退联合概率的误差均值达到 0.180。只将每条路径五个未来观测随机换序，三组最差时距总变差均值分别为 0.229、0.361、0.295，状态总数逐条不变。[对照结果](results/2026-12-29/c3-001/controls.csv)
- **漏掉入口记忆。** 在带记忆体系，入口 3 与 7 仅前一态不同，等待与顺时针出口指示量的实测相关系数分别为 −0.321 和 +0.282。历史模型预测 −0.316 和 +0.285。无历史的分段模型对两者都给出 −0.058。[entries.csv](results/2026-12-29/c3-001/entries.csv)
- **只看首尾两帧。** 对双阱，间隔 1 时，已退出的 144,985 条里有 13,056 条在观测时又回到原态，漏掉 9.01%。间隔 16 时漏掉 45.40%。检验的是同一批路径按不同间隔读端点的偏差，正式拟合使用精确事件时间。不能由此宣称能从稀疏帧恢复时钟。[frames.csv](audit/2026-12-29/frames.csv)
- **尾部数值限制。** 极少事件时，原始 t 区间下界可能为负，零次观测的区间还可能退化为零。补表按每个入口 49,152 次独立发射计算逐点 Wilson 95% 比例区间。普通三阱入口 0 在时间 20 无一仍停留，区间上界仍为 0.0078%。正式验收用曲线误差及其跨重复上界，不依赖这些逐点区间。[survival_wilson.csv](audit/2026-12-29/survival_wilson.csv)

<a id="handoff"></a>
## B1 和 B3 的哪些记录能交给时间模型

**本次放行 0 条。** [B1 的 25 个条件](../../b1/v1/results/2026-12-29/03-md/summary.csv)均为 `continuous_only`。其 [463 条访问](../../b1/v1/results/2026-12-29/03-md/events.csv)含 58 条左删失、42 条右删失，两个标志可同时成立。保留纳秒单位和原判定，不把候选边界当成确认的状态。

[B3 合成搜索 r01](../../b3/v1/synthetic/results/2026-12-29/r01/scores/discoveries.csv)的 768 次运行用力调用数衡量发现成本。有隐藏目标的 512 次中 178 次截至预算仍未确认目标，另 256 次单阱无目标。不得将力调用次数当作分子停留时间。[资格明细](audit/2026-12-29/evidence.csv)和[输入哈希](audit/2026-12-29/sources.csv)只对应这两份上游版本。

**22:19 补充交接。** [B1 换分组复核](../../b1/v1/results/2026-12-29/04-resplit/splits.csv)列出 25 个条件各 10 种划分。仅 1kwgA03、348 K 的一个非原定划分通过全部检查，原定 25 种均未通过。同一批副本反复划分不能计作独立确认。[B3 r01 的 297 条候选复验](../../b3/v1/results/2026-12-29/r01/scores/validation.csv)均有明确的 `valid_time=False`。两个补充来源均不进入 C3 拟合。[按条件和题目核查](audit/2026-12-29/upstream.csv)

后续接入遵循 [A2](../../../../../prd/dynamic_protein_generation.md#a2)。需有确认的状态边界、目标条件下连续有效的时间、入口和删失、独立发射或可核实的路径权重。合成核只认 `synthetic_time`，明确标记 `valid_physical_time=false`。外部单位、未知入口和年龄不在 0–10 的请求均拒答。对 `exit_only` 只在刚进入时给出下一态。

<a id="cost"></a>
## 运行成本和版本如何核对

[环境](results/2026-12-29/c3-001/environment.json)为 macOS arm64、Python 3.11.5、NumPy 2.4.6。Git 基线 `36ae852` 不含本轮新程序，以 [freeze.json](results/2026-12-29/c3-001/freeze.json) 的逐文件哈希定位正式实验代码。种子根为 2026122903。发射标识由体系、重复号、入口编号与该入口内的序号组成，重复号从 0 到 23。生成与留出不共享随机流。

| 环节 | 墙钟秒 | CPU 核秒 | 记录 |
|---|---:|---:|---|
| 开发参考互比 | 4.727 | 3.570 | [24 次](results/2026-12-29/dev-001/costs.csv) |
| 正式数据、拟合、模拟、写读与评分 | 34.884 | 34.479 | [521 条分项](results/2026-12-29/c3-001/costs.csv)，其中拟合和预测合计 25.440 墙钟秒 |
| 临时目录全量复算，含开发参考 | 41.740 | 39.110 | 外层进程计时，用户态 35.30 秒、系统态 3.81 秒 |
| 补充资格与稀疏帧核对 | 0.747 | 0.745 | [cost.json](audit/2026-12-29/cost.json) |

正式目录共 53,808,641 字节。正式两条命令外层墙钟为 35.328 秒，已含表中正式分项，不重复累加。GPU 用时 0，费用单价未知。其他研究同时使用本机，以上是研究复算账。代码开发、试跑、首次补充解析失败和文档整理未单独计时，不作同质量加速比较。

<a id="rerun"></a>
## 如何复算并保留原件

仓库根目录执行。前五条核对原件、做单元测试、重放两批补充检查和全量重算。全量重算写入临时目录。重画曲线另用装有 Matplotlib 3.8.2、宋体和黑体的系统 Python 3.9.6，主试验无需绘图库。

```sh
C3=molecular_dynamics/database/frontier/c3/v1
.venv/bin/python -B "$C3/verify.py"
.venv/bin/python -B -m unittest discover -s "$C3" -v
.venv/bin/python -B "$C3/audit/check.py"
.venv/bin/python -B "$C3/audit/upstream.py"
.venv/bin/python -B "$C3/verify.py" --replay
/usr/bin/python3 -B "$C3/plot.py" /tmp/c3-waiting.png
```

补充核对 2026-12-29 交付时的代码、文档和全部原件，可从仓库根目录执行 `(cd molecular_dynamics/database/frontier/c3/v1 && shasum -a 256 -c SHA256SUMS)`。C3 报告、总计划和新增索引链接已单独检查。全库 `molecular_dynamics/tests/check.py` 在其他目录的 `conditioned_protein_properties.md#L46` 处停止，该检查器将行号当作页面锚点。

单独检查冻结边界时，用以下命令在新目录写出预测，之后才评分。原运行目录不可覆盖。按模型顺序 `ctmc, semi, history, fast` 读取预测数组。训练数组前两轴为重复和入口，出口 −1 表示右删失，`known=false` 代表入态时间未知。留出第二轴按入口优先排列，每入口连续 2,048 个样本，`snapshots` 末轴依次是 1、2、4、8、16。

```sh
C3=molecular_dynamics/database/frontier/c3/v1
OUT=$(mktemp -d)/c3-replay
.venv/bin/python -B "$C3/freeze.py" "$OUT"
.venv/bin/python -B "$C3/score.py" "$OUT"
```

<a id="refs"></a>
## 代码与原始资料

- 需求和统计假设见 [dynamic_protein_generation.md](../../../../../prd/dynamic_protein_generation.md#c3)、[PROTOCOL.md](PROTOCOL.md)、[protocol.py](protocol.py)。竞争风险似然依据 [Andersen 等，式 1–3](https://bendixcarstensen.com/AdvCoh/papers/Andersen.2002b.pdf#page=3)。历史检查参考 [Wu 等，图 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC10964226/)（[PubMed 记录](https://pubmed.ncbi.nlm.nih.gov/38516972/)），首达起点与观测间隔参考 [Aristoff 等，第 3.4–3.5 节](https://arxiv.org/html/2607.19452v3)。
- 数据与拟合见 [benchmark.py](benchmark.py)、[samples.py](samples.py)、[develop.py](develop.py)、[kernel.py](kernel.py)、[predict.py](predict.py)、[freeze.py](freeze.py)。
- 评分与复核见 [score.py](score.py)、[storage.py](storage.py)、[simulate.py](simulate.py)、[verify.py](verify.py)、[test_kernel.py](test_kernel.py)、[test_release.py](test_release.py)、[audit/check.py](audit/check.py)、[audit/upstream.py](audit/upstream.py)、[plot.py](plot.py)。
- 正式输出见 [c3-001 原件目录](results/2026-12-29/c3-001/)、[manifest.json](results/2026-12-29/c3-001/manifest.json)、[kernel.json](results/2026-12-29/c3-001/kernel.json)、[survival.csv](results/2026-12-29/c3-001/survival.csv)。
