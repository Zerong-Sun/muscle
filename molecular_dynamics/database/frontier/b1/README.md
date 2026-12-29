# B1 状态边界复核｜45 个条件均保留连续坐标

2026 年 12 月 29 日，B1 完成扩展验证。**9 个结构域的 225 条轨迹中，尚无一对离散状态经得起全部复核。** 可向 C4 交付 [135 条留出轨迹的连续坐标](v2/results/2026-12-29/B1-v2/continuous.npz)。现有证据不足以给真实蛋白标注平衡占比、速率或等待时间。原始 25 个条件的[首轮结论](V1.md)和全部 v1 记录保留。

[整域检验](#evidence) · [最接近通过的条件](#decision) · [短轨与局部开关](#short) · [交接与复算](#handoff) · [来源](#sources)

<a id="evidence"></a>
## 运动缓慢，能否说明有两个稳态

在一个亚稳态内，局部运动应先松弛，分子经过更长时间才会离开。每个结构域、每个温度用两条副本拟合连续坐标，另外三条检验进入、驻留、退出和经对侧返回的再访。[45 个条件](v2/results/2026-12-29/B1-v2/summary.csv)中，34 个有较强的 4 ns 相关性，只有 1 个通过初筛，0 个通过全部复核。各副本共享平衡起点，实际分态准确率未知。

| 检验 | 观察结果 | 可以使用的证据 |
|---|---|---|
| [有已知答案的对照](v1/results/2026-12-29/02-controls/scores.csv) | 识别双态 10/10，反例误报 0/30。20 个驻留区间命中 16 个理论中位数 | 能筛查这批对照，寿命仍需另行校准 |
| [新增四域](v2/RECORD.md#whole) | 20 个条件都未过初筛，200 种划分都未通过全部复核 | 扩大了结构域范围，未增加同一分子的独立副本 |
| [区间和确认时长](v2/intervals/README.md) | 3,200 组新测试中，8 类场景有 5 类通过。再用新种子复查，快慢出口混合的反例从 199/200 例通过初筛降到 3/200 | 连续三帧才确认会漏掉短访问，须同时检查单帧口径 |

<a id="decision"></a>
## 为什么撤回 1kwgA03 在 320 K 的分态

三条留出轨迹均出现双向再访。按三帧确认，两侧驻留中位数为 45 ns 和 25 ns。只改成单帧确认，就降至 **12 ns 和 8 ns**。两种口径都可能有偏，不能任选一组当作寿命。[逐段记录](v2/results/2026-12-29/B1-v2/events.csv) · [区间](v2/results/2026-12-29/B1-v2/lifetimes.csv) · [单帧复查](v2/intervals/results/2026-12-29/I03-guard/md.csv)

[补读 320 K 和 348 K 的原轨迹尾段](v2/replicas/README.md)共 260 帧。320 K 的两次停留在 96 ns 和 68 ns 后结束，另一次持续至少 154 ns。延长窗口后，接触特征与主标签的交并比从 0.590 升至 0.630，仍低于 0.65。348 K 仍未通过初筛。没有找到可新增的同协议独立长轨迹。

<a id="short"></a>
## 短轨和侧链能支持什么结论

- [重新加水的 24 条短轨](v2/physical/README.md)覆盖 12 个起点，每个起点两条分支。1 ps 内，各保存帧都在原侧。只旋转坐标就能让一对末帧跨过核心阈值。结论限于短时局部可行。
- [36 个侧链候选](v2/RECORD.md#local)中 7 个通过初筛，0 个通过全套复核。另查 [B2、C5 与 A1](v2/transfer/README.md)，B2 的 17 个起点中 15 个支持短时局部可行。不同任务的起点和样本分开计数。

<a id="handoff"></a>
## C4 可接收什么，何时再复验

[states.json](v2/results/2026-12-29/B1-v2/states.json)记录 45 个模型及副本顺序，另列帧数不足的 Villin。连续坐标文件只含实数投影，未包含试分标签。四类训练许可均关闭。此前 [C3](../c3/v1/RECORD.md#handoff) 和 [C4](../c4/METHODS.md#handoff) 核查的是 v1 范围。

**下一轮只增加同协议独立生产副本。** 由 B1 在收到 320 K、348 K 每温度三条合格新轨迹后，沿用原模型及判据，逐温度检查再访、时间尺度分离和扰动稳定性。[新副本接收与复验程序](v2/intake/README.md)已用旧数据回放和重复切片测试。

仓库根目录运行 `.venv/bin/python -B molecular_dynamics/database/frontier/b1/v2/verify.py`。完整物理重算见[研究记录、成本与命令](v2/RECORD.md#replay)。

<a id="sources"></a>
## 依据与原件

[总计划 §B1](../../../../prd/dynamic_protein_generation.md#b1) · [分工表](../../../../prd/dynamic_protein_tracks.csv) · [mdCATH 协议](https://arxiv.org/html/2407.14794v1#S3) · [首批 source.csv](../sampling/source.csv) · [新增 external.csv](../d1/v2/transfer/external.csv) · [原判据](v1/PROTOCOL.md) · [v1 记录](v1/RECORD.md) · [v2 记录](v2/RECORD.md) · [v2 文件校验表](v2/LOCK.sha256)
