# 动态蛋白质研究进度｜B3 恢复位移后出现误报，B1 仍缺六条轨迹

截至 2027 年 1 月 1 日，[15 条研究分支](#git)的 21 个方向均已合入主线。**A1 的盲测工具和 A2 的证据索引通过本阶段验收。另有 6 项仅在合成体系通过，5 项局部通过，7 项未通过，1 项尚未启动设计。** 真实蛋白的跨稳态计时、可靠占比和等精度百倍加速均未证实。[阶段总结](dynamic_protein_summary.md)

**2026 年 12 月 31 日，[V29–V41 主线研究](../molecular_dynamics/database/frontier/b4_c1_c2/TRANSFER.md)。** 三个新增体系做 48 次新初速试探，19 次接受，15 条保持局部对侧，4 条通过三个副本整体检查，均为 1kwgA03 闭到开。单独缩短扰动后仅 1 条反向通过，未双向重现。有限库内权重可还原，连续体系仍缺构象覆盖。[成本](../molecular_dynamics/database/frontier/b4_c1_c2/TRANSFER.md#cost) · [计划](../molecular_dynamics/database/frontier/b4_c1_c2/TRANSFER.md#next)

**2026 年 12 月 31 日，[V22–V28 主线复验](../molecular_dynamics/database/frontier/b4_c1_c2/JOINT_SAMPLING.md)。** 第二轮 6 个深入候选有 1 个通过 1 ps 主判据。事后同档 3 个候选中，2 个在双初速下保持开放至 5 ps，但评分对参考副本敏感。没有等精度百倍证据。[轨迹与复核](../molecular_dynamics/database/frontier/b4_c1_c2/JOINT_SAMPLING.md#evidence) · [下一轮](../molecular_dynamics/database/frontier/b4_c1_c2/JOINT_SAMPLING.md#next)

**2026 年 12 月 31 日，跨态研究进展。** [V14–V21 联合实测](../molecular_dynamics/database/frontier/b4_c1_c2/EVENT_FRAMEWORK.md)在 1gcyA02 直接生成 16 条路径，8 条进入深入复验，局部保持 2 条，整体通过 0 条。单角度统计校正已通过，整蛋白跳跃仍无跨态接受。事件模型缺少完整双向训练事件。保留原主线评级。[下一轮计划](../molecular_dynamics/database/frontier/b4_c1_c2/EVENT_FRAMEWORK.md#next)

[六项复核报告](../molecular_dynamics/database/frontier/p0/v1/README.md) · [验收总览](#verdicts) · [逐项证据](#tracks) · [下一轮顺序](#next) · [验收清单 CSV](dynamic_protein_progress/2027-01-01-b1-v11-b3-v13.csv) · [研究计划](dynamic_protein_generation.md#map) · [B3 研究与验收](../molecular_dynamics/database/frontier/b3/v4/RECORD.md) · [D2 至 D4、E2 至 E4 交接](dynamic_protein_progress/2026-12-30-d2-e4-v2.md) · [Villin 五轮 GPU 实测](../molecular_dynamics/database/frontier/b4_c1_c2/README.md) · [B4、C1、C2 实验交接](dynamic_protein_progress/2026-12-30-b4-c1-c2.md) · [已知结论与在研事项](#results) · [GitHub 推送记录](#git) · [核对依据](#sources) · [合并前逐项快照](dynamic_protein_progress/2026-12-30.csv)

<a id="verdicts"></a>
## 哪些结果已经通过验收

按[原计划的质量和费用标准](dynamic_protein_generation.md#goal)及各方向的冻结方案复核。每项按当前要交付的能力归入一类。通过复算只说明原记录可以重现。下表的“通过”限于当前阶段，不能据此认定整个生成系统已达标。

| 验收判断 | 项数 | 方向 | 可以采用的范围 |
|---|---|---|---|
| 通过 | 2 | A1、A2 | 评测工具和证据索引可在原范围内使用。 |
| 合成通过 | 6 | B4、C1、C2、C3、C4、E3 | 仅在指定数学模型或合成过程达标，不能转为真实蛋白的时间、权重或加速结论。 |
| 局部通过 | 5 | A4、B2、C5、E1、E4 | 只采用表中列明的诊断、候选或工程能力。 |
| 未通过 | 7 | A3、B1、B3、D1、D2、D3、E2 | 已有试验触发停止条件，维持旧方案或撤回相应输出。 |
| 未启动 | 1 | D4 | D4 已做排序复核。按占比设计和独立功能验证尚缺输入。 |

**[B3 第十三轮](../molecular_dynamics/database/frontier/b3/v13/README.md)独立正题确认 0/4，对照告警 1/3。** hinge 位移恢复，未复现跨题几何命中，因 y01 告警淘汰。另封一正一对照。[B1 第十一轮](../molecular_dynamics/database/frontier/b1/v11/README.md)默认轨迹与原件吻合，短模拟不符要求。[上轮验收清单](dynamic_protein_progress/2027-01-01-b1-v10-b3-v12.csv)

早期分支状态按 2026-12-30 01:18:20（UTC+8）的合并前快照统计，E1 逐文件记录追加于 01:18:27。CSV 和 JSON 保留当时的提交号、状态和本地路径。[历史附件与 B3 归档](#local-files)列在文末。

<a id="tracks"></a>
## 1　逐项证据、限制与下一步

按建议优先级排列。P0 先做独立验证，P1 只做限量对照，P2 暂不追加专项预算。点击方向名查看原报告，点击“核对”查看关键依据，末列跳转至对应的下一步和验收条件。每项的负责人角色、输入、时限和判据见[研究计划](dynamic_protein_generation.md#map)和[任务分工表](dynamic_protein_tracks.csv)。表中数据来自 2026 年 12 月 29–31 日的研究归档，主线合并记录截至 12 月 31 日。各方向皆已合入，版本见[提交记录](#git)。

| 方向与报告 | 优先级 | 验收与范围 | 关键结果 | 问题与处置 | 下一步 |
|---|---|---|---|---|---|
| [A1 盲测与反例](../molecular_dynamics/database/frontier/b3/v13/README.md#protocol) | P0 | **通过** · 评测工具 | 工具自检 20/20、重排 52/52。七道盲题已揭盲，共 93 题仅限回归。[核对](../molecular_dynamics/database/frontier/b3/v13/results/2027-01-01/analysis/exposed.csv) | 另留一正一对照未发放。同机分进程隔离，未经第三方认证。 | [核查题组隔离](dynamic_protein_generation.md#next-a1) |
| [A2 数据与物理标签](../molecular_dynamics/database/frontier/a2/v2/README.md) | P0 | **通过** · 证据索引 | B3 共 3,810 次运行。扣除历史 870 条和完全重复 1,542 条，留 1,398 条审计索引。[核对](../molecular_dynamics/database/frontier/a2/v2/results/2026-12-31/01-p0/a2_sources.csv) | 原 6,673 条证据表不变，搜索步不得赋物理时间。 | [核新批次](dynamic_protein_generation.md#next-a2) |
| [A4 未见折叠泛化](../molecular_dynamics/database/frontier/a4/v2/README.md) | P0 | **局部通过** · 泛化风险复核 | 补 10 条短参照。原 50 对比较有 40 对在第三次重现，合并后 15/15 个告警组合仍在。[核对](../molecular_dynamics/database/frontier/a4/v2/results/2026-12-31/01-p0/a4_pairs.csv) | 新增单对告警未复现。44 题分 25 组，19 题家族待核，继续模拟复核。 | [排除近邻](dynamic_protein_generation.md#next-a4) |
| [B1 慢变量和状态边界](../molecular_dynamics/database/frontier/b1/v11/README.md) | P0 | **未通过** · 离散状态 | MDposit 默认轨迹 450 帧与旧副本吻合。另一库为 300 K 短模拟。原件 11,140 帧回放一致。[核对](../molecular_dynamics/database/frontier/b1/v11/results/2027-01-01/default_xtc.csv) | 未取得原平衡末态，320 K、348 K 各缺三条独立轨迹。部分目录仍受限。 | [核查运行来源](dynamic_protein_generation.md#next-b1) |
| [B2 大幅构象提案](../molecular_dynamics/database/frontier/b2/v3/README.md) | P0 | **局部通过** · 短时结构候选 | 旧长轨迹中 9/12 个起点重现同组接触并保持三帧，整体 0.10 nm 邻域为 0/12。[核对](../molecular_dynamics/database/frontier/b2/v3/results/2026-12-31/01-p0/b2_starts.csv) | 1kwgA03 三项接触均未保持。1 ns 取帧不能排除短暂进入。 | [核独立重达](dynamic_protein_generation.md#next-b2) |
| [B3 未知终态搜索](../molecular_dynamics/database/frontier/b3/v13/README.md) | P0 | **未通过** · 未知终态发现 | hinge 新题位移达标 1,524/1,536。公开留出首帧和末三帧保持同三对目标接触的家族由 3/13 增至 8/13。[核对](../molecular_dynamics/database/frontier/b3/v13/results/2027-01-01/analysis/summary.csv) | 盲测确认 0/4、对照告警 1/3，y01 六次运行告警。淘汰 hinge，保留 compact。 | [复查误报和保持](dynamic_protein_generation.md#next-b3) |
| [C5 溶剂与环境隐变量](../molecular_dynamics/database/frontier/c5/README.md) | P1 | **局部通过** · 环境效应 | Villin 0.2 ps 窗口中，换水后越界概率差的均方根为 16.67 个百分点，区间为 10.95 至 21.39。[核对](../molecular_dynamics/database/frontier/c5/v1/replication/results/2026-12-29/C5-check-002/environment.csv) | 超过 10 个百分点容差。只证实短时水环境影响，离子作用未定。 | [换起点复验](dynamic_protein_generation.md#next-c5) |
| [B4 已知端点的路径](../molecular_dynamics/database/frontier/b4/README.md) | P1 | **合成通过** · 已知端点路径 | 高势垒模型每法 262,144 条路径，分界法和精确条件法分别加速 65.87 倍和 80.23 倍。[核对](../molecular_dynamics/database/frontier/b4/v3/results/2026-12-30/B4-003/summary.json) | 公开题筛出 14/18 个候选，尚无真实通道或自然跨态时长。 | [核对通道](dynamic_protein_generation.md#next-b4) |
| [C2 带权分支与通量](../molecular_dynamics/database/frontier/c2/README.md) | P1 | **合成通过** · 分支通量 | 稀有三阱模型中，24 槽的两种逐步分支方案均通过两次固定精度复验。[核对](../molecular_dynamics/database/frontier/c2/results/2026-12-30/C2-003/confirm.csv) | 713 倍是均方误差与 CPU 秒乘积的改善。直接法复验不稳，不能报交付倍数。 | [检查稳态](dynamic_protein_generation.md#next-c2) |
| [C3 事件驱动模拟](../molecular_dynamics/database/frontier/c3/README.md) | P1 | **合成通过** · 出口与等待 | 带记忆弱变化组每入口从 1,536 增至 6,144 条后，可从入态计时的复验从 0/24 增至 24/24。[核对](../molecular_dynamics/database/frontier/c3/v3/results/2026-12-29/dose-003/decisions.csv) | 入口少时仍需拒答。合成样本量不能当作蛋白数据门槛。 | [检验历史依赖](dynamic_protein_generation.md#next-c3) |
| [C4 直接求解动力学量](../molecular_dynamics/database/frontier/c4/README.md) | P1 | **合成通过** · 到达概率与均时 | 三种合成过程的 10 组方法组合中 4 组通过，每种过程至少有一组达标。[核对](../molecular_dynamics/database/frontier/c4/v1/results/2026-12-29/C4-001/validation.csv) | 定向补样改善概率时可能损害时间。旧核查只有 25 个条件及 Villin。 | [更新适用清单](dynamic_protein_generation.md#next-c4) |
| [D1 条件构象生成](../molecular_dynamics/database/frontier/d1/README.md) | P1 | **未通过** · 未见体系生成 | 320 K 四个外部域的波动误差下降，新接触误差从 8.623 升到 9.259 个百分点。两组盲测各 0/8。[核对](../molecular_dynamics/database/frontier/d1/v2/transfer/runs/2026-12-29-D1-E02/results/ablation.csv) | 各组对照误报 3/4，等预算也未过。暂停扩库。 | [对照接触损失](dynamic_protein_generation.md#next-d1) |
| [E1 GPU 单步与短任务](../molecular_dynamics/database/frontier/e1/README.md) | P1 | **局部通过** · 短任务并行 | 同分桶并行节时 24.87%，20/20 对轨迹重现。两套参考分别通过 2/10 和 3/10 批，仅一批重合。[核对](../molecular_dynamics/database/frontier/e1/v2/results/2026-12-29/E1/qualified.csv) | 长轨迹能量漂移和集合误差未过。并行只用于候选，保留 V16。 | [核算合格成本](dynamic_protein_generation.md#next-e1) |
| [A3 实验与环境证据](../molecular_dynamics/database/frontier/a3/README.md) | P2 | **未通过** · 统一占比 | 散射和荧光联合约束后，15 个配对点中仍有 8 个允许短距构象从零到占多数。[核对](../molecular_dynamics/database/frontier/a3/v1/results/2026-12-29/run-01/bounds.csv) | 核磁 9 次逐项剔除仍不相容。仅报告可辨识范围。 | [核对留出读数](dynamic_protein_generation.md#next-a3) |
| [C1 平衡权重校正](../molecular_dynamics/database/frontier/c1/README.md) | P2 | **合成通过** · 占比校正 | 32 个快变量按精确条件分布还原时 512 点通过。全维扩宽到 8,192 点仍失败。[核对](../molecular_dynamics/database/frontier/c1/multi/results/summary.csv) | 真实体系缺少可核验的正反概率。续跑抽样权重不能充当平衡占比。 | [审核权重](dynamic_protein_generation.md#next-c1) |
| [D2 自适应分配算力](../molecular_dynamics/database/frontier/d2/README.md) | P2 | **未通过** · 算力分配 | 1,777 个历史提名中首次通过 611 个，两次都过 427 个。两档合成题均分的召回率均最高。[核对](../molecular_dynamics/database/frontier/d2/v2/independent/paired.csv) | 第二次淘汰 184 个，单次费用与校准混记，不能据此削减复验。 | [分槽计时](dynamic_protein_generation.md#next-d2) |
| [D3 训练数据选择与蒸馏](../molecular_dynamics/database/frontier/d3/README.md) | P2 | **未通过** · 选样降本 | 192 组取样各拟合 5 种方案，共 960 次，另做 56 次等帧复核。6,400 帧档删掉整窗无接触片段后，新接触误差从 8.63 升到 27.38 个百分点。[核对](../molecular_dynamics/database/frontier/d3/v2/results/2026-12-30/r03/curve.csv) | 部分删窗改善静态误差却损失过线。等帧数不能替代等设备时。 | [核对选样成本](dynamic_protein_generation.md#next-d3) |
| [E2 推测执行与精确校验](../molecular_dynamics/database/frontier/e2/README.md) | P2 | **未通过** · 并发节时 | 四组逐步校正通过路径检查，末步校正 0/4。四线程比直接积分每批多用 68 至 311 毫秒。[核对](../molecular_dynamics/database/frontier/e2/v2/results/2026-12-30/r03/curve.csv) | 首粒子的 48 对路径摘要一致，只支持已测统计量。 | [重测开销](dynamic_protein_generation.md#next-e2) |
| [E3 并行等待与退出事件](../molecular_dynamics/database/frontier/e3/README.md) | P2 | **合成通过** · 并行退出统计 | 五档混合概率仅两档通过入口检查。这两档中固定调度通过 6/6 组，按出口抢先返回通过 0/6 组。[核对](../molecular_dynamics/database/frontier/e3/v2/results/2026-12-30/r03/gate.csv) | 未验证多机节时或真实蛋白的入口去相关。 | [核对入口差异](dynamic_protein_generation.md#next-e3) |
| [E4 事件存储与复算](../molecular_dynamics/database/frontier/e4/README.md) | P2 | **局部通过** · 证据回读 | 短轨迹 48 次、长接触记录 7,974 次过线均恢复。相对无损差分，前者多占 2.45%，后者少占 8.18%。[核对](../molecular_dynamics/database/frontier/e4/v2/results/2026-12-30/r03/summary.csv) | 长记录只有接触位串。首轮九帧无损力能复算不能证明事件窗可替换全帧。 | [复核索引](dynamic_protein_generation.md#next-e4) |
| [D4 反向设计与功能验证](../molecular_dynamics/database/frontier/d4/README.md) | P2 | **未启动** · 按占比设计 | 结构距离误差从 0.358 降至 0.151 纳米，温度排序却从 109/120 降至 95/120。[核对](../molecular_dynamics/database/frontier/d4/v2/coverage.json) | 已做排序复核。87 条实测没有一条关联模拟，未做新序列设计或独立功能实验。 | [查配对证据](dynamic_protein_generation.md#next-d4) |

<a id="results"></a>
## 2　哪些证据决定了下一轮投入

**状态边界对确认时长敏感。** 1kwgA03 在 320 K 下按连续三帧确认时，两侧驻留中位数为 45 和 25 纳秒。只改为单帧确认，就降到 12 和 8 纳秒。延长观察后，两套状态划分的交并比仍只有 0.630，低于 0.65。现有证据支持连续坐标，不能把某一组时长选作真实寿命。[B1 判定与原记录](../molecular_dynamics/database/frontier/b1/README.md#decision)

**三个结果分别回答不同问题。** B2 的 12 个起点说明局部接触变化曾短时保留。B3 检验只给起点时，能否找到未公开的终态。B4 给定两个端点，只检验能否连接。三者的样本和分母不能相加，任何一项都不能替代独立再访。[B2 复验](../molecular_dynamics/database/frontier/b2/README.md) · [B3 新题](../molecular_dynamics/database/frontier/b3/README.md#loss) · [B4 公开题](../molecular_dynamics/database/frontier/b4/README.md#protein)

**节省用时还要过精度关。** 显式水 Villin 第五轮计入准备后，直接法和筛选法分别用 68.761、60.635 秒。首次越界概率曲线的误差上界为 10.85 个百分点，超过 10 个百分点的上限。相对直接法的额外误差上界为 6.03 个百分点，也超过 3 个百分点余量。即使其他五项达标，这一轮仍不能给出等精度加速比。[计时](../molecular_dynamics/database/frontier/b4_c1_c2/README.md#v5) · [逐项门槛](../molecular_dynamics/database/frontier/b4_c1_c2/v5/analysis/gates.csv)

**结构误差下降没有带来更好的条件排序。** [六项第二轮复核](dynamic_protein_progress/2026-12-30-d2-e4-v2.md#results)中，D4 的温度排序正确率从 90.83% 降到 79.17%。E4 的接触和留出误差均在限内，但短轨迹未节省空间。详见[首轮对照](dynamic_protein_progress/2026-12-30-d2-e4.md)。

### 哪些结果可以直接沿用

[B4、C1、C2 的三项验收](dynamic_protein_progress/2026-12-30-b4-c1-c2.md#results)分别衡量已知端点间的路径、平衡占比和首次到达时间。B4 的速度比、C1 的样本数和 C2 的误差效率使用不同分母。真实蛋白暂不增加通道、平衡权重或时间标签。

- **评测已经能拦截错误。** [A1](../molecular_dynamics/database/frontier/a1/README.md) 的 52 组回放检验能否识别时间打乱。[B3 v2](../molecular_dynamics/database/frontier/b3/v2/a1_review/README.md) 对同一套 8 道正题和 4 道对照全部拒答。[D1 的 G1、G2](../molecular_dynamics/database/frontier/d1/v2/reviewer/README.md) 均命中 0/8，误报 3/4。零告警伴随全拒答时不能据此认定识别可靠。两次评测共用题库，不能合计为 16 道独立正题。
- **可用结构多于可用时序。** [A2 增量](../molecular_dynamics/database/frontier/a2/v1/results/2026-12-29/b2-01/ingest.json)使结构许可从 4,477 条增加到 4,931 条，片段内时差仍为 735 条。6,673 条包含原 5,128 条，二者不能相加。平衡占比、可复算力标签仍各为 0 条。[A3 核磁复核](../molecular_dynamics/database/frontier/a3/v1/results/2026-12-29/acceptance-01/nmr_lp.csv)也不支持统一权重。
- **生成训练已有否定结果。** [D1 外部留出](../molecular_dynamics/database/frontier/d1/v2/transfer/README.md)中，320 K 每域 8 支常规短轨迹，改用校正候选替代其中 4 支后，逐位波动误差从 0.03611 降至 0.03305 nm，邻近新接触误差从 8.623 升至 9.259 个百分点。两种费用匹配都未扭转结论。[A4](../molecular_dynamics/database/frontier/a4/v1/RECORD.md)复用 D1 的四个外部域，不能视作第二批独立验证。近邻警报提示需要复核，不能直接认定泄漏。

### 哪些工作仍在进行

**B3 改善了开发题的接触保持，新题仍未确认。** [第三轮失效复盘](../molecular_dynamics/database/frontier/b3/v4/diagnosis/README.md)后只改候选生成。h02 有两个种子通过全链确认，开发题入选点中有近邻的从 144/1,392 降到 0/1,392。[轨迹副本](../molecular_dynamics/database/frontier/b3/v4/replicas/README.md)按结构域计 0/2。原定晶体筛查无合格题，[探索题 c02](../molecular_dynamics/database/frontier/b3/v4/audit/README.md#blind)的另一条独立路径全链误差超限。[补充晶体组](../molecular_dynamics/database/frontier/b3/v4/RECORD.md#extra)的 a05 对照中，直接与混合组各 6/6 告警，涉及 22 对不同起点。暂不更换基线。

**三体系的[跨构象实验](../molecular_dynamics/database/frontier/b4_c1_c2/CROSS_STATE.md)只支持几何候选。** 1kwgA03 的局部坐标方案通过 3/8 条路径。1gcyA02 在排除施力对后为 0/16。腺苷酸激酶有条件重建的闭合端点延长至 5 ps 后为 0/3。没有等精度百倍加速证据。[结构文件](../molecular_dynamics/database/frontier/b4_c1_c2/v13/README.md#structure) · [下一轮计划](../molecular_dynamics/database/frontier/b4_c1_c2/CROSS_STATE.md#next)

**B4、C1、C2 的[联合实测](../molecular_dynamics/database/frontier/b4_c1_c2/README.md)已在显式水 Villin 完成五轮。** 共享初态后，384 条初速全部配对。从已备水坐标计，直接组 33.419 秒，筛选组 25.293 秒。加水准备后用时比 1.134。首达误差上界 10.85 个百分点，超过 10 个百分点的预定容差。1 皮秒侧链换向尚不能代表跨稳态跃迁。见[成本表](../molecular_dynamics/database/frontier/b4_c1_c2/costs.csv)和[下一轮计划](../molecular_dynamics/database/frontier/b4_c1_c2/README.md#next)。

**C 组的跨稳态时间结论还停留在合成过程。** [B1](../molecular_dynamics/database/frontier/b1/README.md)已交付 135 条留出轨迹的连续投影。[C4](../molecular_dynamics/database/frontier/c4/README.md#real)的旧核查只涉及早期 25 个条件和 Villin，不能代替对新 45 个条件的复核。[C3 的通量复核](../molecular_dynamics/database/frontier/c3/v3/results/2026-12-29/flux-003/scores.csv)显示，合成时间占比误差上界仅 1.72 个百分点时，平均首达时间和回注通量的对数误差上界仍为 0.175，超过 0.160 门槛。[C5](../molecular_dynamics/database/frontier/c5/README.md)换水引起的短时响应也不等同于跨态事件。

**E1、双交错网格和 V17 应分开比较。** 下表是 Apple M2 Pro 的阶段数据。正值表示耗时下降，不同任务的降幅不能相乘。

| 试验和依据 | 比较范围 | 已测结果 | 使用限制 |
|---|---|---|---|
| [E1 v2 X05](../molecular_dynamics/database/frontier/e1/v2/SHORT.md) | 5 域，20 条 10 ps 副本，同分桶串行对并行，含准备及复核 | 55.803→41.926 秒，省 24.87%，20/20 复现 | 历史参考过 2/10 批，同协议参考过 3/10 批，两种参考都过的只有 1 批 |
| [邻居表 N02](../molecular_dynamics/database/frontier/e1/v2/neighbor/README.md) | 水盒、Villin | 每次求力候选块均少 6.59% | 重建增加，累计写出块数分别多 13.35%、24.50%，保留原规则 |
| [双交错网格 K02](../molecular_dynamics/database/frontier/e1/v2/sweep/README.md) | Villin，19 组筛选后用 10 帧留出 | 相对力误差降低 54.20% | 1 ps 四对合计省时 2.51%，集合质量未通过 |
| [K03](../molecular_dynamics/database/frontier/e1/v2/results/2026-12-29/E1/K03/raw.zip) 和 [K04](../molecular_dynamics/database/frontier/e1/v2/results/2026-12-29/E1/K04/raw.zip) | 同一 Villin，V16 与入选双网格，分别 4 对 50 ps、2 对 1 ns | 进程合计 53.530→47.995 秒、500.561→446.093 秒，省 10.34%、10.88% | [1 ns 复验](../molecular_dynamics/database/frontier/e1/v2/LONG.md)用两个已有初态。初态 202 的能量斜率绝对值从 0.049 增至 2.493 kJ/(mol·ns)，双网格回转半径误差也超限 |
| [V17 插值排序](#local-6) | 4 个规模，2,685–17,734 原子 | 插值内核省时 7%–18%，52 帧同帧总力一致 | 50 ps 整段耗时变化区间均跨零。首批归档 6 条 1 ns，继续保留 V16 |

K03、K04 依据[计时设计](../molecular_dynamics/database/frontier/e1/v2/METHODS.md)，按归档内 `process.jsonl` 的运行序号关联各 `record.json`，核对退出码和初态后，分组累计 `wall_s`。统计范围不含训练和独立评测，不能替代全流程百倍验收。

<a id="git"></a>
## 3　哪些结果已经推送，哪些还留在本地

**2026 年 12 月 31 日，第十五条研究分支已合入主线。** [V29–V41](../molecular_dynamics/database/frontier/b4_c1_c2/TRANSFER.md)的 [归档版本 1c5029e3](https://github.com/Zerong-Sun/muscle/tree/1c5029e3546fa63f93c5863d8e3e8ed364226886/molecular_dynamics/database/frontier/b4_c1_c2)通过 51 项离线测试。四轮新增 232 条短轨迹，未在同一条件下通过双向重复验收。方向总数仍为 21。

**2026 年 12 月 31 日，第十四条研究分支已合入主线。** [V22–V28 联合研究](../molecular_dynamics/database/frontier/b4_c1_c2/JOINT_SAMPLING.md)在 1gcyA02 生成了两个保持开放 5 ps 的候选，但按单个参考副本评分时结论不一致。[归档版本 f0364d88](https://github.com/Zerong-Sun/muscle/tree/f0364d8828bca543562c5c6d4df5e207be24ae96/molecular_dynamics/database/frontier/b4_c1_c2)的 37 项离线测试通过。仍覆盖 21 个方向，尚无等精度百倍证据。

**2026 年 12 月 31 日，第十三条研究分支已合入主线。** [跨构象 V6–V13](../molecular_dynamics/database/frontier/b4_c1_c2/CROSS_STATE.md)与[联合框架 V14–V21](../molecular_dynamics/database/frontier/b4_c1_c2/EVENT_FRAMEWORK.md)均已归档。[分支版本 8ff7a51c](https://github.com/Zerong-Sun/muscle/tree/8ff7a51caeb8614284246a5d25c08fa78d2ae094/molecular_dynamics/database/frontier/b4_c1_c2)保留两阶段历史。合并前离线复核分别通过 35 项、50 项。主线仍覆盖 21 个方向。

**12 月 31 日 P0 复核。** [结果及代码 42d5fb63](https://github.com/Zerong-Sun/muscle/tree/42d5fb63486242115bd7ed3ed703683480ffd6b8/molecular_dynamics/database/frontier/p0/v1)记录本轮六项交付和失败原因，六项评级维持原判。

**2026 年 12 月 31 日，B3 第四轮已合入主线。** [合并提交 eb3d4904](https://github.com/Zerong-Sun/muscle/commit/eb3d4904b1065d313384e37e7b566ca918df23ec)保留了[研究分支最终版本](https://github.com/Zerong-Sun/muscle/tree/f30e52c57de2d7e183c1aa388b97748c01fa4143/molecular_dynamics/database/frontier/b3)的四轮原件、失败记录和审计结果。使用已存预测重新判分 3,810 次，含 2,940 次本轮运行和 870 次历史基线。另核对 540 次补充运行，五张审计表与原件逐字节一致。补充运行已计入 2,940 次。[主线清单](dynamic_protein_progress/2026-12-31-b3-main.csv) · [合并前快照](dynamic_protein_progress/2026-12-30-b3.csv) · [复算记录](../molecular_dynamics/database/frontier/b3/v4/RECORD.md#verify) · [补充审计](../molecular_dynamics/database/frontier/b3/v4/audit/EXTRA.md#extension)

**2026 年 12 月 31 日，第十一条研究分支已合入主线。** [合并提交 c0282bef](https://github.com/Zerong-Sun/muscle/commit/c0282bef18bc59bc88ddb836cfdfe1d1a0132a40)保留了 [research/d2-e4-20261230 的完整历史](https://github.com/Zerong-Sun/muscle/tree/a8034cb4d3bbd0ed72dde5a7bec84246da89cdaf)。本次新增 207 个文件，更新 5 份共享索引。两轮六项复跑的非计时结果均与归档一致，第二轮 13 次运行中 12 次完成评分，1 次解码失败的记录原样保留。[主线逐项清单](dynamic_protein_progress/2026-12-31-d2-e4-main.csv) · [复算与费用](dynamic_protein_progress/2026-12-30-d2-e4-v2.md#files)

**第二轮归档。** 2026 年 12 月 30 日 23:48:06（UTC+8）核对[报告、代码与数据](https://github.com/Zerong-Sun/muscle/tree/82532ec8f6db7de4532a38674af9f62294139132/molecular_dynamics/database/frontier)。本地复跑六项并核对 v11 覆盖统计，非计时结果均一致。[第二轮逐项记录](dynamic_protein_progress/2026-12-30-d2-e4-v2.csv)

**首轮归档。** 2026 年 12 月 30 日 23:15:52（UTC+8）核对远端 [research/d2-e4-20261230](https://github.com/Zerong-Sun/muscle/tree/research/d2-e4-20261230)，首批[数据和代码](https://github.com/Zerong-Sun/muscle/tree/33f2afdfa6571c9ef604e723509eaef9bbc42f2e)与本地一致。六项主实验已在分支检出的输入上复跑，非计时输出一致。[逐项补记](dynamic_protein_progress/2026-12-30-d2-e4.csv) · [首轮复算与费用](dynamic_protein_progress/2026-12-30-d2-e4.md#record)

第十条研究分支 [research/b4-c1-c2-villin-20261230](https://github.com/Zerong-Sun/muscle/tree/639e1c99ab2fdc989324a2df1d3746c575c1cf5b) 已合入主线，收录 Villin 五轮实测、复算材料、进度和后续计划。当时累计覆盖 14 个方向。

2026 年 12 月 30 日补记。第九条研究分支 [research/b4-c1-c2-20261230](https://github.com/Zerong-Sun/muscle/tree/d0956bcbf28364554f1d4c4b313ddc5948764d43) 已合入主线，包含 B4、C1、C2 的代码、实验原件、进度与计划。[三项交接](dynamic_protein_progress/2026-12-30-b4-c1-c2.md)列出验收界限。下表保留此前 8 条分支的快照。

合并前的[主线 36ae852](https://github.com/Zerong-Sun/muscle/tree/36ae852f164afec9d1c0d54aa8d03f21d1ec8626)使用 V16。[八条分支的合并结果](https://github.com/Zerong-Sun/muscle/tree/a7396a6e350b7e98ac41c390520e45ba0d5a8da1)保留了下表全部提交及其历史，含 B3 的[早期交接记录](../molecular_dynamics/database/frontier/b3/README-c3.md#decision)。本地 V17 首批长测（`938b21d`）、B3 新一轮实验和独立 pH 窗口分支均未纳入当时的八分支合并。表中链接锁定合并前的分支版本。

| 方向 | 研究分支快照 | 提交 | 已核对的范围 |
|---|---|---|---|
| A1、A2 | [research/a1-a2-20261229](https://github.com/Zerong-Sun/muscle/tree/a642f3c0d23ab4ef39569fa9e88c4e341591d87d) | [a642f3c](https://github.com/Zerong-Sun/muscle/commit/a642f3c0d23ab4ef39569fa9e88c4e341591d87d) | 封存题目、时间重排回放和原始证据索引。 |
| A3、A4 | [research/a3-a4-20261229](https://github.com/Zerong-Sun/muscle/tree/167eae6ad05e62745e9e1df499a4bb5b9c53bc13) | [167eae6](https://github.com/Zerong-Sun/muscle/commit/167eae6ad05e62745e9e1df499a4bb5b9c53bc13) | 实验约束、来源核查、结构迁移评测和换初速复核。 |
| B1 | [research/b1-20261229](https://github.com/Zerong-Sun/muscle/tree/e6065d137ddb4fe5a009ec14cc025af857f039f5) | [e6065d1](https://github.com/Zerong-Sun/muscle/commit/e6065d137ddb4fe5a009ec14cc025af857f039f5) | 45 个条件的复核和连续投影。 |
| B2 | [research/b2-20261229](https://github.com/Zerong-Sun/muscle/tree/fd2e8ffb821972b110798c3b12daf862c007486b) | [fd2e8ff](https://github.com/Zerong-Sun/muscle/commit/fd2e8ffb821972b110798c3b12daf862c007486b) | 两轮报告和 12 个起点清单已核对，显式水复验见分支。 |
| C3 | [research/c3-20261229](https://github.com/Zerong-Sun/muscle/tree/54a25ee3d66e4eb7ae50fae4ea7c2c5d549a2c70) | [54a25ee](https://github.com/Zerong-Sun/muscle/commit/54a25ee3d66e4eb7ae50fae4ea7c2c5d549a2c70) | 事件模型 v3 的报告和增样复验。大型合成数组按说明重建。 |
| C4、C5 | [research/c4-c5-20261229](https://github.com/Zerong-Sun/muscle/tree/29e86957893d229e5293a31b359f4fd95d9b4a88) | [29e8695](https://github.com/Zerong-Sun/muscle/commit/29e86957893d229e5293a31b359f4fd95d9b4a88) | 三阱补样、协议拆分和换水结果。 |
| D1 | [research/d1-20261229](https://github.com/Zerong-Sun/muscle/tree/61635e426ead11d0b553df2ed02e37e11438fc95) | [61635e4](https://github.com/Zerong-Sun/muscle/commit/61635e426ead11d0b553df2ed02e37e11438fc95) | 外部留出、训练消融和独立盲测。 |
| E1 | [research/e1-gpu-20261229](https://github.com/Zerong-Sun/muscle/tree/18a445605b1a0835ed0e701ec40785084a3576e3) | [18a4456](https://github.com/Zerong-Sun/muscle/commit/18a445605b1a0835ed0e701ec40785084a3576e3) | v1 报告及计时已核对。v2 六项抽查均一致。 |

- **E1 第二轮已推送。** [v2 汇总](../molecular_dynamics/database/frontier/e1/README.md)、短任务和长轨迹报告、X05 与 K04 原始归档以及成本表，6 项均与远端一致。01 时 18 分 27 秒追加[全部 314 个文件的核对记录](dynamic_protein_progress/2026-12-30-e1.json)，两版目录与远端提交逐文件一致。本次在临时副本运行 [check.py](../molecular_dynamics/database/frontier/e1/v2/check.py)，v1 和 v2 数据通过离线复核。复核确认已有结果可重算，不代表两版均满足物理质量门槛。
- **周边工作单列。** [pH 窗口分支](https://github.com/Zerong-Sun/muscle/tree/246ba29bfbcdc11ed8b4189301896466ee2cb67b)已包含[第二批复核](https://github.com/Zerong-Sun/muscle/blob/246ba29bfbcdc11ed8b4189301896466ee2cb67b/evaluations/2026-12-29/ph_window_followup/README.md)，新增 113 条证据，严格训练和独立留出均未增加合格组。它可补充环境与实验来源，不计入动态生成的 21 项或 MD 帧数。

<a id="next"></a>
## 4　按什么顺序复核

| 优先级 | 建议排期与方向 | 本轮需要做出的决定 |
|---|---|---|
| [P0 · 6 项](dynamic_protein_generation.md#p0) | B1 追查生产起点和独立副本，B2 复查候选重达。B3 核查局部重复误报和目标接触损失。A1、A2、A4 保管盲题并核查来源和近邻 | 保留连续坐标与原搜索基线。未过边界不计时，未确认或有误报不放行 |
| [P1 · 7 项](dynamic_protein_generation.md#p1) | C5、B4 查环境和路径，C2、C3、C4 复核统计量。D1 做等预算小试，E1 分摊合格批次成本 | 只在证据对应的体系和任务内采用。无边界时不计跨态时间，无盲测改进时不扩库 |
| [P2 · 8 项](dynamic_protein_generation.md#p2) | A3、C1 等独立读数与可核验权重，D2、D3 等可比成本，E2 至 E4 等设备、混合或存储条件变化，D4 等上游和配对数据 | 条件未变时保留原方案。D2 的分项计时可随已有任务采集，不另开专项 |

[复审节点与资源安排](dynamic_protein_generation.md#start)给出输入缺失、单项失败和预算不足时的处理。输入不足时先列明缺口，收到合格数据后再开始计算复验时限。

<a id="sources"></a>
## 5　统计范围与复查入口

**本轮复核依据。** [最新 21 项清单](dynamic_protein_progress/2027-01-01-b1-v11-b3-v13.csv)更新 A1、B1、B3，其余 18 项沿用[上轮清单](dynamic_protein_progress/2027-01-01-b1-v10-b3-v12.csv)。[冻结预测](https://github.com/Zerong-Sun/muscle/commit/554df759)先于揭盲。[本轮归档](https://github.com/Zerong-Sun/muscle/tree/21db967e7c1b84e432aa55e4fef88be46de52f0c/molecular_dynamics/database/frontier)保存了逐次结果、失败分析与复算脚本。

**上次评审的依据。** 截至 2026 年 12 月 31 日，逐项对照[主线原始报告](https://github.com/Zerong-Sun/muscle/tree/d36e6fb6e17bb7458d0b581022ab93b57c2aaf62/molecular_dynamics/database/frontier)、[调整前的研究计划](https://github.com/Zerong-Sun/muscle/blob/d36e6fb6e17bb7458d0b581022ab93b57c2aaf62/prd/dynamic_protein_generation.md)、[上一版进度](https://github.com/Zerong-Sun/muscle/blob/d36e6fb6e17bb7458d0b581022ab93b57c2aaf62/prd/dynamic_protein_progress.md)和[原任务表](https://github.com/Zerong-Sun/muscle/blob/d36e6fb6e17bb7458d0b581022ab93b57c2aaf62/prd/dynamic_protein_tracks.csv)。[逐项验收清单](dynamic_protein_progress/2026-12-31-review.csv)含 21 行，每行保留报告和证据路径。验收分类与优先级是本次评审判断，历史数值来自对应原件。未合入的在研材料不改变本表评级。

复核使用已有输出。检查了 [B1 边界与投影](../molecular_dynamics/database/frontier/b1/v2/verify.py)、[B3 记录与链接](../molecular_dynamics/database/frontier/b3/v2/check_release.py)、[B4、C1、C2 对照](../molecular_dynamics/database/frontier/verify_b4_c1_c2.sh)、[D2 至 D4、E2 至 E4 第二轮结果](../molecular_dynamics/database/frontier/verify_round2.py)及 [E1 归档](../molecular_dynamics/database/frontier/e1/v2/check.py)。B1 全原子部分只核对文件摘要。上次评审没有新增物理轨迹、盲测样本或功能测量。

- **本地口径。** [dynamic_protein_generation.md](dynamic_protein_generation.md)规定任务范围，[dynamic_protein_tracks.csv](dynamic_protein_tracks.csv)保留 21 个编号。研究数据以表中所引版本为准。早期[六体系 108 次试验](#local-7)仍为历史基线，只有 5 次进入时间预算、0 次四项共同达标，不与新版本的副本或题目重复累计。
- **合并前的远端记录。** 用 `git ls-remote --heads origin` 读取分支头，按提交号读取 Git 树，将报告和代表性结果与本地文件逐项比较。`git hash-object --no-filters` 可核对本地内容。快照中标记已推送仅表示所列文件在该提交中可核实，不表示全量附件已逐个复现、分支已合并或科学目标已通过。
- **快照原件。** [2026-12-30.csv](dynamic_protein_progress/2026-12-30.csv)列出每项的本地证据、建议动作和分支地址。[Git 文件核对记录](dynamic_protein_progress/2026-12-30-git.json)列出分支头、文件路径与对象编号。E1 分首轮和第二轮记录，统计时合并为一个方向。六项方向的[首轮](dynamic_protein_progress/2026-12-30-d2-e4.csv)、[第二轮](dynamic_protein_progress/2026-12-30-d2-e4-v2.csv)和[主线合并](dynamic_protein_progress/2026-12-31-d2-e4-main.csv)分别保留当时的状态。

<a id="local-files"></a>
### 历史附件与 B3 归档

以下路径相对于仓库根目录。[早期交接记录](../molecular_dynamics/database/frontier/b3/README-c3.md#decision)用于复核 C3 的输入。B3 的各轮记录现已纳入主线。其余历史附件沿用原路径。

- <a id="local-1"></a>[B3 v2](../molecular_dynamics/database/frontier/b3/v2/a1_review/README.md)
- <a id="local-2"></a>[第三轮结果](../molecular_dynamics/database/frontier/b3/README-v3.md)
- <a id="local-3"></a>[第四轮失效复核](../molecular_dynamics/database/frontier/b3/v4/diagnosis/README.md)
- <a id="local-4"></a>[v4 副本盲评](../molecular_dynamics/database/frontier/b3/v4/replicas/README.md)
- <a id="local-5"></a>[晶体预筛](../molecular_dynamics/database/frontier/b3/v4/crystal/SUPPLEMENT.md)
- <a id="local-6"></a>V17 插值排序见 `molecular_dynamics/gpu/diagnosis/V17.md`。
- <a id="local-7"></a>六体系 108 次试验见 `molecular_dynamics/database/frontier/internal/README.md`。


**本轮文件。** [dynamic_protein_generation.md](dynamic_protein_generation.md#map) · [dynamic_protein_tracks.csv](dynamic_protein_tracks.csv) · [2027-01-01-b1-v11-b3-v13.csv](dynamic_protein_progress/2027-01-01-b1-v11-b3-v13.csv)。21 份方向报告和对应的原始表格逐行列在[证据表](#tracks)。
