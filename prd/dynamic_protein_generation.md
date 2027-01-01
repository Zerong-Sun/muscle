# 动态蛋白质研究计划｜先验证状态边界与未知终态，再决定是否扩库

截至 2027 年 1 月 1 日，**[B3](../molecular_dynamics/database/frontier/b3/v13/README.md) 已恢复位移覆盖，但新题未确认且有对照告警。淘汰 hinge，保留 compact，优先查局部重复误报和接触损失。[B1](../molecular_dynamics/database/frontier/b1/v11/README.md) 仍缺原平衡末态或每温度三条独立轨迹。** 真实蛋白的跨稳态速率和占比继续留空，暂停批量扩库和按占比设计。

**[V29–V41 主线计划](../molecular_dynamics/database/frontier/b4_c1_c2/TRANSFER.md#next)。** 先补三个真实结构域各自缺失的接触，比较相同初速下的双向保持，按副本检验权重迁移。只有在非零整体命中池上重新计量短程校正收益，才扩大投入。[实验依据](../molecular_dynamics/database/frontier/b4_c1_c2/TRANSFER.md#tracks)

**[V22–V28 主线研究](../molecular_dynamics/database/frontier/b4_c1_c2/JOINT_SAMPLING.md)。** 先独立复核整体运动与扭转势，再评价有足够位移的双向接受、非零命中池上的自适应分配和通道并列。[分工与验收](../molecular_dynamics/database/frontier/b4_c1_c2/JOINT_SAMPLING.md#next)

**B4、C1、C2 主线复验。** [V14–V21 联合实测](../molecular_dynamics/database/frontier/b4_c1_c2/EVENT_FRAMEWORK.md)已完成。[下一轮计划](../molecular_dynamics/database/frontier/b4_c1_c2/EVENT_FRAMEWORK.md#next)先解决含氢排斥和未引导接触保持，再独立复验双向接受、预算分配和等待时间。 · [前期 V6–V13](../molecular_dynamics/database/frontier/b4_c1_c2/CROSS_STATE.md)

长期目标是给定序列和环境，生成可信的多种构象，并在证据允许时预测状态占比、变化方向与等待时间。成本只按双方达到相同质量时的完整开销比较。

[六项复核](../molecular_dynamics/database/frontier/p0/v1/README.md) · [按优先级执行](#map) · [何时继续或停止](#start) · [验收总览](dynamic_protein_progress.md#verdicts) · [六项第二轮交接](dynamic_protein_progress/2026-12-30-d2-e4-v2.md) · [Villin 五轮实测与后续计划](../molecular_dynamics/database/frontier/b4_c1_c2/README.md#next) · [最新研究进度](dynamic_protein_progress.md) · [B4、C1、C2 实验交接](dynamic_protein_progress/2026-12-30-b4-c1-c2.md) · [GitHub 推送记录](dynamic_protein_progress.md#git) · [静态模型的局限](#limits) · [本项目进展](#progress) · [目标与百倍口径](#goal) · [新模拟框架](#event) · [A 评测与数据](#a) · [B 跨态搜索](#b) · [C 数学与物理](#c) · [D 生成与学习](#d) · [E 计算与存储](#e) · [复算与来源](#refs)

2026 年 12 月 31 日，[15 条研究分支](dynamic_protein_progress.md#git)已合入主线，覆盖全部 21 个方向。[B3 第四轮](../molecular_dynamics/database/frontier/b3/README.md)完成归档，独立验收未通过。V17 长测仍在本地。[历史附件与 B3 归档](#local-files)列在文末。

<a id="map"></a>
## 1　下一轮先做什么，怎样验收

[优先复核 6 项](#p0) · [限量验证 7 项](#p1) · [暂缓新增投入 8 项](#p2) · [任务分工表](dynamic_protein_tracks.csv) · [逐项验收清单](dynamic_protein_progress/2027-01-01-b1-v11-b3-v13.csv)

**排期建议按依赖决定。** P0 直接约束新题可信度、状态识别或候选复核。P1 可用现有材料开展对照，涉及真实物理量的部分等待上游通过。P2 先沿用已验证的做法，只在表列条件出现后复议。与[上一版分工](https://github.com/Zerong-Sun/muscle/blob/d36e6fb6e17bb7458d0b581022ab93b57c2aaf62/prd/dynamic_protein_tracks.csv)相比，C2、C3、D1、E1 从 P0 调至 P1，A3、C1、D2、D3、E4 从 P1 调至 P2。其余 12 项不变。

C2、C3 等待可靠边界，D1、E1 尚未证明能降低合格样本成本，因此先限制试验规模。A3、C1 缺独立观测或可核验权重。D2、D3 没有稳定胜过原方案，E4 保留完整原件仍更稳妥。验收判断见[进度表](dynamic_protein_progress.md#verdicts)。

负责人栏为建议角色，具体人选待认领。时限从该项输入核验完成起算，不含等待外部资料的时间。P2 的时限只在重新启动后生效。下表的交付和判断条件是下一轮建议，沿用原有冻结判据的项目不改历史阈值。方向名可跳转至原方案，原始主次目标和停止条件保存在分工表中。

<a id="p0"></a>
### P0　先核验盲测、状态与候选

| 方向与原方案 | 建议角色与时限 | 输入或依赖 | 下一次交付 | 继续或停止条件 |
|---|---|---|---|---|
| <a id="next-a1"></a>[A1 盲测与反例](#a1) | 独立评测 · 48 小时 | 无 | 按 93 题排重，独立保管备用组和密钥，检查家族近邻与揭盲前回执。 | 自检全部符合预期，重排均能检出，泄漏或误报规则失效即暂停评分。 |
| <a id="next-a2"></a>[A2 数据与物理标签](#a2) | 数据工程 · 48 小时 | 无 | 对新批次核对运行号、母轨迹、用途及四轮文件，交增量与拒收表。 | 新增记录全部可追溯，跨组泄漏或给生成跳步标时间即拒收。 |
| <a id="next-a4"></a>[A4 未见折叠泛化](#a4) | 泛化评测 · 1 周 | A1 A2 | 核对新来源与 25 组的近邻关系，补母体、家族及训练暴露。 | 同源样本必须同组。来源不明单列，警报未解除时不得按置信度免算。 |
| <a id="next-b1"></a>[B1 慢变量和状态边界](#b1) | 统计物理 · 1 周 | A1 A2 | 跟进可核实的全体系平衡末态和新增运行日志，任一温度齐三条后复验再访、尺度分离和边界稳定性。 | 沿用原判据，独立再访、尺度分离和扰动稳定性须同时通过。缺副本或失败则只交连续坐标。 |
| <a id="next-b2"></a>[B2 大幅构象提案](#b2) | 几何算法 · 1 周 | A2 B1（定态时） | 固定 12 个起点，只换独立参照。优先核对 1kwgA03 三项从邻域外重达与存留。 | 从目标邻域外独立重达并通过 B1 的稳定性检查后才升为状态。仅有位移则仍作候选。 |
| <a id="next-b3"></a>[B3 未知终态搜索](#b3) | 稀有事件采样 · 2 周 | A1 A2 A4 B2，B1 复核状态 | 固定 64 选 6+2，比较同幅度不同方向，追踪局部重复误报、候选入选与首尾接触。跨题同段复现且无告警后再送评。 | 提名和复验预算不变。新题须有独立全链确认且对照零告警，否则保留原基线。 |

<a id="p1"></a>
### P1　限量验证，按条件交接

| 方向与原方案 | 建议角色与时限 | 输入或依赖 | 下一次交付 | 继续或停止条件 |
|---|---|---|---|---|
| <a id="next-c5"></a>[C5 溶剂与环境隐变量](#c5) | 分子物理 · 3 周 | A2 B1 | 只换出发构象，交第二起点的配对差异与区间。 | 下界仍高于 10 个百分点才确认该效应重现。跨过阈值则保留不确定性。 |
| <a id="next-b4"></a>[B4 已知端点的路径](#b4) | 路径采样 · 2 周 | B1 C5 | 仅在边界通过的体系核对独立路径，按环境交通道与未决清单。 | 须在独立起点和环境复现。无充分往返或通道依赖协议时仅保留筛选结果。 |
| <a id="next-c2"></a>[C2 带权分支与通量](#c2) | 动力学采样 · 2 周 | A1 B1（真实计时） | 在带历史的连续对照中核对独立祖先数、守恒、稳态和首达误差。 | 两方法独立重复均达标才比总成本。权重不守恒、祖先不足或未稳态即停报速率。 |
| <a id="next-c3"></a>[C3 事件驱动模拟](#c3) | 随机过程 · 2 周 | A2 B1（真实计时） | 按入口交留出出口、等待、续推误差和拒答率，单列历史依赖。 | 联合分布、多时距和历史检验均过才报等待。否则只报合格的出口或拒答。 |
| <a id="next-c4"></a>[C4 直接求解动力学量](#c4) | 数值数学 · 2 周 | B1 | 用 B1 新版 45 个条件更新适用清单，交留出概率和平均时间的分项误差。 | 只在边界确认且独立参考精度足够时判分。两个量须分别过原阈值，不能外推整条等待分布。 |
| <a id="next-d1"></a>[D1 条件构象生成](#d1) | 生成模型 · 2 周 | A1 A2 A4 | 固定样本、预算和种子，仅改接触损失，交分层配对区间和新盲评。 | 四项差值同时上界均不大于零且至少一项改善，几何有效率不降。有新题命中、零误报才复议扩库。 |
| <a id="next-e1"></a>[E1 GPU 单步与短任务](#e1) | GPU 工程 · 1 周 | A1 A2（质量复核） | 只延长短任务窗口，交两套参考下的合格批次和含准备、失败、复核的总成本。 | 逐批通过四项精度检查后才计产量。等质成本无稳定优势则不更换实现。 |

<a id="p2"></a>
### P2　保留现有方案，满足条件再启动

| 方向与原方案 | 建议角色与时限 | 输入或依赖 | 下一次交付 | 继续或停止条件 |
|---|---|---|---|---|
| <a id="next-a3"></a>[A3 实验与环境证据](#a3) | 实验数据分析 · 2 周 | A1 A2，同条件独立读数 | 取得同条件独立读数后，优先复核 288 K，交逐观测区间和留出误差。 | 共同满足误差带且留出误差不恶化才复议统一权重，否则继续拒绝点估计。 |
| <a id="next-c1"></a>[C1 平衡权重校正](#c1) | 统计计算 · 2 周 | A2 B2，真实赋权另需 A3 | 具备可核对概率后，用含遗漏区域的对照交权重覆盖、有效样本与偏差表。 | 按原占比和权重判据逐项复核。概率不可追溯、漏峰或权重集中时退回探索。 |
| <a id="next-d2"></a>[D2 自适应分配算力](#d2) | 运筹与学习 · 2 周 | B3 C2 的分项成本 | 下次 B3 或 C2 运行时按复验槽单独计时，保持提名顺序。 | 单价可分离后再作等成本比较。零误报且发现率同时超过均分与固定方案才升级。 |
| <a id="next-d3"></a>[D3 训练数据选择与蒸馏](#d3) | 学习算法 · 3 周 | D1 B3，独立留出与成本 | 取得可审计的采购成本后，仅改片段权重，交留出误差和完整事件保留表。 | 新接触、低频接触、校准的上界均不恶化且至少一项改善，并保留事件。否则保留全量。 |
| <a id="next-e2"></a>[E2 推测执行与精确校验](#e2) | 并行算法 · 3 周 | E1，目标计算成本变化 | 目标计算成本改变后再测，交接受长度、路径统计和两类耗时差。 | 三项误差上界均不超过 0.05，墙钟及 CPU 增量上界均小于零才替换直接积分。 |
| <a id="next-e3"></a>[E3 并行等待与退出事件](#e3) | 并行统计物理 · 3 周 | B1 C3 | 具备独立入口数据后，只改准备时长，交等待、出口偏差和准备开销。 | 两入口分布和出口概率差均小于 0.02 后再验四项误差，未过则停用并行时钟。 |
| <a id="next-e4"></a>[E4 事件存储与复算](#e4) | 数据系统 · 1 周 | A2，存储成本约束 | 存储成为瓶颈后只改索引，交含索引字节数、逐项回读和留出误差。 | 事件完整、两项误差上界均不超过 2 个百分点且体积更小才采用。力与时间证据受损就保留原件。 |
| <a id="next-d4"></a>[D4 反向设计与功能验证](#d4) | 设计评估 · 4 周 | D1 A3，同条件配对数据 | D1 和 A3 达标后先交同条件配对覆盖、独立读数及排序复核表。 | 具备可靠占比、可配对功能证据且独立排序改善才复议设计。结构误差下降不能替代。 |

<a id="limits"></a>
## 2　静态结构和现有生成模型分别缺什么

### 同一条序列可能对应不同问题

| 缺口 | 为什么常见测试会漏掉 | 对训练数据的要求 |
|---|---|---|
| 第二个稳定构象 | 单结构评分奖励最像参照的一帧。高置信度与结构多样性都不能证明另一状态存在 | 同一序列保留多个实验构象，盲测时藏起一个。以状态为单位计算召回和误报 |
| 环境依赖 | 换配体、装配体或溶液条件会改变占比。把开态和闭态从不同条件拼在一起，容易虚构自发转换 | 分开同条件多态、条件改变后的响应、组装改变。设置换条件而序列不变的成对测试 |
| 状态有多常见 | 结构库中观测次数受实验选择影响，生成器的频次也受解码偏好影响 | 保留条件、采样机制、权重和不确定度。只有坐标就只监督结构 |
| 跳转路径与等待时间 | 把一条轨迹任意重排，整组构象、平均接触、逐位波动和回转半径都可完全相同 | 保存连续片段、入口、退出、未退出的观察长度和时间单位。单独测短时及长时行为 |
| 未见家族 | 同源序列、相同母结构、不同温度的同一蛋白以及预训练模板都可能泄漏 | 以家族、拓扑、日期和条件分层留出，报告近邻基线、最难分组和拒答率 |
| 无明确离散态 | 柔性连接区和无序区可能是连续分布。强行聚类会生成虚假跳转 | 对比连续坐标模型，用散射和核磁观测检验分布，允许判为分态证据不足 |

**不能从静态数据唯一恢复时间。** 假设 A→B 的速率为 a，B→A 为 b，平衡时 B 的占比为 a/(a+b)。同时把两个速率乘 100，平衡占比不变，平均等待时间缩短为原来的 1/100。即使生成模型完美学到了全部静态分布，仍需时间证据确定这两个世界中的哪一个符合目标。

### 截至 2026 年 12 月，外部工作把问题推进到了哪里

- **静态预测的局限有独立证据。** [CASP16 多状态盲评](https://pubmed.ncbi.nlm.nih.gov/41147497/)检验实验上可区分的多种构象。[ProMiSE，ICML 2026](https://proceedings.mlr.press/v306/ku26a.html)将内禀、配体诱导和蛋白伙伴诱导的变化分开，发现模型容易漏掉内禀多态，也可能忽视上下文。[折叠切换研究，2024](https://www.nature.com/articles/s41467-024-51801-z)提示结构记忆会影响特定难例，不能推广成所有 AI 模型都失效。
- **集合生成已经有强基线。** [IDPFold2，Nature 2026](https://www.nature.com/articles/s41586-026-11440-4)用实验观测检验有序、无序及多结构域体系。[实验引导的 AlphaFold3，2026](https://www.nature.com/articles/s41587-026-03166-5)把测量直接纳入生成。我们应和这些方法比较适用条件内的结果，另留一种独立观测检验。拟合实验平均值仍可能对应多种构象集合。
- **生成未来构象已有直接竞争方案。** [BioEmu2，2026-11 预印本，图 3](https://arxiv.org/html/2611.27924v1)同时支持结构、集合和给定起点的动态生成。作者报告在其蛋白和蛋白复合物测试中，约覆盖 MD 所见状态的一半。已覆盖状态的自由能误差和遗漏率必须并列看。[ProtWorld，2026-12 预印本](https://arxiv.org/html/2612.18259v1)在 450 K 留出结构域上用至多五次调用生成跨度为 500 ns 的预测序列。温度、输出间隔和状态误差都限制外推，不能据此折算室温物理轨迹的等精度倍数。
- **值得竞争的是证据链。** 给定单个起点，能否找到未展示的稳定状态，能否在物理验证失败时拒绝赋权，能否把珍贵的跨态样本转化为未见体系上的收益。近期预印本只作为候选基线和设计线索，未在本机复现。

<a id="progress"></a>
## 3　早期基线与最新研究进度

[逐方向进度表](dynamic_protein_progress.md#tracks)汇总本地实验、在研事项和分支交付。A 组已完成首轮核查，B3 仍在检验未知状态发现，C 组尚未给真实蛋白赋予跨态时间，D1 暂缓扩库，E1 保留 V16。下文保留原有基线，便于复算。

以下为 2026-12-29 的工作区快照，六体系结果采用当日追加 12 次定向提案后的 108 次归档。现有数据最直接支持**扩大候选覆盖、引入独立时间检验、接通生成训练**。目前的失败只说明给定方法和预算受限，不能证明体系一定存在第二态，也不能排除其他算法。

| 环节 | 证据和已完成工作 | 决策 |
|---|---|---|
| 直接生成加短 MD | [Villin 首轮](../molecular_dynamics/database/frontier/generation/README.md)在 M2 Pro 上从已准备好的 8,867 原子起点生成 64 个候选。含对照的 36 次中 13 次低于历史 3.7342 秒预算，四项精度联合通过 0 次。4×2 ps 组初始接触误差 2.90 个百分点，参考互差 1.83 | 先诊断遗漏的状态。最短组的 30–35 位接触完全缺失，两条参考分别有 90% 和 80% |
| 内坐标生成和跨体系 | [内坐标实验方法](../molecular_dynamics/database/frontier/internal/METHODS.md)已实现扭转、二硫键闭合、相关转动、筛选和自适应分配。[108 次运行](../molecular_dynamics/database/frontier/internal/results/costs.csv)中 Villin 22 次，另五个小结构域 86 次。仅 5 次达到各自时间预算，均在 Villin。[最终同协议四项通过 0/108](../molecular_dynamics/database/frontier/internal/results/scores.csv) | 新五体系的短窗仅 10 ps。对比 320 K 的 mdCATH 长窗还改变了力场和溶剂，不能把全部差异归给生成器 |
| 筛选与可达范围 | [五体系各两次的均值](#local-2)中，逐位均方根波动量（RMSF）误差从未形变四副本的 0.0356 nm 降至 moment 组 0.0222 nm，降幅 37.5%，参考互差 0.0139 nm。[10 ps 基线耗时与 moment 耗时之比](#local-3)的中位数为 3.16，未达到同等精度 | 两组同时改变了生成、筛选和分配。下一轮固定候选池和步数，逐项移除改动 |
| 采样与压缩 | [50,000 帧回放](../molecular_dynamics/database/frontier/sampling/README.md)取四条轨迹各首帧，初始接触误差 31.63 个百分点，看到答案再调权仍为 30.05，完整单轨迹对另一条为 12.18。[代表帧压缩](#local-4)从 1,600 帧到平均 42.24 帧，24/25 个条件通过。 [长短轨迹校正](#local-5)估算效率为 1.016–1.056 倍 | 压缩适合存储与训练。三项实验没有证明缩短生产轨迹可获得相同动力学 |
| GPU 底层 | [V16](../molecular_dynamics/gpu/diagnosis/V16.md)在 50 ps 配对中比 V14 少用 3.19% 进程时间。[双网格](#local-6)改善同帧力精度。[后续 loop](#local-7)正式段合计 2.5 ps，相对 V16 耗时中位下降 11.19%，前后半段波动大。[分类邻居表](#local-8)减少了候选检查 | 继续用 V16 做本机固定体系对照。候选数量、内核计时、完整任务成本分开报 |
| 进入学习与设计 | [性质训练代码](../properties/train.py)只接收一个接触保留比例。本机 v11 快照中，87 条记录、39 条序列、6 组，接触比例和运行号均为 0 条非空值。另 14 条文献观测均未关联具体运行。[复核口径](#local) | 当前接口没有表达状态、时间与权重的能力。应独立建动态生成数据表，再测对性质预测的增量。历史[逐位动态评分](#local-9)也未检验结构动力学 |

### 即使知道答案，调权能把错误补回来吗

把每帧的接触向量和回转半径并在一起。共同非负权重、总和为 1 所能生成的均值，必在这些向量的凸包中。让线性规划看到参考答案，求三类误差相对各自门槛的最小可能最大值。**下界大于 1，就应停止在这批固定帧上反复学权重。** 小于等于 1 仍需检验 RMSF、可实现的权重和泛化。

[首轮下界](#local-10)在 13 个时间达标批次中最低为 1.261。[内坐标前三轮 96 次](#local-11)把每个体系所有分支的候选、初态、准备、试跑和最终帧合并，对本机参考，6 个体系中 3 个三项下界仍大于 1。[追加 12 次定向提案后](#local-12)，这样的体系减至 2 个。对外部长窗，5 个体系仍全都大于 1，范围 1.189–1.914。

Villin 的三项最优相对误差从 1.026 降到 0.970。但加回柔性，允许对并集的 1,169 个坐标任意非负调权，四项中至少有一项的误差仍达门槛的 1.342 倍。只用 560 个最终坐标，下界为 1.891 倍。[联合下界和可行上界](#local-13) · [数学推导](../molecular_dynamics/database/frontier/internal/ASSESS.md#joint)。这些限制只约束已经生成的坐标和既定指标。

### 新增筛选回放，刻意保留新接触是否更准

[逐阶段追踪表](../molecular_dynamics/database/frontier/internal/results/transfer.csv)记录五个结构域在外部长窗评价范围内，旧候选并集从未改变过接触状态的 560 对残基。定向提案使其中 31 对出现过另一侧，资格筛查后 28 对，挑选代表后 8 对，初始投影后 8 对，短试跑后 4 对，最后 3 对。最终 3 对中只有 2 对也在筛选后出现过。各阶段集合可能增减，接触变化没有一一保留。

在同一批候选上做[离线回放](../molecular_dynamics/database/frontier/selection_replay/check.py)。每域两个随机种子，每次从 64 个候选的合格子集中选 8 个。利用前三轮已知的覆盖缺口，每次挑能补最多尚未覆盖接触的候选，同分按输入顺序。选择过程不读参考占比。两种方案在相同的长窗参考上按八帧等权计分，先逐次算误差，再平均 10 次。[逐域名单](../molecular_dynamics/database/frontier/selection_replay/coverage.csv) · [逐次误差](../molecular_dynamics/database/frontier/selection_replay/pre_md.csv)

| 校正前的筛选方案 | 补到的接触变化对数，跨域合计 | 初始接触误差，百分点 | 邻近新接触误差，百分点 | RMSF 误差，nm | Rg 误差，nm |
|---|---:|---:|---:|---:|---:|
| 原方案 | 8 | 23.61 | 11.64 | 0.1766 | 0.0374 |
| 优先覆盖遗漏接触 | 27 | 24.34 | 11.94 | 0.1789 | 0.0382 |

**覆盖变多，四项平均误差均略升。** 新方案利用了既有多轮计算的历史，偏好罕见变化，填满余位也未优化代表性。该探索性回放未重跑 GPU，未比较校正后的效果，也没有证明接触变化属于新稳态。后续 [B2 实测](#b2)分开记录代表与探索名额，另计获得历史缺口的成本。

### 新增对照实测，打乱顺序后，原来的指标还能通过吗

参照 [Dynbench，2026-09 预印本](https://www.biorxiv.org/content/10.64898/2026.09.02.748111v1.full)的思路，本次用仓库的 [mdCATH 接触记录](../molecular_dynamics/database/frontier/sampling/observations.npz)另做了一个独立检查。对 5 个结构域 × 5 个温度 × 5 条副本，每条取 400 帧，在每个副本内随机重排整帧。程序逐对验证占有率完全相同。每条轨迹内先对残基对与相邻帧取平均，再等权平均副本和 25 个条件。[程序](../molecular_dynamics/database/frontier/time_order/check.py) · [逐条件数据](../molecular_dynamics/database/frontier/time_order/conditions.csv)

| 相邻保存帧间接触状态不同的比例 | 原轨迹 | 一次打乱 | 均匀打乱的精确期望 | 期望升高的条件 |
|---|---:|---:|---:|---:|
| 初始接触 | 10.33% | 22.55% | 22.51% | 25/25 |
| 邻近新接触候选 | 9.15% | 15.18% | 15.15% | 25/25 |

若 T 帧中有 k 帧接触，均匀重排后相邻两帧恰好不同的概率为 2k(T−k)/[T(T−1)]。按[原定义](../molecular_dynamics/database/frontier/sampling/README.md#design)用相隔至少 4 位的 Cα 对，接触阈值 0.8 nm，两组初距分别小于 0.8 nm 和在 [0.8, 0.95) nm 内。[mdCATH 原始方法](https://arxiv.org/html/2407.14794v1)的保存间隔为 1 ns。占有率实测不变，等权整帧集合的 RMSF 和平均回转半径也按定义不变。**本次只计算了接触量。** 接触抖动、展开和非平稳漂移都可影响结果，这组数不能换算成跨稳态速率。

<a id="goal"></a>
## 4　什么算成功，百倍怎么算

**一级目标是能在陌生蛋白上预测和生成动态集合。** 第一阶段以序列、明确环境和可选起始结构为输入，输出全原子构象、可区分状态、相对占比与可信区间。另设只给序列的更难测试，禁止暗用起始结构。第二阶段只在有时间证据的体系上增加条件转移、等待时间和代表性路径。第三阶段再用这些规律生成满足目标状态分布的序列。每一层均可独立交付。

**二级目标是降低合格训练数据的成本。** 首轮比较同成本是否增加有效的独立状态和跨态事件。之后以 3 倍、10 倍、100 倍作逐级挑战，分别检验状态发现、占比、动力学和最终训练。即便未到百倍，能稳定改善未见折叠的生成质量，或在给定误差内节省一个数量级，也值得保留。以下是拟议验收规则，须在看测试答案前冻结。

| 要证明的事 | 首要指标 | 同时守住的底线 |
|---|---|---|
| 发现未知状态 | 在相同误报上限下，隐藏状态召回率、首次确认所花成本 | 有效几何、撤去引导后的存留与再访，单态反例不乱报。无证据的新状态单列 |
| 生成正确集合 | 状态概率总变差 ½Σᵢ \|pᵢ−qᵢ\|、稀态误差、条件改变引起的占比变化 | 未匹配概率单列，沿用两类接触、RMSF、回转半径 Rg，另报最差区域及独立实验误差 |
| 预测变化 | 多个滞后时间的条件概率、驻留生存曲线、首达时间对数误差 | 对时间打乱敏感，对帧率变化稳健。区分未知与零，校验区间覆盖及有证据的输出比例 |
| 改善下游生成 | 固定训练预算、模型大小、推理样本数，比较未见家族的生成精度与覆盖 | 每个难度层、最差组、跨种子稳定性、拒答与校准。不得靠跳过困难蛋白提高均值 |
| 降低成本 | 双方第一次同时满足质量标准时的总成本比 | 同输入、同物理目标、同输出密度、同硬件或锁定折算单价，另列真实耗时 |

### 统计判定和参照物

1. 先用开发集重复实验估计噪声，按科学用途定出每项可接受的最大退化 δ。参考自身误差若已大于这一尺度，先加独立重复或降级任务。若要求字面上的零退化，直接设 δ=0，证据不足就写未证实。
2. 约定损失越小越好，定义差值为候选减基线。以家族为外层、独立起点和完整谱系为内层做成对重采样。各主要指标的单侧 95% 同时置信上界都不超过相应 δ 才通过。优先报告完整差值区间，样本少时逐个列出，禁止按帧数计算显著性。
3. 参考答案、生产基线和外部证据分开。保留多次长程同协议模拟及其误差作为数值参照。生产对手包括调优原生引擎、本机 V16、同预算多副本、适用的加权采样和可运行的公开生成器。用满足同样标准的最低成本方案作为基线。方法看过终点时，对手也可见终点。另用未参与训练的真实测量检验物理模型偏差。

### 端到端核算

以一个达到质量要求的固定盲测任务包为单位，分别记录设备小时、CPU 核时、存储、总费用和从输入到验收的墙钟。总成本包含数据获取与预处理、溶剂化与平衡、代理训练与调参、生成、筛选、失败重试、短 MD、补采、权重和不确定度、写盘复读、独立核验及下游训练。分别列数据生成成本和全流程成本。共有参考库单列一次，生产需要读取答案或校准的费用必须计入生产。摊销同时给出首个体系、实际累计和盈亏平衡点，不用假想百万次复用摊薄。

- **百倍判定。** 加速比 S = 同质量基线总成本 / 候选总成本。首轮报告全预算曲线和失败率。质量过关且 S 的保守下界达到 100，才在对应任务上报百倍。任一方没过关就写预算内未达到，保留失败和耗时上限，不外推一个倍数。
- **实测给出的上限。** [Villin 最短 loop 组](../molecular_dynamics/database/frontier/generation/README.md#cost)三次平均总耗时 2.266 秒，积分 0.973 秒。保持其余流程不变，即使积分免费也只再快 2.266/(2.266−0.973) ≈ 1.75 倍，且该组精度未通过。历史 373.42 秒仅是较快的一条 1 ns 记录，另一条为 1,337.07 秒，硬件负载与日志不同。
- **数学约束。** 假设原成本中比例 f 可以加速 r 倍，额外开销占原成本 h，则新成本比例为 (1−f)+f/r+h。达到百倍要求它不超过 0.01。即使 r 无限大，保留成本加新开销也不能超过 1%。例如可变部分占 99.5%，加速 200 倍，加上 0.2% 验证成本，仅约 83.5 倍。这是算例。发现、筛选、校正往往共用计算，不能把各自最好的数字相乘。
- **训练端的硬上限。** 若固定训练、验证本身已占原总成本 5%，单靠数据生成改进，整个系统最多快 20 倍。应同时画两条曲线，一条固定训练成本看数据价值，一条允许蒸馏和缩短训练看总成本。

<a id="event"></a>
## 5　尝试以一次状态变化为模拟单位

**核心假设**是许多目标只需要知道蛋白在各状态停留多久、下一次从哪里离开，以及在两个状态内会出现哪些结构。若停留远长于内部松弛时间，可以把中间大量重复振动交给条件采样器，集中计算出入口和模型不确定的部分。高速局部振动、完整原子时间序列和强非平稳过程仍需专门模拟。

### 一次生成请求如何处理

1. **定义任务。** 固定序列、装配体和环境 c，记录起点 A。若要预测环境突变后的响应，输入还需包含原条件和切换时刻。
2. **提出未知状态。** 三支互相独立的来源并行，分别使用几何运动、生成模型和从 A 连续传播的物理路径。保留原始来源、否决与失败原因。生成器提出的 B 先记为候选。
3. **检验候选状态能否维持。** 在目标条件撤掉引导，换独立初速和溶剂微观状态，测逃回、局部松弛、再访。由独立评价者判断新结构是不是单纯链端摆动、碰撞、非目标解折叠或阈值抖动。
4. **分开计算占比和时钟。** 平衡分支恢复状态权重。动力学分支从真实连续路径或具有有效路径权重的入口样本学习下一状态和等待时间。直接从 A 生成 B 的计算用时不计作物理跳转时间。
5. **按请求解码。** 只要集合时按占比抽样。预测未来时先抽事件，再在状态内生成指定时刻的结构。只有请求路径且有验证时才补过渡段。缺条件、罕见入口或误差上升时调用物理计算，保留无法判断这一输出。
6. **把新证据回送训练。** 学生模型只学习允许使用的标签。评测集与开发回路隔离，不把学生自身的高置信输出自动升级为真值。

### 最小数学模型

设 i 为刚进入的状态，j 为下一个状态，h 包含上一个入口、运动方向和必要的溶剂信息。学习联合分布

$$
K_{ij}(dt\mid h,c)=\Pr(S_{n+1}=j,\ T_n\in dt\mid S_n=i,h,c).
$$

这是一种半马尔可夫模型，允许离开概率随已停留时间变化。另学状态内构象分布 `p(x | i, 已停留时长, h, c)`。若从任意时刻开始，要按已存活时长计算剩余等待分布，不能重置时钟。生成连续片段还需条件路径，逐帧独立解码仅可用于集合。

在平稳、遍历、平均驻留时间有限的模型里，若按进入次数统计的比例为 νᵢ，则按物理时间统计的占比为

$$
\pi_i=\frac{\nu_i\,\mathbb{E}[T_i]}{\sum_k\nu_k\,\mathbb{E}[T_k]}.
$$

两个状态交替出现，平均分别停留 9 ns 和 1 ns。进入次数各半，占比却是 90% 和 10%。若过渡段用时不可忽略，需另建路径状态或统一计入一次驻留。存在历史时在扩充的状态上计算，再汇总。非平稳条件下估计随时间变化的分布。

**能否省掉等待，取决于等待的统计规律能否被低成本确定。** 若每次独立尝试的命中率只有 1%，希望至少命中一次的概率达到 95%，至少需 ⌈log(0.05)/log(0.99)⌉ = 299 次。命中一次仍不能精确估计占比。共享祖先或相似的生成器还会减少有效尝试数。优先改进每次真正找到新状态的概率，并计入验证成本。

各个组件都有先例。拟检验的新组合是**不知道终态时开展探索、在物理证据足够时启用时钟、用未见体系的训练收益调度下一批模拟**。是否构成新算法和有无数量级优势要由消融和对照决定。

<a id="a"></a>
## 6　A 组先定义哪些证据值得训练

<a id="a1"></a>
### A1　用隐藏终态和伪跃迁检验评测

**[12 月 31 日首次复核](../molecular_dynamics/database/frontier/a1/v2/README.md)**　20/20 项自检、52/52 组时间重排通过。登记 B3 已暴露题 44 道，核对 9 份冻结预测。当时暂无独立新题与对照，旧题限回归。

**[12 月 31 日前次记录](../molecular_dynamics/database/frontier/b3/v6/README.md#freeze)**　工具自检 20/20、重排 52/52。B3 新增 5 道已评分题，共 49 道限回归。当时另封存一正一对照。程序同机隔离，未做第三方认证。[逐项依据](../molecular_dynamics/database/frontier/b3/v6/results/2026-12-31/02-audit/exposed.csv)

**[12 月 31 日上轮验证](../molecular_dynamics/database/frontier/b3/v7/README.md#cost)**　工具自检 20/20、重排 52/52。B3 两道备用题已揭盲，51 题仅限回归。当时无剩余封存题。同机程序隔离，未经第三方认证。[逐项依据](../molecular_dynamics/database/frontier/b3/v7/results/2026-12-31/analysis/exposed.csv)

**[12 月 31 日新一轮验证](../molecular_dynamics/database/frontier/b3/v8/README.md#protocol)**　工具自检 20/20、重排 52/52。七道独立题已揭盲，共 58 题仅限回归。另留一正一对照，未发放。同机分程序隔离，未经第三方认证。[逐项依据](../molecular_dynamics/database/frontier/b3/v8/results/2026-12-31/analysis/exposed.csv)

**[2027 年 1 月 1 日复核](../molecular_dynamics/database/frontier/b3/v9/README.md#protocol)**　工具自检 20/20、重排 52/52。新增七题已揭盲，共 65 题仅限回归。另留一正一对照未发放。同机分程序隔离，未经第三方认证。[逐项依据](../molecular_dynamics/database/frontier/b3/v9/results/2027-01-01/analysis/exposed.csv)

**[1 月 1 日追加复核](../molecular_dynamics/database/frontier/b3/v10/README.md#protocol)**　工具自检 20/20、重排 52/52。本轮七题已揭盲，共 72 题仅限回归。另留一正一对照未发放。同机分程序隔离，未经第三方认证。[逐项依据](../molecular_dynamics/database/frontier/b3/v10/results/2027-01-01/analysis/exposed.csv)

**[第十一轮联合复核](../molecular_dynamics/database/frontier/b3/v11/README.md#protocol)**　工具自检 20/20、重排 52/52。七道盲题已揭盲，共 79 题仅限回归。另留一正一对照未发放。同机分进程隔离，未经第三方认证。[逐项依据](../molecular_dynamics/database/frontier/b3/v11/results/2027-01-01/analysis/exposed.csv)

**[第十二轮联合复核](../molecular_dynamics/database/frontier/b3/v12/README.md#protocol)**　工具自检 20/20、重排 52/52。七道盲题已揭盲，共 86 题仅限回归。另留一正一对照未发放。同机分进程隔离，未经第三方认证。[逐项依据](../molecular_dynamics/database/frontier/b3/v12/results/2027-01-01/analysis/exposed.csv)

**[第十三轮联合复核](../molecular_dynamics/database/frontier/b3/v13/README.md#protocol)**　工具自检 20/20、重排 52/52。七道盲题已揭盲，共 93 题仅限回归。另留一正一对照未发放。同机分进程隔离，未经第三方认证。[逐项依据](../molecular_dynamics/database/frontier/b3/v13/results/2027-01-01/analysis/exposed.csv)

**2026 年 12 月 29 日，A1 v1 已封存。** [公开清单 split.json](../molecular_dynamics/database/frontier/a1/v1/results/2026-12-29/run-01/public/split.json)含 8 个可区别构象、4 个对照和另计分的 6 道已知端点路径题。排查既有 B3 试题后替换 6 组，保留同一实验内 2 个正例与 2 个对照。[评测回放](../molecular_dynamics/database/frontier/a1/README.md)中，14 项合成检验、52 组接触回放、20 项几何与隔离检查均符合预期。复制 A 作答命中 0/8，误报 4/4。这是评测负对照。随后 [B3 的 30 份独立提交](#b3)在全部发现题上拒答，命中 0/8、误报 0/4，尚无合格发现。[研究记录与判分命令](../molecular_dynamics/database/frontier/a1/v1/RECORD.md)

**首轮按三层验证。** 第一层使用能算出真值的双阱、隐藏第三阱、带隐藏慢变量的投影过程。第二层复用 Villin 和五个 mdCATH 小结构域做回归，验证工程和统计量。第三层从有独立证据的公开体系筛选 8 组可区别状态与 4 组对照作为可行性试验，覆盖域开合、局部重排、连续柔性和条件诱导。这些体系按几何可分性预筛，不能据此宣称泛化。

- 一人封存 B、状态专属接触、实验条件与判分脚本，另一人仅拿 A 和允许的环境信息。另设允许看 A、B 的路径题，独立计分。专门跑只改变链端、时间打乱、重复同帧、复制近邻、错误条件、均匀重赋权等对照。
- 对平滑运动和阈值附近的高频往返，检查评分是否误判多态。对本次时间重排，集合评分应保持，时间评分应能检出差异。若失败，优先修评分。相同物理条件下有正反例且可重复判分后，才锁定盲测清单。

<a id="a2"></a>
### A2　让每条记录说明自己可以教什么

**[12 月 31 日复核](../molecular_dynamics/database/frontier/a2/v2/README.md)**　B3 共 3,810 次运行。扣除历史 870 条和完全重复 1,542 条，留 1,398 条审计索引。原 6,673 条证据表不变，搜索步不得赋物理时间。

**2026 年 12 月 29 日，A2 v1 已完成来源审计。** [主表 records.parquet](../molecular_dynamics/database/frontier/a2/v1/results/2026-12-29/run-01/records.parquet)共 5,128 条，4,477 条通过结构筛查，其中 735 段可使用段内时差，平衡占比和力标签均为 0 条。[回读审计](../molecular_dynamics/database/frontier/a2/v1/results/2026-12-29/run-01/audit.json)拦截了 10 类异常。实验观测独立只读。另接入 B2 新模拟后，本地整合副本有 6,673 条，新增 454 条可用结构，未增加时间许可。[分体系结果](../molecular_dynamics/database/frontier/a2/README.md) · [字段与复算](../molecular_dynamics/database/frontier/a2/v1/RECORD.md)

**每条证据独立标记用途。** 先把现有 125 条轨迹的接触观测、生成失败例、几何候选和新模拟统一索引，另立只读实验表。禁用缺条件的跨来源自动拼接。参考[现有成本账本](../src/muscle_p0/ledger.py)和[数据对象](../src/muscle_p0/models.py)，新增动态记录，避免改坏性质模型。

| 数据层 | 必填信息 | 允许监督的量 |
|---|---|---|
| 身份与来源 | 序列哈希、链与位点映射、母结构、家族与拓扑、条件、配体、装配、温度、pH 及其缺失标志、许可证、版本、拆分 | 决定可比较范围，未知条件不得默认常温中性 |
| 候选与集合 | 坐标和单位、来源方法、有效性、状态定义版本、拒绝原因、候选概率是否可算、权重类型与误差 | 几何候选仅学结构。经验证的权重才可学指定分布 |
| 路径与事件 | 独立运行号、父子谱系、时间步与保存间隔、段起止、是否连续、入口、退出、删失、偏置与路径权重、力场和积分器 | 仅物理时间有效的连续路径或经论证的估计量可学动力学 |
| 可复算物理量 | 完整坐标、盒、拓扑、溶剂、能量和力、精度、单位、程序版本、种子或检查点 | 在相同协议下重算后用于训练力，Cα 快照不能代替全原子输入 |
| 任务与消耗 | 输入可见范围、数据清单、运行日志、失败次数、CPU/GPU 时间、费用、训练批次、权重来源 | 复算成本和追踪哪类数据真正有用 |

对每条记录显式保存 `valid_structure`、`valid_population`、`valid_time`、`valid_force` 四个独立标志。无观测时屏蔽损失。例子是从 A 突然生成 B 并短跑 2 ps，A→B 的跳转时间为空，B 之后的连续片段可描述该起点下短时响应，长期占比未知。回读时故意注入帧乱序、单位错误、温度错配和共享祖先跨集合，四类都要拦下。

<a id="a3"></a>
### A3　由独立实验约束物理模型

**2026 年 12 月 29 日，A3 v1 完成两组实验回放，暂停采用统一权重。** [15 个散射与荧光配对点](../molecular_dynamics/database/frontier/a3/v1/results/2026-12-29/run-01/observables.csv)中，散射指导生成使留出荧光效率平均绝对误差从 0.1996 降到 0.1026，3 点触发停止条件。两种观测联合仍有 8 点允许短距离事件从零到过半。[Yfh1 核磁回放](../molecular_dynamics/database/frontier/a3/v1/nmr/README.md)在预先选定的 288 K 出现留出误差上升。保留可行范围，不写入物理占比与速率。[结果与图](../molecular_dynamics/database/frontier/a3/README.md) · [复算](../molecular_dynamics/database/frontier/a3/v1/RECORD.md) · [独立复核](../molecular_dynamics/database/frontier/a3/v1/RECORD.md#acceptance)显示，逐一排除峰或温度的 9 次检验均未恢复相容性。

从具有同环境证据的多态样本出发，构建核磁共振（NMR）、小角 X 射线散射（SAXS）、距离分布等观测的前向计算。按实际测量方式做非线性转换后求平均，避免把平均距离直接代入非线性测量。与实验指导生成、无约束生成、只对现有帧最小改权三者比较。

**借鉴逆问题。** 在符合误差带的所有非负权重中，分别最小化和最大化稀态占比。若区间从近零覆盖到多数，实验只能约束某些特征。选择最能区分候选解释的另一种独立观测，先用公开数据回验。禁止用已拟合的测量证明泛化。若只有结构坐标，保留为状态存在证据，不推导比例和速率。

<a id="a4"></a>
### A4　验证模型是否依赖见过的结构

**[12 月 31 日复核](../molecular_dynamics/database/frontier/a4/v2/README.md)**　补 10 条短参照。原 50 对比较有 40 对在第三次重现，合并后 15/15 个告警组合仍在。新增单对告警未复现。44 题分 25 组，19 题家族待核，继续模拟复核。

**2026 年 12 月 29 日，A4 v1 完成分层评测，暂不主张零样本泛化。** [九域分组](../molecular_dynamics/database/frontier/a4/v1/results/2026-12-29/run-01/overlap.csv)得到八个连通组，跨训练与测试的 20 对无连边。按 2002 年末的结构发布日期回放，四个外部域上各替代方法相对近邻的接触误差差值区间均跨零。65 项全部作答，15 项自信上升且误差变大的现象在另一初速下重现，集中于两域。[A1 密封审计](../molecular_dynamics/database/frontier/a4/v1/sealed/README.md)另有 4/12 道盲题触发近邻复核，预训练暴露未知。[五种方法的分层结果](../molecular_dynamics/database/frontier/a4/README.md) · [复算](../molecular_dynamics/database/frontier/a4/v1/RECORD.md) · [独立复核](../molecular_dynamics/database/frontier/a4/v1/RECORD.md#acceptance)显示，预测与两轮评分分进程重放一致，计入初速变化后仍未确认稳定优势。

按新初速、新序列家族、新拓扑、资料截止日之后的新结构四层报告。条件外推另设一轴。先按母结构、同源关系和结构近邻形成连通组，再切分。相同蛋白的不同链、温度、副本、截短和衍生样本保持同组，专门的同序列条件试验另立清单。特征变换与状态模型只在允许的数据上拟合。

保存模板库、检索库、模型权重和训练数据日期，预训练暴露未知的结果单列。对比最近邻、无预训练几何模型、蛋白语言模型、物理模型和混合方案。若相似度下降时生成误差和自信程度一起升高，触发独立物理复核。报告锁定预算下的拒答率与覆盖率，避免只评回答的容易样本。

<a id="b"></a>
## 7　B 组解决怎样离开当前状态

<a id="b1"></a>
### B1　怎样判断真的到了另一个稳态

**[12 月 31 日首次复核](../molecular_dynamics/database/frontier/b1/v3/README.md)**　1kwgA03 在 320 K 的接触交并比为 0.630。仅几何能判侧的 342 帧中，228 帧来自 4 号。348 K 去掉任一副本仍失败。两温度各缺三条新副本，保留连续坐标。

**[12 月 31 日前次记录](../molecular_dynamics/database/frontier/b1/v4/README.md)**　1kwgA03 回放 11,140 帧。320 K 和 348 K 各新增 0/3 条合格轨迹。原带水结构与生产盒组合有 195 对水氧间距小于 2 Å。缺原平衡末态，只交连续坐标。[逐项依据](../molecular_dynamics/database/frontier/b1/v4/results/2026-12-31/02-source/restart.csv)

**[12 月 31 日上轮验证](../molecular_dynamics/database/frontier/b1/v5/README.md)**　原库 3,887 次提交中，1kwgA03 只有一个文件版本。320 K、348 K 仍各缺三条独立轨迹。MDRepo 的结构与原去水 PDB 摘要一致。未取得原平衡末态，保留连续坐标。[逐项依据](../molecular_dynamics/database/frontier/b1/v5/results/2026-12-31/history.csv)

**[12 月 31 日新一轮验证](../molecular_dynamics/database/frontier/b1/v6/README.md)**　核对 10 个来源及本机 117 个 NPZ。1KWG 复合物模拟为 300 K、20 或 100 ns。不符合原单域条件。未取得原平衡末态，320 K 和 348 K 各缺三条独立轨迹。[逐项依据](../molecular_dynamics/database/frontier/b1/v6/results/2026-12-31/schema.csv)

**[2027 年 1 月 1 日复核](../molecular_dynamics/database/frontier/b1/v7/README.md)**　补查七篇文献索引、三篇正文及两份旧归档。Harvard Dataverse 仍限流，DataCite 替代检索无命中。四篇全文及附件仍未查全。未取得原平衡末态，320 K 和 348 K 各缺三条独立轨迹。[逐项依据](../molecular_dynamics/database/frontier/b1/v7/results/2027-01-01/literature.csv)

**[1 月 1 日追加复核](../molecular_dynamics/database/frontier/b1/v8/README.md)**　补齐四篇全文和两份附件。识别并排除同名错配附件，未发现原平衡末态或合格轨迹。Harvard Dataverse 文件索引仍限流。320 K、348 K 各缺三条独立轨迹。[逐项依据](../molecular_dynamics/database/frontier/b1/v8/results/2027-01-01/files.csv)

**[第十一轮联合复核](../molecular_dynamics/database/frontier/b1/v9/README.md)**　复查原件、九个仓库历史和受限目录。11,140 帧回放一致，未取得原平衡末态或合格新轨迹。320 K、348 K 各缺三条。Harvard 文件索引限流，骨架库需授权，MDRepo 全量快照连接失败。[逐项依据](../molecular_dynamics/database/frontier/b1/v9/results/2027-01-01/replay/run.json)

**[第十二轮联合复核](../molecular_dynamics/database/frontier/b1/v10/README.md)**　核对五库历史、MDRepo 和 450 K 索引。原件回放 11,140 帧一致。新索引只匹配原批次 450 K。未取得原平衡末态，320 K、348 K 各缺三条独立轨迹。部分目录仍受限。[逐项依据](../molecular_dynamics/database/frontier/b1/v10/results/2027-01-01/links.csv)

**[第十三轮联合复核](../molecular_dynamics/database/frontier/b1/v11/README.md)**　MDposit 默认轨迹 450 帧与旧副本吻合。另一库为 300 K 短模拟。原件 11,140 帧回放一致。未取得原平衡末态，320 K、348 K 各缺三条独立轨迹。部分目录仍受限。[逐项依据](../molecular_dynamics/database/frontier/b1/v11/results/2027-01-01/default_xtc.csv)

**2026-12-29，B1 v2 完成扩展复核。** [9 个结构域的 225 条轨迹](../molecular_dynamics/database/frontier/b1/README.md)覆盖 45 个条件，只有 1kwgA03 在 320 K 通过初筛，全部复核后确认 0/45。[36 个局部侧链候选](../molecular_dynamics/database/frontier/b1/v2/RECORD.md#local)也未通过。Villin 短窗另行拒判。保留连续坐标供 C4 使用，不提供真实占比或物理时钟。

[延长原轨迹](../molecular_dynamics/database/frontier/b1/v2/replicas/README.md)补全两次停留，但接触特征仍未通过。三帧确认改为单帧后，320 K 两侧中位数从 45、25 ns 降至 12、8 ns。[24 次换水短模拟](../molecular_dynamics/database/frontier/b1/v2/physical/README.md)只支持 1 ps 内的局部可行性。下一轮固定模型和阈值，只增加[同协议独立长副本](../molecular_dynamics/database/frontier/b1/v2/intake/README.md)。

[states.json](../molecular_dynamics/database/frontier/b1/v2/results/2026-12-29/B1-v2/states.json) · [驻留、松弛及比值区间](../molecular_dynamics/database/frontier/b1/v2/results/2026-12-29/B1-v2/lifetimes.csv) · [逐段访问](../molecular_dynamics/database/frontier/b1/v2/results/2026-12-29/B1-v2/events.csv) · [连续坐标](../molecular_dynamics/database/frontier/b1/v2/results/2026-12-29/B1-v2/continuous.npz) · [过程、开销与复算](../molecular_dynamics/database/frontier/b1/v2/RECORD.md) · [首轮原件](../molecular_dynamics/database/frontier/b1/V1.md)

**先定义目标时间尺度上的亚稳态。** 分子在其中会先完成局部松弛，再经过更长等待才离开。用内部距离、主链扭转角、域间朝向、溶剂暴露和可用的水占位作特征，对比主成分、时间滞后独立成分和基于变分原则的慢模态。大位移未必慢，局部开关也可能决定整体跃迁。

先在开发集选状态核心区、最短持续时间、退出缓冲带和松弛诊断。记录首次进入、连续驻留、退出及独立再访。比较不同滞后、帧间隔、特征和边界，排除快速反复穿过边界的计数。报告存留时间相对状态内松弛时间的区间。只在新起点短期停留，标为局部可行。独立长段、再访或吻合条件的独立实验再支持状态存在。若离散划分不稳定，转 C4 连续表示。

<a id="b2"></a>
### B2　把局部扭转扩展到协同开合

**[12 月 31 日复核](../molecular_dynamics/database/frontier/b2/v3/README.md)**　旧长轨迹中 9/12 个起点重现同组接触并保持三帧，整体 0.10 nm 邻域为 0/12。1kwgA03 三项接触均未保持。1 ns 取帧不能排除短暂进入。

**2026 年 12 月 29 日，B2 已完成两轮开发实验和显式水复验。** 首轮[17 个起点](../molecular_dynamics/database/frontier/b2/v1/results/2026-12-29_B2_001/review.csv)中，15 个在两次独立补水后到 1 ps 末段仍保留指定变化。与两轮隐式溶剂结果逐对求交，得到[12 个可复核起点](../molecular_dynamics/database/frontier/b2/v2/results/2026-12-29_B2_002/supported.csv)，其中 11 个均保持大幅位移。共同保留的变化都是原有接触打开，未确认第二稳态。这批结构仅供后续复核，不能用于占比、跃迁时间或力标签。[结论和完整名单](../molecular_dynamics/database/frontier/b2/README.md) · [水中复验](../molecular_dynamics/database/frontier/b2/v2/water/README.md)

五个开发域各两个种子。首轮[两池 1,280 个候选](../molecular_dynamics/database/frontier/b2/v1/results/2026-12-29_B2_001/proposals.parquet)共用 265 条短跑。第二轮只改碰撞后的转角幅度。640 个提案的几何合格数由 314 增至 571。6 个代表加 2 个探索，每域每种子 20 秒，固定组有 10 个大幅起点通过两次复验，缩幅组有 9 个，跑满配额均为 11 个。两套参考下均无方案同时通过四项集合精度检查。保留固定方案，暂停沿缩幅方向扩量。[逐层损失](../molecular_dynamics/database/frontier/b2/v2/results/2026-12-29_B2_002/funnel.csv) · [等费比较](../molecular_dynamics/database/frontier/b2/v2/results/2026-12-29_B2_002/comparison.csv) · [提案](../molecular_dynamics/database/frontier/b2/v2/results/2026-12-29_B2_002/proposals.parquet) · [拒绝记录](../molecular_dynamics/database/frontier/b2/v2/results/2026-12-29_B2_002/rejections.csv) · [过程](../molecular_dynamics/database/frontier/b2/v2/LOG.md) · [复算](../molecular_dynamics/database/frontier/b2/v2/METHODS.md)

**原定方案。** 现有[主链提案](../molecular_dynamics/database/frontier/internal/TORSIONS.md)在最大位移超过 0.30 nm 时收缩，[闭环投影](../molecular_dynamics/database/frontier/internal/CLOSURE.md)用于保留二硫键几何。这个尺度适合作为局部对照。并排保留三种新选择。

1. **机器人运动学。** 把稳定片段作为刚体，按铰链轴转动，用逆运动学闭合环区，随后补侧链与溶剂。允许整体大幅开合，限制局部键长、手性和穿链。
2. **弹性与接触拓扑。** 沿低频集体模态分段走，每段重新估计约束。主动提出成组旧接触断开、新接触形成的候选。对比只跨单个 0.8 nm 阈值的[接触定向提案](../molecular_dynamics/database/frontier/internal/crossing.py)，核验是否只是阈值抖动。
3. **多尺度生成。** 对域间姿态、局部环和侧链分别采样，再恢复全原子。保留一支全随机或纯几何提案，测生成先验遗漏了哪些状态。

首轮固定 64 个原始候选和 4/8 个物理校正名额，再做同总成本比较。对 8 个名额，比较全部按代表性选、全部按缺口选、6 个代表加 2 个探索、4 个代表加 4 个探索。对探索槽只奖励短跑后仍存留的变化，不能用入选比例估计占比。逐层报告生成、筛选、准备、短程模拟后分别丢失多少状态。若原池缺 B，改生成。若筛后丢 B，改筛选。若补水或松弛后消失，查物理失配。不要仅为降低能量把大幅开合全部筛掉。

<a id="b3"></a>
### B3　只给 A，寻找从未展示的 B

**[12 月 31 日首次复核](../molecular_dynamics/database/frontier/b3/v5/README.md)**　v4 轨迹 0/3、补充晶体 0/3、探索晶体 0/1。回查 226 对，a05 误报在 6/6 个种子间有近邻支持。h02 仅限开发，c02 缺全链确认。该轮未新增盲评，保留原基线。

**[12 月 31 日前次记录](../molecular_dynamics/database/frontier/b3/v6/README.md)**　v6 新题盲评 450 次运行，三法各确认 0/3，对照告警 0/2。每法每道正题的 384 个原始候选均未进入距 B 0.14 nm 的范围。保留原基线。[逐项依据](../molecular_dynamics/database/frontier/b3/v6/results/2026-12-31/02-audit/methods.csv)

**[12 月 31 日上轮验证](../molecular_dynamics/database/frontier/b3/v7/README.md)**　回归 n05 原始命中 2/384，a05 告警从 12/30 降到 0/30。独立盲测两法各确认 0/1，对照告警 0/1。回归接触变化不足，新正题未进入目标半径。提名减少，保留原基线。[逐项依据](../molecular_dynamics/database/frontier/b3/v7/results/2026-12-31/analysis/cases.csv)

**[12 月 31 日新一轮验证](../molecular_dynamics/database/frontier/b3/v8/README.md)**　第八轮盲评 420 次，两法各确认 0/4，对照告警 0/3。新法保留至少三对目标相关变化的发射为 7/384，原法 10/384。两法每法 1,536 个原始候选均未进入目标半径。opening 仅有回归证据，保留基线。[逐项依据](../molecular_dynamics/database/frontier/b3/v8/results/2026-12-31/analysis/summary.csv)

**[2027 年 1 月 1 日复核](../molecular_dynamics/database/frontier/b3/v9/README.md)**　第九轮盲评 420 次。diffuse 和 compact 各确认 0/4、告警 0/3，目标接触保持为 8/384 和 7/384。两法各 1,536 个原始候选均未进入目标半径。保持目标接触的片段均未命中几何，保留原基线。[逐项依据](../molecular_dynamics/database/frontier/b3/v9/results/2027-01-01/analysis/summary.csv)

**[1 月 1 日追加复核](../molecular_dynamics/database/frontier/b3/v10/README.md)**　去掉 n05 后 cross 在 p07 同段命中一次，开发共 1/672。盲测 420 次，两法各确认 0/4、告警 0/3。另四道公开正题和四道盲测正题同段命中均为 0/384。p07 双复验均靠近起点，保留 compact。[逐项依据](../molecular_dynamics/database/frontier/b3/v10/results/2027-01-01/analysis/summary.csv)

**[第十一轮联合复核](../molecular_dynamics/database/frontier/b3/v11/README.md)**　同时去掉 n05、p07 后，clasp 在 14 道公开正题中仅两题有探索几何匹配。盲测 420 次，两法均确认 0/4、告警 0/3。盲题目标接触保持从 3/384 增至 16/384，同段命中仍为零。z07 两个有效候选未入选，保留 compact。[逐项依据](../molecular_dynamics/database/frontier/b3/v11/results/2027-01-01/analysis/summary.csv)

**[第十二轮联合复核](../molecular_dynamics/database/frontier/b3/v12/README.md)**　focus 让 z07 有效候选入选，首帧丢失三对目标接触。九道家族留出正题探索几何命中为零。盲测两法均确认 0/4、告警 0/3。focus 的 1,536 个原始候选均距起点不足 0.15 nm。保留 compact。[逐项依据](../molecular_dynamics/database/frontier/b3/v12/results/2027-01-01/analysis/summary.csv)

**[第十三轮联合复核](../molecular_dynamics/database/frontier/b3/v13/README.md)**　hinge 新题位移达标 1,524/1,536。公开留出首帧和末三帧保持同三对目标接触的家族由 3/13 增至 8/13。盲测确认 0/4、对照告警 1/3，y01 六次运行告警。淘汰 hinge，保留 compact。[逐项依据](../molecular_dynamics/database/frontier/b3/v13/results/2027-01-01/analysis/summary.csv)

**2026-12-30，[B3 v4](../molecular_dynamics/database/frontier/b3/README.md) 在开发题 h02 确认两次，独立验收未通过。** [本轮只改候选生成](../molecular_dynamics/database/frontier/b3/v4/PLAN.md)，每次仍用 5,120 步，每轮至多提名两处，每处复验两次。h02 直接组 2/6、混合组 0/6。两次确认均由提名半径外的两个起点重现。末三帧逐帧达到接触变化数量要求，与隐藏参照同向且持续的只有 1–2 对。29 道开发题中，1,392 个入选点里有近邻的从 144 个降至 0 个。[逐帧记录](../molecular_dynamics/database/frontier/b3/v4/RECORD.md#h02) · [分散程度](../molecular_dynamics/database/frontier/b3/v4/RECORD.md#diversity)

[轨迹副本](../molecular_dynamics/database/frontier/b3/v4/replicas/README.md)确认 0/3，按结构域计 0/2。[补充晶体](../molecular_dynamics/database/frontier/b3/v4/additional/README.md)确认 0/3，主版在 1/3 道对照告警。a05 的直接组与混合组各 6/6 告警，共用同一批种子。[原定晶体筛查](../molecular_dynamics/database/frontier/b3/v4/crystal/README.md)无合格题，修订排重后的探索组单列 0/1。c02 的另一条路径未满足全链距离。暂不替换上轮基线，不报告加速倍数。[逐次记录](../molecular_dynamics/database/frontier/b3/v4/results/2026-12-30/combined/discoveries.csv) · [复核与复算](../molecular_dynamics/database/frontier/b3/v4/RECORD.md#verify) · [补充审计](../molecular_dynamics/database/frontier/b3/v4/audit/EXTRA.md)

**2026-12-30，B3 v3 仅调整候选生成，原提名规则与复验预算不变。** [主版本](../molecular_dynamics/database/frontier/b3/v3/PLAN.md)按起点结构在协同开合与分散扭转之间选择。开发题 t10 混合组首次通过全链确认，6 个种子中有 1 个成功，用 2,560 步。两根起点相距 0.01904 nm，均已在提名中心半径内。[独立复核](../molecular_dynamics/database/frontier/b3/v3/audit/README.md)支持短时重现，尚无从邻域外再访的证据。

[第三轮新题](../molecular_dynamics/database/frontier/b3/README-v3.md#loss)的实验结构、轨迹和后加长链专项分别确认 0/6、0/4、0/2。主版本对照均无告警，补充版本在长链对照 h04 告警。长链题 h02 提名与两条复验的末三帧都匹配隐藏终态，但一条复验接触变化不足，亦无另一根重现。后续优先检验全链和活动区能否同时覆盖，保留 h02、h04 作为开发反例。未确认新题前不比较发现速度。[研究过程与复算](../molecular_dynamics/database/frontier/b3/v3/RECORD.md) · [逐次记录](../molecular_dynamics/database/frontier/b3/v3/results/2026-12-29/combined/discoveries.csv) · [逐帧复核](../molecular_dynamics/database/frontier/b3/v3/results/2026-12-29/review/frames.csv)

**2026-12-29，[B3 v2](../molecular_dynamics/database/frontier/b3/README-v2.md) 完成复验，全链发现目标未通过。** [A1 正式评分](../molecular_dynamics/database/frontier/b3/v2/a1_review/README.md)中，五种方法各跑 6 个种子，每份对 12 道发现题均拒答，几何命中 0/8、误报 0/4。另设[7 道隐藏题和 3 道对照](../molecular_dynamics/database/frontier/b3/v2/heldout/README.md)，原规则及放宽提名各跑 300 次。两版同样未确认 B，修订版在 1 道对照误报。放宽提名使精确 B 的事后可接纳数从 3/7 升到 7/7，但原始提案池未覆盖 B。据此决定第三轮保留原门槛，只改生成方式。[逐次总表](../molecular_dynamics/database/frontier/b3/v2/results/2026-12-29/discoveries.csv) · [按方法比较](../molecular_dynamics/database/frontier/b3/v2/results/2026-12-29/contrast/methods.csv) · [研究记录与复算](../molecular_dynamics/database/frontier/b3/v2/RECORD.md)

[同一物理协议的全原子局部试验](../molecular_dynamics/database/frontier/b3/v2/atomic/README.md)中，Villin 的 10 个独立参考取向里找回 4 个。另从 A 发射 6 条 30 ps 轨迹，第 5 位 −60° 和第 30 位 180° 各在两条中自发出现。没有合格的同轨迹往返再访。只供人工复查，暂不输出稳态占比、时间或力标签。[局部交接表](../molecular_dynamics/database/frontier/b3/v2/atomic/results/2026-12-29/scores/handoff.csv)

**首轮存档。** [v1 三批盲测](../molecular_dynamics/database/frontier/b3/archive/2026-12-29-v1.md)共 8 道隐藏题、4 道对照、360 次搜索。各法确认 0/8，最终告警 0/4。首批 9 段末三帧匹配未获提名。跨种子重复的 6 个候选各换 4 套初速，160 步时 23/24 通过，1,600 步时 0/24 通过。[逐次记录](../molecular_dynamics/database/frontier/b3/v1/results/2026-12-29/combined/discoveries.csv) · [成本](../molecular_dynamics/database/frontier/b3/v1/results/2026-12-29/combined/costs.csv) · [v1 复算](../molecular_dynamics/database/frontier/b3/v1/RECORD.md)

**原定方案。** 同一起点和总预算安排四组，分别为独立短 MD 重启、B2 直接生成再校正、连续路径的自适应界面搜索、生成与路径搜索结合。候选 B 只由探索数据定义，冻结后交给隐藏答案评分。已知答案不得用于设进度坐标、筛选或停止。

借鉴 [Infinit，2026-12 预印本](https://arxiv.org/html/2612.33877v1)，从 A 外缘按已有轨迹能到达的范围逐步推进。并行使用接触拓扑、相对姿态和慢变量三个进度尺度。从前沿保留成功和回退轨迹，分配一部分预算寻找完全不同方向，避免所有分支追逐同一条路。对照[自适应采样 REAP](https://pubs.acs.org/doi/full/10.1021/acs.jpcb.8b06521)。未知终点仍需要有信息的进度量，且无法保证遍历所有通道。

首轮记录独立发现数、首次确认成本、撤去引导后的存留、伪状态比例以及未发现的右删失记录。对不同随机种子重复，优先奖励物理复核成功且原池缺失的状态。若只找到散开的末端、破坏结构的碰撞或非目标展开，改进度量。若有独立证据支持未标注状态，交第三方审查，暂列未知。

<a id="b4"></a>
### B4　已知 A 和 B，求连接它们的通道

[V29–V41 主线进展](../molecular_dynamics/database/frontier/b4_c1_c2/TRANSFER.md#tracks)。补足 7–46、46–50、1–18 各自缺失侧，并在 1kwgA03 复核 23–3 开态保持。

[V22–V28 主线进展](../molecular_dynamics/database/frontier/b4_c1_c2/JOINT_SAMPLING.md#tracks)。四条新初速轨迹在合并参考下保持开放 5 ps，单用副本 4 时未过。先在独立参考组复核整体位移与含氢排斥。

**V14–V21 进展。** 按 [V14 与 V18 的复验](../molecular_dynamics/database/frontier/b4_c1_c2/EVENT_FRAMEWORK.md#joint)，下一轮同时检查氢原子、肽平面、撤力回折和未引导的接触。

**V6–V13 更新。** [跨域实测](../molecular_dynamics/database/frontier/b4_c1_c2/v9/README.md)中 3/8 条通过几何检查。先保证肽键闭合和撤力后手性，再验证稳定区之间的路径。

**2026 年 12 月 30 日联合实测。** [Villin 侧链独立参照](../molecular_dynamics/database/frontier/b4_c1_c2/v3/README.md)在 1 皮秒内确认 14/240 次局部换向。下一轮优先锁定在长轨迹中有独立往返的两个稳态，记录未决路径。

**2026 年 12 月 30 日，[合成路径通过，公开题仅筛选](../molecular_dynamics/database/frontier/b4/README.md)。** 高势垒每法 262,144 条路径，分界法 65.87 倍，精确条件法 80.23 倍。公开端点 14/18 个候选通过，通道对模型敏感。下一轮换环境和初速独立发射，检验通道能否复现。[验收与复算](dynamic_protein_progress/2026-12-30-b4-c1-c2.md#files)

比较最小能量路径初猜、几何插值、生成式桥接和转移路径采样。参考 [Gen-COMPAS，Nature 2026](https://www.nature.com/articles/s41586-026-11025-1)，用生成器提出中间结构，从中间点按目标条件发射多条无引导轨迹，记录先到哪个核心区。对没有到达任一端的轨迹保留未决比例，不能只拿快速命中的结果算概率。

到达概率 q(x) 表示从 x 在返回 A 之前先到 B 的概率，即 Pₓ(τᴮ < τᴬ)。q 接近 0.5 的位置是过渡区候选，不能当作新稳态。惯性显著时纳入速度，或明确速度的抽样方式。以留出发射的概率校准和多条独立通道为验收，不能从插值长度、发射成功率或生成频次直接估计跨态速率。

<a id="c"></a>
## 8　C 组用数学和物理减少必须计算的时间步

<a id="c1"></a>
### C1　哪些大步提案能恢复正确的平衡权重

[V29–V41 主线进展](../molecular_dynamics/database/frontier/b4_c1_c2/TRANSFER.md#tracks)。以 V38 为对照，在 64 fs 热扰动下检验双向接受、撤去引导后的保持和连续分布权重。

[V22–V28 主线进展](../molecular_dynamics/database/frontier/b4_c1_c2/JOINT_SAMPLING.md#tracks)。两步对称积分降低了 14/14 个配对起点的绝对积分误差，尚需检验非局部跳跃能否有效接受。

**V14–V21 进展。** [全原子提案](../molecular_dynamics/database/frontier/b4_c1_c2/EVENT_FRAMEWORK.md#physics)已能核算正反概率。下一轮先在独立起点获得双向有效接受，再检验整蛋白占比。

**V6–V13 更新。** [剔除施力对复核](../molecular_dynamics/database/frontier/b4_c1_c2/v11/README.md)通过 0/16。下一轮让生成与验收使用不同特征，另交可核查的正反提案概率。

**2026 年 12 月 30 日联合实测。** [独立增量复验](../molecular_dynamics/database/frontier/b4_c1_c2/v4/README.md)把联合误差上界从 5.80 降到 1.42，仍未达标。只校正新增观测。以留出残差方差和预测成本决定是否训练更大的提案模型。速度噪声权重不能解释为平衡占比。

**2026 年 12 月 30 日，[可解体系三轮验证](../molecular_dynamics/database/frontier/c1/README.md)。** 慢坐标宽覆盖并按条件恢复 32 个快变量时 512 点通过。全维扩宽到 8,192 点仍未过。真实体系缺少可核验的正反概率。下一轮留出未覆盖状态，检验快变量条件还原与反向密度。[验收与复算](dynamic_protein_progress/2026-12-30-b4-c1-c2.md#files)

**首选小体系中可算正反提案概率的实验。** 对给定目标密度 ρ 和提案 g，采用 Metropolis–Hastings 接受率

$$
\alpha(x,y)=\min\left(1,\frac{\rho(y)g(x\mid y)}{\rho(x)g(y\mid x)}\right).
$$

直接生成大步候选，先用廉价模型预筛，再用目标势能对预筛引入的比率做第二阶段修正。受约束内坐标要处理体积元、映射的雅可比及可能的多解。筛选、补水、投影和不可逆最小化若使正反概率不可得，就把输出限于探索。只按末态能量重新归一化通常缺少提案密度。

对照[Timewarp](https://arxiv.org/abs/2302.01170)与[序贯玻尔兹曼生成器](https://arxiv.org/abs/2502.18462)，在直接与分温度桥接两种方式间比较。记录状态间实际接受次数、正反重叠、最大单权重、有效样本量 (Σw)²/Σw² 和每设备小时的独立样本。即使权重看起来均匀也要外查缺失盆地。这类校正只支持目标平衡集合，接受步数没有天然的物理时间。

<a id="c2"></a>
### C2　用带权分支集中计算稀有跃迁

[V29–V41 主线进展](../molecular_dynamics/database/frontier/b4_c1_c2/TRANSFER.md#tracks)。以仅均衡方向为基线，先有非零整体命中再比较单位成本双向发现率、方差和失败费用。

[V22–V28 主线进展](../molecular_dynamics/database/frontier/b4_c1_c2/JOINT_SAMPLING.md#tracks)。双向配额降低局部估计方差，主指标全池仍为零。下一轮在有非零整体命中的新池复验发现效率和完整成本。

**V14–V21 进展。** [自适应分配与事件预测](../molecular_dynamics/database/frontier/b4_c1_c2/EVENT_FRAMEWORK.md#tracks)仍缺发现率优势和完整双向事件。新池先冻结来源与引导强度配额，并比较免短检的均匀策略。

**V6–V13 更新。** [延长复验](../molecular_dynamics/database/frontier/b4_c1_c2/v13/README.md)表明短时命中会消失。下一轮先确认同条件驻留与往返，再分配算力和估计通量。

**2026 年 12 月 30 日联合实测。** [共享检查点实测](../molecular_dynamics/database/frontier/b4_c1_c2/v5/README.md)恢复全部初态配对。加水准备后原始用时比 1.134，首达误差未过。下一轮用不同祖先数和同误差总用时控制预算，[禁止直接相乘各层倍数](../molecular_dynamics/database/frontier/b4_c1_c2/README.md#math)。

**2026 年 12 月 30 日，[三阱通量通过，交付倍数未定](../molecular_dynamics/database/frontier/c2/README.md)。** 24 槽每步分支两次通过。分层版在 576 槽的通量误差效率改善 713 倍，直接法在固定精度复验中一次未稳。下一轮在带历史的连续体系用同一回注规则复验。[验收与复算](dynamic_protein_progress/2026-12-30-b4-c1-c2.md#files)

从分布已知的 A 样本出发，按目标动力学传播，定期复制靠近稀有区域的轨迹并平分权重。合并时按相对权重随机留下一个并赋总权重。每次检查分区内加权观测的条件期望，保留共同祖先与随机流。未经校正的直接生成起点不能混进通量估计。

以均匀加权集合为对照，比较按几何分区、按到达概率分区、按剩余首达时间与局部方差分配三种策略。[最优加权集合研究，2026 修订](https://arxiv.org/abs/2504.21663)提供设计线索。在明确定义 B 后回注 A 的分布、达到源汇稳态且总概率归一时，通过流入 B 的单位时间概率通量的倒数估计相应平均首达时间。用已知真值的三阱模型校准偏差与区间，再比较相同总成本下的方差。谱系坍缩、回注条件改变或通量未稳定时，归档路径与不确定性，保持速率未定。

<a id="c3"></a>
### C3　实现可拒绝预测的事件驱动模拟器

**2026-12-29，C3 v3 完成逐次盲测，计时仍限合成过程。** [主试验](../molecular_dynamics/database/frontier/c3/README.md)隐藏分段点和是否需要入口历史。普通三阱每入口 384 条时，两种变化强度各 24 次均通过。带记忆弱变化组的出口与等待关联失准，在[新抽的 24 对复验](../molecular_dynamics/database/frontier/c3/v3/DOSE.md)中，把每入口记录从 1,536 增至 6,144 条，相关系数误差上界从 0.1584 降至 0.0604，新入态获准计时从 0 次增至 24 次。已停留 8 个合成单位时，仅 506/576 个组合允许续推。样本量结论限本试验。[主试验参数](../molecular_dynamics/database/frontier/c3/v3/results/2026-12-29/c3-003/kernel.json) · [留出等待曲线](../molecular_dynamics/database/frontier/c3/v3/results/2026-12-29/c3-003/test/survival.csv) · [配对复验区间](../molecular_dynamics/database/frontier/c3/v3/results/2026-12-29/dose-003/test/scores.csv) · [拒答、通量和交接记录](../molecular_dynamics/database/frontier/c3/v3/RECORD.md)

**2026-12-29，C3 v2 在隐藏分段点后通过了六组窗内合成检验。** [每组 24 次独立重复](../molecular_dynamics/database/frontier/c3/V2.md)，自动分段对下一状态、等待曲线和两者联合概率的误差，单侧 95% 同时上界最高分别为 4.30、4.97 和 5.38 个百分点，均在预设上限内。固定在时间 2 的对照没有一组能同时报出口和时间。两组双阱的训练记录完全相同，其中一组在观察窗外改变速率，长时留出检验失败，只报出口。上游交接的 26 个条件和 676 次提名均未提供可用的蛋白计时证据。[发布参数 kernel.json](../molecular_dynamics/database/frontier/c3/v2/results/2026-12-29/c3-002/kernel.json) · [留出等待曲线](../molecular_dynamics/database/frontier/c3/v2/results/2026-12-29/c3-002/survival.csv) · [逐项区间](../molecular_dynamics/database/frontier/c3/v2/results/2026-12-29/c3-002/scores.csv) · [研究记录与复算](../molecular_dynamics/database/frontier/c3/v2/RECORD.md)

**2026-12-29，C3 v1 已完成合成验收。** [三组各 24 次独立重复](../molecular_dynamics/database/frontier/c3/V1.md)中，双阱用指数等待、普通三阱用分段等待、带记忆三阱加入口历史，分别通过全部适用检查。带记忆三阱中，保留历史使最差出口总变差的单侧 95% 同时上界从 0.359 降至 0.041。双阱速率故意加倍时只报出口。[交接检查](../molecular_dynamics/database/frontier/c3/v1/RECORD.md#handoff)中，B1 原定的 25 个条件均未确认分态，B3 首批 r01 的 297 条候选复验均无有效时间标签。[kernel.json](../molecular_dynamics/database/frontier/c3/v1/results/2026-12-29/c3-001/kernel.json) · [留出等待曲线](../molecular_dynamics/database/frontier/c3/v1/results/2026-12-29/c3-001/survival.csv) · [逐项区间](../molecular_dynamics/database/frontier/c3/v1/results/2026-12-29/c3-001/scores.csv) · [过程、失败与复算](../molecular_dynamics/database/frontier/c3/v1/RECORD.md)

将[第 5 节](#event)落为三个依次加复杂度的模型。先做指数等待的连续时间马尔可夫链，再做非指数等待的半马尔可夫模型，最后加入入口方向、前一状态和局部水占位。比较同一初态下下一状态、等待时间及其相关性。对观察截止仍未退出、已知入态时刻的样本，用生存概率贡献似然，首段入态时刻不明的记录另作截断分析。

**最有区分力的反例**是两条路径进入相同结构区，因未观测的慢变量而从不同出口离开。测试给相同几何、不同历史时未来预测是否不同。比较从时间 t 的传播重复两次与直接预测 2t 的差异。只对宣称无记忆的状态要求转移矩阵满足复合关系，有记忆模型需连同历史和已停留时长一起推进。

在隐藏重复上核验多时距占比、退出通道、等待分布尾部、平均首达时间和置信区间。[非马尔可夫模型教程](https://pmc.ncbi.nlm.nih.gov/articles/PMC10964226/)和[两类转移矩阵研究，2026 预印本](https://arxiv.org/abs/2607.19452v3)提示平衡占比和源汇通量需要匹配各自的采样权重。若只有出口分类可靠，输出下个状态与未知时钟，保留原始片段。

<a id="c4"></a>
### C4　直接解到达概率和等待时间，能否跳过路径生成

**2026-12-29，C4 已完成合成验收和 B1 交接核查。** [首轮 10 组比较](../molecular_dynamics/database/frontier/c4/README.md#results)中，双阱两种方法、三阱条件转移、带方向记忆的游走加历史后通过。三阱伽辽金近似在留出位置失准，按残差和独立校准误差选择起点。相同新增步数下，[定向补样](../molecular_dynamics/database/frontier/c4/README.md#follow)比均匀补样将最坏概率误差从 4.09 降至 3.04 个百分点，最坏时间对数误差从 0.103 增至 0.125。扩大独立验证后通过本次容差。[B1 的 26 项输入](../molecular_dynamics/database/frontier/c4/METHODS.md#handoff)均未确认可用状态边界，不报真实蛋白的到达概率或时间。[首轮算子](../molecular_dynamics/database/frontier/c4/v1/results/2026-12-29/C4-001/operator.npz) · [残差](../molecular_dynamics/database/frontier/c4/v1/results/2026-12-29/C4-001/residuals.csv) · [复核判定](../molecular_dynamics/database/frontier/c4/v2/results/2026-12-29/C4-004/validation.csv) · [过程、失败与复算](../molecular_dynamics/database/frontier/c4/METHODS.md)

对满足马尔可夫条件、边界和目标动力学已知的过程，用生成算子 L 表示可观测量的瞬时变化。可解两个边值问题。

- 在 A、B 外解 Lq=0，边界 q(A)=0、q(B)=1，得到先到 B 的概率。
- 在 B 外解 Lm=−1，边界 m(B)=0，得到从各起点到 B 的期望时间。按目标起始分布对 m 积分得到目标首达时间。

先在低维有真值的势能面用网格解，再以短片段拟合少数基函数，比较离散状态、含历史的伽辽金近似和条件转移算子。参考[带记忆的动力学统计估计](https://arxiv.org/abs/2311.07881)。只对少数任务量使用这一近似，不能从两个函数恢复完整路径分布。按留出发射误差与残差共同挑选补样位置。若慢变量投影消除了关键记忆或两态之间无重叠路径，将求解器降级为采样导航。

<a id="c5"></a>
### C5　哪些环境自由度可以消去，哪些必须保留

**2026-12-29，C5 完成首轮协议拆分和水环境独立复验。** [六体系 15 组同窗配对](../molecular_dynamics/database/frontier/c5/v1/archive/README.md)显示，校正帧赋权会改变柔性误差。固定 Villin 同一出发构象与 0.2 ps 窗口，[48 对新水环境](../molecular_dynamics/database/frontier/c5/README.md#water)的局部越界概率差均方根为 16.67 个百分点，校正区间为 10.95–21.39，超过 10 个百分点容差。氯离子组只有 3 / 288 次判定不同，无法确认可忽略。单独改变隐式溶剂项或扭转项，96 对判定各自一致。观察期减半，越界率下降 54.17 个百分点。跨协议结果只供候选提案，不提供状态出口和时间标签。[首轮配对](../molecular_dynamics/database/frontier/c5/v1/results/2026-12-29/C5-001/paired.csv) · [复验配对](../molecular_dynamics/database/frontier/c5/v1/replication/results/2026-12-29/C5-check-002/paired.csv) · [协议偏差](../molecular_dynamics/database/frontier/c5/v1/results/2026-12-29/C5-001/protocol_bias.csv) · [研究过程、成本与复算](../molecular_dynamics/database/frontier/c5/v1/RECORD.md)

**优先拆开力场、溶剂与时间窗的影响。** 先固定同一体系、同一协议和同一观察窗口，比较短轨迹与生成校正。再分别改变溶剂表示、力场和窗口。每次只解释被单独改变的因素。对同一蛋白坐标采用不同水占位与离子微观状态，检验出口概率随环境变化是否大于统计误差。

- 以粗粒化势能或平均力引导域级探索，再有条件地补回侧链、关键水和其余溶剂。核对[粗粒化玻尔兹曼生成器](https://arxiv.org/abs/2602.10637v2)中的目标分布假设。匹配自由能仍可能误估摩擦与时间，必要时试广义朗之万方程的记忆项。
- 对项目关心的 pH 与温度，比较固定质子化、多个质子化状态混合与适用的[恒 pH 模拟](https://pmc.ncbi.nlm.nih.gov/articles/PMC11866755/)。高温展开样本可以提出候选，回到目标温度重新验证。不能把高温停留时间按统一常数折回常温。
- 对已知进度坐标，对比伞形采样、增强采样与无偏副本。用留出实验及跨协议差异裁决，参见[四种增强采样方法的独立比较](https://www.nature.com/articles/s41467-026-74165-y)。方法内部收敛仍可能给出错误物理结论。

<a id="d"></a>
## 9　D 组检验生成模型究竟需要哪些数据

<a id="d1"></a>
### D1　先证明新数据能改善未见蛋白的生成

**2026-12-29，D1 v2 完成扩展验证，四项联合验收未通过，暂停扩库。** [四个新域的独立留出](../molecular_dynamics/database/frontier/d1/README.md)中，同例数 G2 相对 G1 的波动误差均值下降，邻近新接触误差在新家族、新拓扑和 348 K 分别升高 0.550、0.720、0.581 个百分点。相同预期费用下仍然升高。[A1 独立盲测](../molecular_dynamics/database/frontier/d1/v2/reviewer/README.md)中，两组各为 0/8 命中、3/4 误报。真实占比只支持特定核磁协议的表观估计，时间预测只覆盖局部距离变化，未确认新稳态或长期时钟。

[模型卡](../molecular_dynamics/database/frontier/d1/v2/model_card.md) · [消融与新增预算收益](../molecular_dynamics/database/frontier/d1/v2/transfer/README.md#budget) · [全原子复核](../molecular_dynamics/database/frontier/d1/v2/physical/README.md) · [统一三输出合成检验](../molecular_dynamics/database/frontier/d1/v2/joint/README.md) · [过程、费用与复算](../molecular_dynamics/database/frontier/d1/v2/RECORD.md) · [首轮原件](../molecular_dynamics/database/frontier/d1/README_v1.md)

**先训练一个足够小、容易比较的基线。** 给定序列、条件和可选起点，分成预测状态概率、生成状态内坐标、预测条件转移三个输出。以残基局部坐标系或内坐标处理刚体变换，先比较几何约束、轻量流匹配和条件转移模型。分开评价 Cα、重建全原子和短 MD 校正三个层级。加入蛋白语言模型嵌入做一次对照，参考[隐式转移算子研究](https://arxiv.org/abs/2602.11216)与[集合生成架构消融](https://arxiv.org/abs/2611.05055)。先验证数据贡献，再增加模型规模。

| 训练组 | 与前组相比增加的证据 | 必答问题 |
|---|---|---|
| G0 | 静态结构与序列 | 模型只靠近邻先验能做到多少 |
| G1 | 同成本的常规短 MD | 局部波动能否改善集合与覆盖 |
| G2 | 从头生成、经物理核验的新候选，暂不赋平衡权重 | 隐藏 B 的召回是否提升，误报是否增加 |
| G3 | 可靠状态权重与独立实验约束 | 频率和条件响应是否校准 |
| G4 | 带入口、删失与时间的事件和路径 | 相同静态集合下，能否预测真实顺序与等待 |
| G5 | 分成两个负对照，分别将 G4 路径打乱时间、将 G2 换成未校正生成数据 | 时间信息、物理校正各自贡献多大 |

这些是信息差异，另以相同例数和相同数据生成费用各匹配一次。每组从相同初始模型独立训练，固定更新步数、输入条件、模型容量和生成样本数，配对多个随机种子。用分开的结构损失、状态概率损失、带删失的事件似然和实验前向误差，按 A2 标志启用。避免共有轨迹因切成许多窗口而主导梯度。状态编号只在体系内有效，跨蛋白共享几何和环境表示。

若 G2 仅提升召回，保留为探索模型。若 G3 改善概率却使罕见状态消失，检查权重与训练采样。若 G4 与打乱时间无差异，暂停扩充动力学标签，先判别是数据、模型还是评价不敏感。最终报告在未见家族、未见拓扑和新条件上各新增一单位数据生成预算换来的实际提升。

<a id="d2"></a>
### D2　从大语言模型借用搜索与验证的算力分配

**2026 年 12 月 30 日，[第二轮保留均分和独立复验](../molecular_dynamics/database/frontier/d2/README.md)。** 第二次复验淘汰了首次通过的 611 项中的 184 项。两档合成题均分召回率最高。下一步，单独记录每个复验槽的用时。[首轮记录](../molecular_dynamics/database/frontier/d2/README-v1.md)

将每一轮选择明确为五种动作，产生更多候选、换方法、延长已有片段、补独立初速或做更昂贵的验证。先在开发集估计每种动作在不同难度下减少预期误差的幅度，按单位成本选择，保留随机探索份额。验证者相同、训练集相似时要估计共错率。

| 近期工作 | 可迁移的设计 | 在本项目如何证伪 |
|---|---|---|
| [Sample, Mix, or Verify，2026-10 预印本](https://arxiv.org/abs/2610.23255) | 小规模先验试验估计多生成一个、换生成器或多复核一次的价值 | 对比固定 64 取 4、均匀分配和自适应策略，若同费用下有效新状态更少则退回 |
| [ExpDis，2026-10 预印本](https://arxiv.org/abs/2610.10536) | 探索器寻找与现有样本不同的结果，独立验证后再蒸馏 | 学生若高估稀态，检查是否把探索奖励混成了平衡权重 |
| [TTT-Discover，ICML 2026](https://proceedings.mlr.press/v306/yuksekgonul26a.html) | 允许对单个困难实例选择更好的搜索策略或计算内核 | 单独报告每个实例的适配成本，冻结测试评分，寻找一个极值不能证明分布正确 |
| [推测式分子动力学，ICML 2026](https://arxiv.org/abs/2606.02455) | 用廉价模型先走多步，昂贵模型并行核验 | 在 E2 单列接受长度、并行总用量和目标过程误差 |

另设贝叶斯实验设计对照。为每个可执行动作估计对隐藏状态存在性、占比和等待时间的不确定度减少量，用当前任务的优先级加权，再除以完整耗费。每轮记录事前预测和事后结果。探索预算与无偏估计分开，避免只执行“看起来会成功”的验证造成选择偏差。

<a id="d3"></a>
### D3　从每个蛋白模拟相同时长，转向选择最有用的训练数据

**2026 年 12 月 30 日，[第二轮保留原始片段](../molecular_dynamics/database/frontier/d3/README.md)。** 960 次拟合，另做 56 次复算。最高预算删去整窗无接触记录后，新接触误差从 8.63 升至 27.38 个百分点。下一步，只改变片段权重，保留完整事件记录。[首轮记录](../molecular_dynamics/database/frontier/d3/README-v1.md)

固定总设备时，正交比较**更多不同家族、每个家族更多状态、每条通道更多独立事件、更长的单条轨迹**。按开发集错例和模型分歧选下一批，再用留出家族检验。将创新点放在目标函数上，优化的是训练后误差下降量，避免按稀有度或帧数独自决策。

采用跨家族代表点选择、主动学习或小模型蒸馏。分别保留代表集合、完整过渡片段、同条件失败和未退出样本，做删掉某一类后的消融。测一条新长轨迹能替代多少条短轨迹，或能否通过共享慢变量减少每个新体系的校准数据。若模型分歧只是同一家族内部噪声，退回分层随机采样。

<a id="d4"></a>
### D4　从动态结构预测走向条件序列生成

**2026 年 12 月 30 日，[第二轮完成排序复核，设计暂缓](../molecular_dynamics/database/frontier/d4/README.md)。** 动态摘要使距离误差从 0.358 降至 0.151 纳米，温度排序从 109/120 降至 95/120。87 条实测均未关联模拟。下一步，待 D1、A3 和同条件测量就绪后再检验状态权重。[首轮记录](../molecular_dynamics/database/frontier/d4/README-v1.md)

在 D1 通过后，给定期望的状态范围或条件响应，比较单结构设计、多状态同时约束和按预测占比约束三种方案。用独立模型、物理复核及留出实验逐级评价。参考 [Ensemble-IF，2026-12 预印本](https://arxiv.org/abs/2612.08313)，其模拟验证与实验功能证据分开解读。

可先回到[多环境性质任务](conditioned_protein_properties.md)，在有匹配数据的同一批样本上比较序列与环境、单接触比例、带权暴露分布、跨态统计。检验同一母体的排序和置信度是否改善。历史[设计评分回放](../datasets/alkaliprotein/mpnn_bias/README.md)可复用配对方法。若序列候选、排序或独立实验预测没有变化，暂缓扩大设计端投入。

<a id="e"></a>
## 10　E 组让每次物理核验更便宜

<a id="e1"></a>
### E1　同时优化长轨迹和大量短任务

**2026-12-30，E1 两轮研究与独立归档已完成，连续运行保留 V16。** [五域短任务](../molecular_dynamics/database/frontier/e1/v2/SHORT.md)中，两个独立副本并行复现 20/20 对轨迹。计入准备、失败和核验，比同分桶串行少用 24.87%。按历史参考，两种调度均只有 2/10 批合格，每个合格批次从 27.90 降至 20.96 秒。未达到整包采用标准。[两对 1 ns 长测](../molecular_dynamics/database/frontier/e1/v2/LONG.md)中，双网格合计节时 10.88%，但初态 202 的能量漂移增大，合并后的回转半径误差也超限。下一次只延长短轨迹的生产时长，复查逐残基波动误差。[验收口径](../molecular_dynamics/database/frontier/e1/v2/METHODS.md) · [研究过程与复算](../molecular_dynamics/database/frontier/e1/v2/RECORD.md) · [逐体系误差范围](../molecular_dynamics/database/frontier/e1/v2/results/2026-12-29/E1/systems.csv) · [GitHub 独立归档 18a4456](https://github.com/Zerong-Sun/muscle/tree/18a445605b1a0835ed0e701ec40785084a3576e3/molecular_dynamics/database/frontier/e1)

**2026-12-29 首轮已完成，保留 V16。** [E1 首轮结论与复算](../molecular_dynamics/database/frontier/e1/archive/2026-12-29-v1.md)显示，固定热化前坐标、各副本独立热化后，五域每副本 0.4 ps 的 20 对轨迹坐标复现，计入准备的总进程时间减少 5.35%。每副本延长至 10 ps 时，10 对坐标也一致，五域合计少用 6.96%，按域重采样的 95% 区间为 −0.01% 至 17.47%。五个批次均未同时通过四项集合误差检查。共享 GPU 调度结果不能认定为合格标签提速。[逐进程成本](../molecular_dynamics/database/frontier/e1/v1/results/2026-12-29/E1/profile.csv) · [内核分项与长测](../molecular_dynamics/database/frontier/e1/v1/kernel/README.md) · [失败与修正](../molecular_dynamics/database/frontier/e1/v1/LOG.md) · [GitHub 独立归档 5801045](https://github.com/Zerong-Sun/muscle/tree/580104599aa8e9dab5eff0d6cbed1e3cd60f75ac/molecular_dynamics/database/frontier/e1)

**把准备成本单独立项。** [五体系成本记录](../molecular_dynamics/database/frontier/internal/results/costs.csv)里，共用准备每次约 4.48–8.10 秒，10 ps 对照的百分之一只有约 0.35–0.40 秒。先试同体系上下文常驻、按原子数分桶并批、复用不变拓扑、设备端统计及异步写盘。缓存可共用的准备步骤，保留独立热化与随机流。分别测冷启动一次和实际批量摊销，检查跨副本状态污染。

内核侧按相同力误差比较原生实现、V16、重分短长程静电与双交错网格、分类邻居表。保留[原实验依据和代码入口](../molecular_dynamics/database/frontier/README.md#basis)。网格、截断、邻居余量和精度联合调优。测构表、写入、FFT、回传、约束、同步各段与全进程，用同一输出频率、轮换顺序、独立温度与负载记录做配对。至少覆盖不同规模及溶剂比例。检查暴力近邻漏项、同帧力和能量、长时漂移、恒温统计、下游集合误差。只保留同质量下能降低完整开销的默认配置。

<a id="e2"></a>
### E2　能否像语言模型解码一样并行验证未来多步

**2026 年 12 月 30 日，[第二轮逐步校正通过，未节时](../molecular_dynamics/database/frontier/e2/README.md)。** 四线程与单线程的 48 对路径摘要一致。四线程每批比直接积分慢 68 至 311 毫秒。下一步，只改变单次目标力计算成本。[首轮记录](../molecular_dynamics/database/frontier/e2/README-v1.md)

先读[朗之万推测采样](https://arxiv.org/abs/2606.02455)适用的随机积分器和输运修正条件。在可精确求解的谐振子、双阱上，用廉价近似力提出一段草稿，并行计算目标力，比较严格校正、只在终点检查、原目标积分器三组。对比路径联合分布、时间相关、首达、实际接受前缀和成本随原子数变化。只检验终点是负对照。

当前部分 Villin 实验使用确定性 Verlet，不能直接套用该随机过程的保证。约束、步长、噪声耦合或设备并发不满足前提时，保留为 B2 候选源。多台机器缩短等待但总设备时上升，要分开报告。

<a id="e3"></a>
### E3　并行等待多个相同盆地的首次退出

**2026 年 12 月 30 日，[第二轮仅两档合成过程可计时](../molecular_dynamics/database/frontier/e3/README.md)。** 五档混合概率仅两档通过入口检查。合格组中调度依赖出口时 0/6 通过。下一步，只改变准备步数，真实蛋白仍停用并行计时。[首轮记录](../molecular_dynamics/database/frontier/e3/README-v1.md)

[并行副本动力学](https://arxiv.org/abs/1105.4636)利用准稳态分布，即给定还未离开盆地时，内部构象分布已近似不再变化。先检查不同入口能否遗忘初值，再生成近独立副本。满足条件时按算法累积到首次退出为止的有效物理时间，保留正确的退出点。离散步和异步执行按实际推进次序核算。

用两种具有相同平均驻留、不同等待尾部的合成过程验收，比较串行与 2、4、8 副本的等待分布、出口概率、去相关开销和设备时。若需要准备的时间与退出等待相当，或出口仍依赖入口，改用 C3。此路最直接的收益是减少等待延迟。

<a id="e4"></a>
### E4　减少写盘和训练冗余，同时保留可复算证据

**2026 年 12 月 30 日，[第二轮过线保全，保留全帧](../molecular_dynamics/database/frontier/e4/README.md)。** 短轨迹 48 次、长记录 7,974 次过线全部恢复。事件窗口相对无损差分分别多占 2.45% 和少占 8.18%。下一步，只改索引编码，保持入选窗口不变。[首轮记录](../molecular_dynamics/database/frontier/e4/README-v1.md)

分三个存储层。低频带权代表帧用于集合学习，事件前后高频原始片段与随机抽取的无事件窗口用于时间学习，少量完整高精度全原子检查点用于力和协议复核。保存抽中概率和总观察时长，避免只写发生跳转的窗口导致速率虚高。

[仓库九帧检查](../molecular_dynamics/database/README.md)显示坐标量化到 0.001 nm 后重算力相对二范数偏差为 5.119%，只说明该例的标签失配。比较无损差分、分层精度与事件触发缓冲。复读时核验能量与力、接触、事件次序、等待尾部和实际训练误差。压缩不通过的层保留原件，削减存储的倍数不计作 MD 提速。

<a id="start"></a>
## 11　何时复审，哪些结果能改变下一步

### B1 怎样补原始数据，B3 何时再揭盲

[六项报告](../molecular_dynamics/database/frontier/p0/v1/README.md)后的新增验证没有改变验收结论。保留原判据与费用上限。

- **新题到达后 48 小时内**，A1 按[93 道已公开题](../molecular_dynamics/database/frontier/b3/v13/results/2027-01-01/analysis/exposed.csv)排重，A2 核查来源与用途，A4 首周检查序列与结构近邻。保留[未发放的一正一对照](../molecular_dynamics/database/frontier/b3/v13/README.md#protocol)，由评测端独立保管。
- **B1 收到资料后首周内**，按[接收清单](../molecular_dynamics/database/frontier/b1/v4/REQUEST.md)核对 1kwgA03 原平衡末态、配套参数与独立运行记录。320 K、348 K 各需三条，每条取前 400 个间隔 1 ns 的连续生产帧。按温度独立验收。镜像、切片和另行平衡的轨迹均不能补数。
- **B3 两周内**，按[第十三轮诊断](../molecular_dynamics/database/frontier/b3/v13/README.md#next)，只用起点信息比较同幅度不同方向的候选，固定 64 选 6+2。按家族核对起点间距、局部运动重叠、几何入选、首尾目标接触及对照误报。保持原判据，跨题同段复现且公开对照零告警后再送评。预算冲突时 B1 合格副本优先。

### 两份独立结论分别决定后续投入

| 复审节点 | 有什么结果才能继续 | 未通过时怎样处理 |
|---|---|---|
| B1 收齐单温输入后一周 | 统计物理组锁定边界，按[原判据](../molecular_dynamics/database/frontier/b1/README.md#decision)核对再访、时间尺度分离及对确认时长和特征的敏感性。只把通过的条件交给 B4、C2、C3、C4 做独立验证 | 保留连续投影，真实跨态时间留空。C2 至 C4 可继续合成对照 |
| B2 一周、B3 两周，各自从输入齐备算起 | B2 交候选和失败样本。B3 将已评分的 93 题限作开发诊断。A1 在固定预算下独立判分，新题有确认且对照零误报才进入物理复核 | 分开记录未生成、未提名、未复现与误报。只给出端点的试验归 B4，不补计为 B3 命中 |
| D1 取得新盲题并锁定留出组后两周 | 生成组只做一次同预算对照，按[四项同时上界](../molecular_dynamics/database/frontier/d1/v2/transfer/README.md#uncertainty)、几何有效率和独立盲评作决定。候选已获独立物理核对、数据用途经 A2 批准后才讨论扩库 | 任何一项未达标均维持原数据和模型基线。禁止用降低某一项误差抵消另一项退化 |

B1 通过只说明特定边界可供验证。B3 命中只说明发现候选。两者都不能直接生成平衡占比、速率或功能标签。C1 另验覆盖与权重，C2 至 C4 另验独立出口和时间。A3 缺独立观测或 D1 未过时，D4 只保存历史排序。

### 怎样分配计算资源

独立判分、归档核对和合成对照可并行。若只有一张 GPU，先安排可验收的独立参照，再安排候选对照，正式计时独占设备。记录初始化、未通过批次、复核与数据写出的耗时，按合格输出分摊。没有合格输出时写明预算内未达到，禁止把节省的步数直接折算为加速倍数。

### 后续单独开题时怎样交付

可以直接按编号分派，例如“启动 B3，只给 A 寻找未知 B，按总计划执行隐藏终态和等费对照”。每个方向只写入本方向的版本目录，复用现有 MD 目录、数据清单和成本账本。结果按日期、方向和运行编号归档。测试程序从冻结的预测文件读取，不接受运行时访问答案。

每个方向必须交付一页结论、可复算命令、输入和代码版本、失败记录、逐次成本、按体系列出的精度和区间、达标与否、下一步只改变的一个因素。若经费只够一次新增验证，按[首批安排](#start)先检查输入条件，避免再次使用已揭盲的题证明泛化。

<a id="refs"></a>
## 12　复算入口和原始资料

保留[首轮清单](dynamic_protein_progress/2026-12-31-review.csv)。本轮以 [2027-01-01 验收清单](dynamic_protein_progress/2027-01-01-b1-v11-b3-v13.csv)和[方向进度](dynamic_protein_progress.md#tracks)为执行依据。[调整前的总计划](https://github.com/Zerong-Sun/muscle/blob/d36e6fb6e17bb7458d0b581022ab93b57c2aaf62/prd/dynamic_protein_generation.md#start)保留原四路分工与 12 周设想。[每项研究的原始报告](https://github.com/Zerong-Sun/muscle/tree/d36e6fb6e17bb7458d0b581022ab93b57c2aaf62/molecular_dynamics/database/frontier)保留实验方案、历史判断和复算限制。

<a id="local"></a>
### 工作区资料与本次复核

- A3 见 [forward.py](../molecular_dynamics/database/frontier/a3/v1/forward.py)、[区间与权重](../molecular_dynamics/database/frontier/a3/v1/results/2026-12-29/run-01/bounds.csv)和[核磁原件](../molecular_dynamics/database/frontier/a3/v1/nmr/RECORD.md#refs)。A4 见 [分组方案](../molecular_dynamics/database/frontier/a4/v1/protocol.md)、[分层得分](../molecular_dynamics/database/frontier/a4/v1/results/2026-12-29/run-01/strata.csv)和[资源日期](../molecular_dynamics/database/frontier/a4/v1/results/2026-12-29/run-01/exposure.csv)。
- A1 见 [run.py](../molecular_dynamics/database/frontier/a1/v1/run.py)、[scoring.py](../molecular_dynamics/database/frontier/a1/v1/scoring.py) 和 [audit.json](../molecular_dynamics/database/frontier/a1/v1/results/2026-12-29/run-01/audit.json)。A2 见 [records.py](../molecular_dynamics/database/frontier/a2/v1/records.py)、[audit.py](../molecular_dynamics/database/frontier/a2/v1/audit.py) 和 [逐次成本表](../molecular_dynamics/database/frontier/a2/v1/results/2026-12-29/run-01/costs.csv)。

从仓库根目录执行以下命令。前两条重建离线诊断的小型 CSV，第三条复核 E1 两轮归档。均无需启动 GPU。六体系归档的独立复核程序只保存在本地，见[本地引用](#local-files)。

```sh
.venv/bin/python -B molecular_dynamics/database/frontier/time_order/check.py
.venv/bin/python -B molecular_dynamics/database/frontier/selection_replay/check.py
.venv/bin/python -B molecular_dynamics/database/frontier/e1/v2/check.py
```

2026-12-29 本机只读核对 `outputs/properties/v11/local/properties.duckdb`，仅代表这份本地快照。查询顺序与[进展表](#progress)一致。另复核了六体系归档中的 108 次运行、15 次对照、776 条评分记录和调权界限。重复评分包含同一任务的多个阶段和参考，不代表 776 个独立样本。

```sql
SELECT count(*), count(DISTINCT sequence), count(DISTINCT group_id),
       count(md_contact_fraction), count(md_run_id) FROM assays;
SELECT status, count(*) FROM v11_md_observations GROUP BY status;
```

- 项目与训练接口见 [workspace_review.md](#local-9)、[conditioned_protein_properties.md](conditioned_protein_properties.md)、[properties/train.py](../properties/train.py)、[ledger.py](../src/muscle_p0/ledger.py)、[models.py](../src/muscle_p0/models.py) 和 [dynamic_protein_tracks.csv](dynamic_protein_tracks.csv)。
- 生成与边界见 [generation/README.md](../molecular_dynamics/database/frontier/generation/README.md)、[internal/README.md](#local-3)、[METHODS.md](../molecular_dynamics/database/frontier/internal/METHODS.md)、[ASSESS.md](../molecular_dynamics/database/frontier/internal/ASSESS.md)、[verify.py](#local-29) 和 [joint.csv](#local-13)。
- B2 的[两轮研究记录](../molecular_dynamics/database/frontier/b2/README.md#files)、[交接字段](../molecular_dynamics/database/frontier/b2/v2/EXPORT.md)和[跨版本核对](../molecular_dynamics/database/frontier/b2/v2/results/2026-12-29_B2_002/concordance.csv)按批次归档。
- 离线回放见 [sampling/README.md](../molecular_dynamics/database/frontier/sampling/README.md)、[CORESET.md](#local-4)、[CONTROL.md](#local-5)、[time_order/check.py](../molecular_dynamics/database/frontier/time_order/check.py)、[conditions.csv](../molecular_dynamics/database/frontier/time_order/conditions.csv)、[selection_replay/check.py](../molecular_dynamics/database/frontier/selection_replay/check.py)、[coverage.csv](../molecular_dynamics/database/frontier/selection_replay/coverage.csv) 和 [pre_md.csv](../molecular_dynamics/database/frontier/selection_replay/pre_md.csv)。
- E1 两轮复算入口为 [check.py](../molecular_dynamics/database/frontier/e1/v2/check.py)。从仓库根目录执行 `.venv/bin/python -B molecular_dynamics/database/frontier/e1/v2/check.py`，只需 NumPy。参见[逐进程成本](../molecular_dynamics/database/frontier/e1/v2/results/2026-12-29/E1/profile.csv)、[合格分母](../molecular_dynamics/database/frontier/e1/v2/results/2026-12-29/E1/qualified.csv)和[独立分支核对](dynamic_protein_progress/2026-12-30-e1.json)。
- 系统开销与精度见 [database/README.md](../molecular_dynamics/database/README.md)、[V16.md](../molecular_dynamics/gpu/diagnosis/V16.md)、[gpu/README.md](#local-6)、[gather2/README.md](#local-7) 和 [neighbor/README.md](#local-8)。

### 外部论文与方法索引

检索截至 2026-12-29。条目按用途排列。预印本的结论沿用作者限定的测试范围。项目中的时间表、分工、候选配额与实验设计均为本计划建议。 出版社页面若要求浏览器验证，可使用相邻的数据库记录。

- 轨迹数据见 [mdCATH 原文与采样协议](https://arxiv.org/html/2407.14794v1) 和[本地来源校验表](../molecular_dynamics/database/frontier/sampling/source.csv)。
- 静态预测和实验对照见 [CASP16 多状态盲评](https://pubmed.ncbi.nlm.nih.gov/41147497/)、[ProMiSE](https://proceedings.mlr.press/v306/ku26a.html)、[折叠切换与记忆](https://www.nature.com/articles/s41467-024-51801-z)（[数据库记录](https://pmc.ncbi.nlm.nih.gov/articles/PMC11344769/)）、[IDPFold2](https://www.nature.com/articles/s41586-026-11440-4)（[数据库记录](https://pubmed.ncbi.nlm.nih.gov/43199585/)）、[实验引导 AlphaFold3](https://www.nature.com/articles/s41587-026-03166-5)（[数据库记录](https://pubmed.ncbi.nlm.nih.gov/42374114/)）。
- 生成、动态预测和评测见 [BioEmu2](https://arxiv.org/html/2611.27924v1)、[ProtWorld](https://arxiv.org/html/2612.18259v1)、[Dynbench](https://www.biorxiv.org/content/10.64898/2026.09.02.748111v1.full)、[蛋白语言模型与转移算子](https://arxiv.org/abs/2602.11216)、[集合生成架构消融](https://arxiv.org/abs/2611.05055)、[Ensemble-IF](https://arxiv.org/abs/2612.08313)。
- 未知状态与通道见 [Infinit](https://arxiv.org/html/2612.33877v1)、[REAP](https://pubs.acs.org/doi/full/10.1021/acs.jpcb.8b06521)（[数据库记录](https://pubmed.ncbi.nlm.nih.gov/30126271/)）、[Gen-COMPAS](https://www.nature.com/articles/s41586-026-11025-1)（[数据库记录](https://pubmed.ncbi.nlm.nih.gov/42717085/)）、[加权集合方差](https://arxiv.org/abs/2504.21663)。
- 热力学与环境见 [Timewarp](https://arxiv.org/abs/2302.01170)、[序贯玻尔兹曼生成器](https://arxiv.org/abs/2502.18462)、[粗粒化玻尔兹曼生成器](https://arxiv.org/abs/2602.10637v2)、[恒 pH 模拟](https://pmc.ncbi.nlm.nih.gov/articles/PMC11866755/)、[增强采样独立比较](https://www.nature.com/articles/s41467-026-74165-y)（[数据库记录](https://pmc.ncbi.nlm.nih.gov/articles/PMC13373210/)）。
- 长时间尺度与并行物理见 [非马尔可夫模型](https://pmc.ncbi.nlm.nih.gov/articles/PMC10964226/)、[平衡与源汇转移矩阵](https://arxiv.org/abs/2607.19452v3)、[带记忆的伽辽金方法](https://arxiv.org/abs/2311.07881)、[并行副本理论](https://arxiv.org/abs/1105.4636)。
- 语言模型和跨学科计算见 [Sample, Mix, or Verify](https://arxiv.org/abs/2610.23255)、[ExpDis](https://arxiv.org/abs/2610.10536)、[TTT-Discover](https://proceedings.mlr.press/v306/yuksekgonul26a.html)、[朗之万推测采样](https://arxiv.org/abs/2606.02455)。

<a id="local-files"></a>
### 历史附件与 B3 归档

以下路径相对于仓库根目录。[早期交接记录](../molecular_dynamics/database/frontier/b3/README-c3.md#decision)用于复核 C3 的输入。B3 的各轮记录现已纳入主线。其余历史附件沿用原路径。

- <a id="local-1"></a>[第四轮候选生成与独立复验](../molecular_dynamics/database/frontier/b3/README.md)
- <a id="local-2"></a>五体系各两次的均值见 `molecular_dynamics/database/frontier/internal/results/summary.csv`。
- <a id="local-3"></a>10 ps 基线耗时与 moment 耗时之比见 `molecular_dynamics/database/frontier/internal/README.md`。
- <a id="local-4"></a>代表帧压缩见 `molecular_dynamics/database/frontier/sampling/CORESET.md`。
- <a id="local-5"></a>长短轨迹校正见 `molecular_dynamics/database/frontier/sampling/CONTROL.md`。
- <a id="local-6"></a>双网格见 `molecular_dynamics/database/frontier/gpu/README.md`。
- <a id="local-7"></a>后续 loop见 `molecular_dynamics/database/frontier/gpu/gather2/README.md`。
- <a id="local-8"></a>分类邻居表见 `molecular_dynamics/database/frontier/neighbor/README.md`。
- <a id="local-9"></a>逐位动态评分见 `prd/workspace_review.md`。
- <a id="local-10"></a>首轮下界见 `molecular_dynamics/database/frontier/generation/results/limits.csv`。
- <a id="local-11"></a>内坐标前三轮 96 次见 `molecular_dynamics/database/frontier/internal/results/round3/support.csv`。
- <a id="local-12"></a>追加 12 次定向提案后见 `molecular_dynamics/database/frontier/internal/results/support.csv`。
- <a id="local-13"></a>联合下界和可行上界见 `molecular_dynamics/database/frontier/internal/results/joint.csv`。
- <a id="local-14"></a>[主版本](../molecular_dynamics/database/frontier/b3/v3/PLAN.md)
- <a id="local-15"></a>[独立复核](../molecular_dynamics/database/frontier/b3/v3/audit/README.md)
- <a id="local-16"></a>[研究过程与复算](../molecular_dynamics/database/frontier/b3/v3/RECORD.md)
- <a id="local-17"></a>[逐次记录](../molecular_dynamics/database/frontier/b3/v3/results/2026-12-29/combined/discoveries.csv)
- <a id="local-18"></a>[逐帧复核](../molecular_dynamics/database/frontier/b3/v3/results/2026-12-29/review/frames.csv)
- <a id="local-19"></a>[B3 v2](../molecular_dynamics/database/frontier/b3/README-v2.md)
- <a id="local-20"></a>[7 道隐藏题和 3 道对照](../molecular_dynamics/database/frontier/b3/v2/heldout/README.md)
- <a id="local-21"></a>[逐次总表](../molecular_dynamics/database/frontier/b3/v2/results/2026-12-29/discoveries.csv)
- <a id="local-22"></a>[按方法比较](../molecular_dynamics/database/frontier/b3/v2/results/2026-12-29/contrast/methods.csv)
- <a id="local-23"></a>[研究记录与复算](../molecular_dynamics/database/frontier/b3/v2/RECORD.md)
- <a id="local-24"></a>[同一物理协议的全原子局部试验](../molecular_dynamics/database/frontier/b3/v2/atomic/README.md)
- <a id="local-25"></a>[v1 三批盲测](../molecular_dynamics/database/frontier/b3/archive/2026-12-29-v1.md)
- <a id="local-26"></a>[逐次记录](../molecular_dynamics/database/frontier/b3/v1/results/2026-12-29/combined/discoveries.csv)
- <a id="local-27"></a>[成本](../molecular_dynamics/database/frontier/b3/v1/results/2026-12-29/combined/costs.csv)
- <a id="local-28"></a>[v1 复算](../molecular_dynamics/database/frontier/b3/v1/RECORD.md)
- <a id="local-29"></a>verify.py见 `molecular_dynamics/database/frontier/internal/verify.py`。
