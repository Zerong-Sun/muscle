# 动态蛋白质生成研究进度｜21 个方向的阶段成果均已合入主线

2026 年 12 月 31 日，**[B3 第四轮](../molecular_dynamics/database/frontier/b3/README.md)已合入主线。[12 条研究分支](#git)现已覆盖全部 21 个方向。** 开发题 h02 直接组有 2/6 个种子通过全链确认，新题仍未确认，对照 a05 出现误报。B3 独立验收未通过，暂不替换基线。

[D2 至 D4、E2 至 E4 两轮复算](dynamic_protein_progress/2026-12-30-d2-e4-v2.md)通过。继续均匀分配算力，保留原始片段和直接积分。D4 缺少与模拟配对的功能读数，按占比设计仍暂缓。真实蛋白跨态时间与等精度百倍加速尚未验证。

[B3 研究与验收](../molecular_dynamics/database/frontier/b3/v4/RECORD.md) · [D2 至 D4、E2 至 E4 交接](dynamic_protein_progress/2026-12-30-d2-e4-v2.md) · [Villin 五轮 GPU 实测](../molecular_dynamics/database/frontier/b4_c1_c2/README.md) · [B4、C1、C2 实验交接](dynamic_protein_progress/2026-12-30-b4-c1-c2.md) · [各方向进度](#tracks) · [已知结论与在研事项](#results) · [GitHub 推送记录](#git) · [下一轮优先级](#next) · [核对依据](#sources) · [合并前逐项快照](dynamic_protein_progress/2026-12-30.csv)

早期分支状态按 2026-12-30 01:18:20（UTC+8）的合并前快照统计，E1 逐文件记录追加于 01:18:27。CSV 和 JSON 保留当时的提交号、状态和本地路径。[历史附件与 B3 归档](#local-files)列在文末。

<a id="tracks"></a>
## 1　每个方向交付了什么，还缺什么

[任务分工表](dynamic_protein_tracks.csv)保留各方向的目标、依赖和停止条件。点击编号查看阶段报告。研究交付和科学验收分列，历史回放、合成试验与真实体系不合并统计。

| 方向与证据 | 研究阶段 | 远端进度 | 本轮结果与适用范围 | 建议下一步 |
|---|---|---|---|---|
| [A1 盲测与反例](../molecular_dynamics/database/frontier/a1/README.md) | 评测已启用 | [已合入主线](#git) | v1 封存 8 道隐藏构象题、4 道对照、6 道路径题。52/52 组重排可检出。两批参测方法尚无隐藏态命中。 | 保留旧题回归，另留全新题和独立物理复核，分列拒答和误报。 |
| [A2 数据与物理标签](../molecular_dynamics/database/frontier/a2/README.md) | 已交付索引 | [已合入主线](#git) | v1 主表 5,128 条，4,477 条可用于结构，735 条允许片段内时差。加入 B2 的分表共 6,673 条，新增时序、占比和力标签均为零。 | 核对 B3 新记录的来源和连续性。禁止给生成跳步补物理时间。 |
| [A3 实验与环境证据](../molecular_dynamics/database/frontier/a3/README.md) | 暂缓赋权 | [已合入主线](#git) | v1 散射与荧光联合约束后，15 个配对点中 8 个仍允许短距构象从零到多数。核磁 9 次逐项剔除均未恢复相容。 | 增加同条件的独立测量，先给占比范围。 |
| [A4 未见折叠泛化](../molecular_dynamics/database/frontier/a4/README.md) | 已验证风险 | [已合入主线](#git) | v1 九域分层，4 个外部域中 2 个出现高置信高误差，15 个警报换初速均重现。预训练暴露未知。 | 对 4/12 道近邻警报题独立复核，保留物理检查。 |
| [B1 慢变量和状态边界](../molecular_dynamics/database/frontier/b1/README.md) | 改用连续坐标 | [已合入主线](#git) | v2 九域 225 条轨迹，离散分态整域 0/45、局部 0/36。交付 135 条留出轨迹的连续投影。 | 补独立长副本，用相同边界复验驻留和再访。 |
| [B2 大幅构象提案](../molecular_dynamics/database/frontier/b2/README.md) | 交付候选 | [已合入主线](#git) | v2 五域两轮和显式水复验，17 个起点中 12 个重复打开同组接触，11 个仍有大位移。1 ps 不足以确认第二稳态。 | 保留原角度方案，从目标邻域外独立重达并延长观察。 |
| [B3 未知终态搜索](../molecular_dynamics/database/frontier/b3/README.md) | v4 独立验收未通过 | [已合入主线](#git) | 开发题 h02 直接组 2/6。新题轨迹 0/3、补充晶体 0/3、探索性晶体 0/1。a05 对照告警。 | 保持原提名与复验预算，复查短链覆盖和不同起点的错误汇聚。 |
| [B4 已知端点的路径](../molecular_dynamics/database/frontier/b4/README.md) | 合成路径通过，公开题仅筛选 | 已合入主线 `3de00721` | 高势垒每法 262,144 条路径，分界法 65.87 倍，精确条件法 80.23 倍。公开端点 14/18 个候选通过，通道对模型敏感。 | 换环境和初速独立发射，检验通道能否复现。 |
| [C1 平衡权重校正](../molecular_dynamics/database/frontier/c1/README.md) | 可解体系三轮验证 | 已合入主线 `cffeb99e` | 慢坐标宽覆盖并按条件恢复 32 个快变量时 512 点通过。全维扩宽到 8,192 点仍未过。真实体系缺少可核验的正反概率。 | 留出未覆盖状态，检验快变量条件还原与反向密度。 |
| [C2 带权分支与通量](../molecular_dynamics/database/frontier/c2/README.md) | 三阱通量通过，交付倍数未定 | 已合入主线 `53ad8544` | 24 槽每步分支两次通过。分层版在 576 槽的通量误差效率改善 713 倍，直接法在固定精度复验中一次未稳。 | 在带历史的连续体系用同一回注规则复验。 |
| [C3 事件驱动模拟](../molecular_dynamics/database/frontier/c3/README.md) | 合成验证 | [已合入主线](#git) | v3 弱变化带记忆的三阱试验，每入口训练量 1,536→6,144，允许从入态计时的复验次数 0/24→24/24。 | 保留拒答，只有独立长记录能验证真实体系的等待时间。 |
| [C4 直接求解动力学量](../molecular_dynamics/database/frontier/c4/README.md) | 合成验证 | [已合入主线](#git) | v2 三组合成过程可用最长 8 步训练片段估计到达概率和平均首达时间。定向补样改善概率，时间误差上升。 | 复查 B1 新增条件与连续投影。边界不稳时只用于指导采样。 |
| [C5 溶剂与环境隐变量](../molecular_dynamics/database/frontier/c5/README.md) | 局部验证 | [已合入主线](#git) | v1 Villin 0.2 ps 换水复验，局部越界概率差的均方根为 16.67 个百分点，超过 10 个百分点容差。 | 保留水构型差异，分开验证离子和观察窗口的影响。 |
| [D1 条件构象生成](../molecular_dynamics/database/frontier/d1/v2/transfer/README.md) | 暂停扩库 | [已合入主线](#git) | v2 四个外部域在 320 K 下平均波动误差下降，新接触误差 8.623→9.259 个百分点。两种训练方案盲测均 0/8。 | 只在新候选通过独立核验后重测，固定训练量和数据费用。 |
| [D2 自适应分配算力](../molecular_dynamics/database/frontier/d2/README.md) | 保留均分和独立复验 | [已合入主线](#git) | 第二次复验淘汰了首次通过的 611 项中的 184 项。两档合成题均分召回率最高。 | 单独记录每个复验槽的用时。 |
| [D3 训练数据选择与蒸馏](../molecular_dynamics/database/frontier/d3/README.md) | 保留原始片段 | [已合入主线](#git) | 960 次拟合，另做 56 次复算。最高预算删去整窗无接触记录后，新接触误差从 8.63 升至 27.38 个百分点。 | 只改变片段权重，保留完整事件记录。 |
| [D4 反向设计与功能验证](../molecular_dynamics/database/frontier/d4/README.md) | 完成排序复核，设计暂缓 | [已合入主线](#git) | 动态摘要使距离误差从 0.358 降至 0.151 纳米，温度排序从 109/120 降至 95/120。87 条实测均未关联模拟。 | 待 D1、A3 和同条件测量就绪后再检验状态权重。 |
| [E1 GPU 单步与短任务](../molecular_dynamics/database/frontier/e1/v2/SHORT.md) | 两轮已复核 | [已合入主线](#git) | v1 已归档。v2 双副本并行比同分桶串行省时 24.87%，20/20 副本复现，按历史参考 2/10 批合格。保留 V16。 | 已核算每个合格批次的成本。下一次只延长短轨迹，复查逐残基波动。 |
| [E2 推测执行与精确校验](../molecular_dynamics/database/frontier/e2/README.md) | 逐步校正通过，未节时 | [已合入主线](#git) | 四线程与单线程的 48 对路径摘要一致。四线程每批比直接积分慢 68 至 311 毫秒。 | 只改变单次目标力计算成本。 |
| [E3 并行等待与退出事件](../molecular_dynamics/database/frontier/e3/README.md) | 仅两档合成过程可计时 | [已合入主线](#git) | 五档混合概率仅两档通过入口检查。合格组中调度依赖出口时 0/6 通过。 | 只改变准备步数，真实蛋白仍停用并行计时。 |
| [E4 事件存储与复算](../molecular_dynamics/database/frontier/e4/README.md) | 过线保全，保留全帧 | [已合入主线](#git) | 短轨迹 48 次、长记录 7,974 次过线全部恢复。事件窗口相对无损差分分别多占 2.45% 和少占 8.18%。 | 只改索引编码，保持入选窗口不变。 |

<a id="results"></a>
## 2　现有结果支持哪些决定

**结构误差下降没有带来更好的条件排序。** [六项第二轮复核](dynamic_protein_progress/2026-12-30-d2-e4-v2.md#results)中，D4 的温度排序正确率从 90.83% 降到 79.17%。E4 的接触和留出误差均在限内，但短轨迹未节省空间。详见[首轮对照](dynamic_protein_progress/2026-12-30-d2-e4.md)。

### 哪些结果可以直接沿用

[B4、C1、C2 的三项验收](dynamic_protein_progress/2026-12-30-b4-c1-c2.md#results)分别衡量已知端点间的路径、平衡占比和首次到达时间。B4 的速度比、C1 的样本数和 C2 的误差效率使用不同分母。真实蛋白暂不增加通道、平衡权重或时间标签。

- **评测已经能拦截错误。** [A1](../molecular_dynamics/database/frontier/a1/README.md) 的 52 组回放检验能否识别时间打乱。[B3 v2](../molecular_dynamics/database/frontier/b3/v2/a1_review/README.md) 对同一套 8 道正题和 4 道对照全部拒答。[D1 的 G1、G2](../molecular_dynamics/database/frontier/d1/v2/reviewer/README.md) 均命中 0/8，误报 3/4。零告警伴随全拒答时不能据此认定识别可靠。两次评测共用题库，不能合计为 16 道独立正题。
- **可用结构多于可用时序。** [A2 增量](../molecular_dynamics/database/frontier/a2/v1/results/2026-12-29/b2-01/ingest.json)使结构许可从 4,477 条增加到 4,931 条，片段内时差仍为 735 条。6,673 条包含原 5,128 条，二者不能相加。平衡占比、可复算力标签仍各为 0 条。[A3 核磁复核](../molecular_dynamics/database/frontier/a3/v1/results/2026-12-29/acceptance-01/nmr_lp.csv)也不支持统一权重。
- **生成训练已有否定结果。** [D1 外部留出](../molecular_dynamics/database/frontier/d1/v2/transfer/README.md)中，320 K 每域 8 支常规短轨迹，改用校正候选替代其中 4 支后，逐位波动误差从 0.03611 降至 0.03305 nm，邻近新接触误差从 8.623 升至 9.259 个百分点。两种费用匹配都未扭转结论。[A4](../molecular_dynamics/database/frontier/a4/v1/RECORD.md)复用 D1 的四个外部域，不能视作第二批独立验证。近邻警报提示需要复核，不能直接认定泄漏。

### 哪些工作仍在进行

**B3 改善了开发题的接触保持，新题仍未确认。** [第三轮失效复盘](../molecular_dynamics/database/frontier/b3/v4/diagnosis/README.md)后只改候选生成。h02 有两个种子通过全链确认，开发题入选点中有近邻的从 144/1,392 降到 0/1,392。[轨迹副本](../molecular_dynamics/database/frontier/b3/v4/replicas/README.md)按结构域计 0/2。原定晶体筛查无合格题，[探索题 c02](../molecular_dynamics/database/frontier/b3/v4/audit/README.md#blind)的另一条独立路径全链误差超限。[补充晶体组](../molecular_dynamics/database/frontier/b3/v4/RECORD.md#extra)的 a05 对照中，直接与混合组各 6/6 告警，涉及 22 对不同起点。暂不更换基线。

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
## 4　下一轮优先验证哪三件事

| 顺序和负责人角色 | 下一次交付 | 判断标准 |
|---|---|---|
| 1．B3 搜索组与 A1 独立评测组 | 下一轮先用 h02、c02、a05 核对接触保持、全链误差和告警，再冻结候选生成器并交新题结果 | 维持原提名、复验预算和零告警上限。已揭盲题只供开发，独立确认前不交付状态标签 |
| 2．B1、C2、C3、C4 | B1 核验核心区，C2 将已过三阱的分支方法扩展至带历史的连续体系，C3、C4 按相同回注定义对照 | 占比、出口和等待分别判分。未通过时保持真实体系时钟关闭 |
| 3．E1、A2、D1 | E1 按相同工作量报告合格批次成本，A2 审核可训练标签，D1 小规模复测 | 用相同预算的 G1 作对照，盲测、接触和柔性共同通过后才扩库。D4 暂缓 |

<a id="sources"></a>
## 5　统计范围与复查入口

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
