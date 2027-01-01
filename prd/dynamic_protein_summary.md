# 动态蛋白质研究阶段总结｜能生成局部构象，尚未独立确认未知终态

截至 2027 年 1 月 1 日，项目已建立盲测、数据追溯和复算流程，也能在部分真实蛋白上提出并短时保持局部构象。**最关键的两项能力仍缺证据。** 一是从长轨迹中稳定区分可重复往返的状态，二是只看起点就能在陌生蛋白上发现隐藏的另一种构象。因此，目前还不能交付可信的状态占比、自然转移时间或等精度百倍加速。

本文按[主线验收清单](dynamic_protein_progress/2027-01-01-b1-v11-b3-v13.csv)归纳 21 个方向。实验窗口、计算成本和样本数分别按原报告统计。

[研究目标](#goal) · [工作与结果](#work) · [B1 与 B3](#evidence) · [验收清单](#status) · [当前决策](#decision) · [来源](#sources)

<a id="goal"></a>
## 研究目标是预测蛋白会出现哪些形态、各占多少、如何变化

给定蛋白序列和温度、溶剂等环境条件，项目希望在未见过的蛋白上回答三个问题。初期允许提供起始结构，纯序列输入另行验收。

| 问题 | 最终要交付什么 | 什么证据才够 |
|---|---|---|
| 能出现哪些形态 | 多个合理的全原子构象，包括未提供给模型的状态 | 在新题上独立找到目标，撤去引导后能保持和重现，对照不误报 |
| 各种形态有多常见 | 给定条件下的相对占比和不确定性 | 能识别不同状态，校正采样偏差，并在独立参考中复现 |
| 如何从一种变到另一种 | 转移方向、概率、路径和等待时间 | 有真实时间顺序和可重复的转移事件，能检出时间顺序被打乱 |

后续目标是按指定状态分布反向设计序列。成本分 3 倍、10 倍、100 倍逐级验证，只有双方都达到同一质量门槛时，才比较包含生成、筛选、模拟、复验及失败尝试的总成本。[研究计划的目标和验收口径](dynamic_protein_generation.md#goal)

<a id="work"></a>
## 五组工作分别解决了什么

| 研究组 | 已做工作 | 最能说明进展和边界的结果 |
|---|---|---|
| A · 评测与数据 | 封存盲题、加入反例，记录数据来源，检查训练近邻和实验约束 | 盲测工具自检 20/20，52 组重排都检出时间变化。93 道题已公开，只能用于回归。实验约束仍不能唯一确定占比。[评测](../molecular_dynamics/database/frontier/a1/README.md) · [实验约束](../molecular_dynamics/database/frontier/a3/README.md) |
| B · 状态与路径 | 分析长轨迹，生成大幅运动候选，分别测试已知两端的路径和只给起点的搜索 | 12 个候选中，9 个在旧轨迹内重现同组局部接触并保持三帧，0 个同时进入整体 0.10 nm 邻域。1 ns 取帧可能漏掉短暂进入。[B2 长轨迹回查](../molecular_dynamics/database/frontier/b2/v3/README.md) |
| C · 统计与物理 | 检验平衡权重、分支通量、退出事件、等待时间及溶剂影响 | 数学模型上已有可复算结果。真实 Villin 的 0.2 ps 试验中，更换水环境使越界概率差的均方根达到 16.67 个百分点，超过 10 个百分点容差。[C5 环境实验](../molecular_dynamics/database/frontier/c5/README.md) |
| D · 生成与学习 | 把校正候选用于训练，比较选样、算力分配和条件排序 | 四个外部结构域在 320 K 下的逐位波动误差下降，但新接触误差从 8.623 升至 9.259 个百分点。两组生成盲测各确认 0/8，暂停批量扩库。[D1 外部验证](../molecular_dynamics/database/frontier/d1/README.md) |
| E · 计算与存储 | 比较 GPU 并行、推测执行、退出调度与事件记录回读 | 同类短任务并行节时 24.87%。长接触记录可恢复 7,974 次过线，仍需保留完整轨迹供物理复核。[E1 短任务](../molecular_dynamics/database/frontier/e1/README.md) · [E4 存储](../molecular_dynamics/database/frontier/e4/README.md) |

**为什么要把构象、占比和时间分开验收？** 在 25 个条件下打乱轨迹帧，接触占有率完全不变，初始接触在相邻帧间的切换比例却从 10.33% 升至 22.55%。即便生成的构象集合正确，运动顺序仍可能错误。[逐条件结果](../molecular_dynamics/database/frontier/time_order/conditions.csv)

**真实蛋白上的物理复核走到了哪一步？** [主线 V29–V41](../molecular_dynamics/database/frontier/b4_c1_c2/TRANSFER.md)在三个结构域做 48 次新初速试探，19 次被接受，15 条保持局部变化，4 条通过整体检查。四条都来自 1kwgA03 的闭到开，未能双向重现。该试验提供了目标方向，不能计入未知终态盲测。

<a id="evidence"></a>
## B1 和 B3 为什么仍是主要限制

### B1 还不能稳定划分状态

[9 个结构域、45 个温度条件、225 条轨迹](../molecular_dynamics/database/frontier/b1/README.md#evidence)中，34 个条件表现出较强的 4 ns 相关性，1 个通过初筛，**0 个通过全部复核**。运动缓慢也可能源于连续漂移。现在可交付 135 条留出轨迹的连续运动坐标，暂不据此划分开态、闭态或计算各自占比。

[第十一轮](../molecular_dynamics/database/frontier/b1/v11/README.md)核对 MDposit 的 25 条记录，默认副本 450 帧与 320 K 旧轨迹配准后误差中位数 0.000500 nm。其余只核对元数据。另一库的生产模拟为 300 K，最长单段 20 ns。未找到原始全体系平衡末态，320 K、348 K 各新增 0/3 条。原件 11,140 帧回放一致。部分目录仍受限。[逐帧比对汇总](../molecular_dynamics/database/frontier/b1/v11/results/2027-01-01/default_xtc.csv)

### B3 恢复了运动幅度，但新题未确认且出现误报

只给起点 A，搜索隐藏构象 B。正题要求找到另一构象，对照检查是否错误报告新状态。**第六至第十三轮共 28 道新正题、21 道新对照，各轮主方法确认 0/28、告警 1/21。** 按题去重，49 个 PDB 条目、蛋白编号和家族各不重复。方法跨轮变化，合计只描述历次测试，不能当成单一模型的检出率。历史回归、种子、分支和 D1 测试均未加进分母。[逐题登记](../molecular_dynamics/database/frontier/b3/v13/results/2027-01-01/analysis/exposed.csv)

| 轮次 | 正题确认 | 对照告警 | 主要观察 |
|---|---:|---:|---|
| [第六轮](../molecular_dynamics/database/frontier/b3/v6/README.md) | 0/3 | 0/2 | 三套方法在提名前均未匹配隐藏终态 |
| [第七轮](../molecular_dynamics/database/frontier/b3/v7/README.md) | 0/1 | 0/1 | 旧题 n05 有几何命中，接触变化不足 |
| [第八轮](../molecular_dynamics/database/frontier/b3/v8/README.md) | 0/4 | 0/3 | 局部环段和高阶运动没有改善独立发现 |
| [第九轮](../molecular_dynamics/database/frontier/b3/v9/README.md) | 0/4 | 0/3 | 改进的张开方法在回归中的命中集中于 n05 |
| [第十轮](../molecular_dynamics/database/frontier/b3/v10/README.md) | 0/4 | 0/3 | 去掉 n05 后，p07 一次同时命中几何并保持目标接触，两次复验都回到起点附近 |
| [第十一轮](../molecular_dynamics/database/frontier/b3/v11/README.md) | 0/4 | 0/3 | 同时去掉 n05、p07，14 道公开正题只在 p05、z06 匹配几何，均未确认 |
| [第十二轮](../molecular_dynamics/database/frontier/b3/v12/README.md) | 0/4 | 0/3 | 九道家族留出正题无探索几何命中，focus 在四道全新正题上没有提名 |
| [第十三轮](../molecular_dynamics/database/frontier/b3/v13/README.md) | 0/4 | 1/3 | 新法 hinge 触发六次运行告警，集中于同一对照，淘汰 |

本轮 4,800 次运行中有 420 次独立盲测。每池 64 选 6+2，按家族隔离开发与公开留出组。hinge 在新正题有 1,524/1,536 个候选有效且距起点至少 0.15 nm。公开留出组中，起步、首帧和末三帧均保持同三对目标接触变化的家族从基线的 3/13 增至 8/13。新题两法均只覆盖 1/4，hinge 仅保持 2/384 段，基线为 4/384。两法在留出和盲测均无探索几何命中。[逐家族核对](../molecular_dynamics/database/frontier/b3/v13/results/2027-01-01/analysis/families.csv)

对照 y01 的六次告警来自四个种子。14 条告警提名中，13 条的最大位移落在链内第 8 位，不同起点可能反复产生同一局部运动。该解释有待验证，保留原判分。盲测同机分进程，先冻结再揭盲，未经第三方认证。[告警追溯](../molecular_dynamics/database/frontier/b3/v13/results/2027-01-01/analysis/alerts.csv) · [预算与隔离](../molecular_dynamics/database/frontier/b3/v13/README.md#protocol)

<a id="status"></a>
## 21 个方向分别通过了哪一层验收

| 本阶段判断 | 项数 | 方向 |
|---|---:|---|
| 通过 | 2 | A1 盲测与反例、A2 数据与物理标签的证据索引 |
| 仅合成体系通过 | 6 | B4 已知端点路径、C1 平衡权重、C2 带权分支、C3 事件驱动、C4 动力学量求解、E3 并行退出 |
| 局部通过 | 5 | A4 泛化风险复核、B2 结构候选、C5 溶剂影响、E1 短任务并行、E4 事件回读 |
| 未通过 | 7 | A3 实验占比约束、B1 状态边界、B3 未知终态、D1 条件生成、D2 算力分配、D3 选样降本、E2 推测执行 |
| 尚未启动设计 | 1 | D4 已复核排序，尚未开展按占比设计新序列和独立功能验证 |

[逐项证据与限制](dynamic_protein_progress.md#tracks)。合成体系用于核对有已知答案的数学问题。例如 B4 在高势垒模型上测得 65.87 倍和 80.23 倍加速，不能用于估算真实蛋白的端到端速度。[B4 原报告](../molecular_dynamics/database/frontier/b4/README.md)

<a id="decision"></a>
## 现阶段可采用哪些结果

- **可以使用**评测工具、证据索引、连续运动坐标和带来源的候选结构。保留原搜索基线 compact。搜索步数不换算成真实时间。
- **优先补证据**。数据组先争取 1kwgA03 任一温度三条合格独立轨迹，320 K、348 K 各缺三条。采样组在保留幅度的前提下比较不同运动方向，按家族核对局部重叠、误报与接触保持。评测组保管未发放的一正一对照。[P0 分工与验收](dynamic_protein_generation.md#p0)
- **暂缓扩大投入**。跨题复现和独立验证通过前，不批量扩充训练库，不写入未经验证的稳态概率或等待时间，不启动按占比反向设计。

<a id="sources"></a>
## 原始记录与版本

- [dynamic_protein_generation.md](dynamic_protein_generation.md) · [dynamic_protein_progress.md](dynamic_protein_progress.md) · [dynamic_protein_tracks.csv](dynamic_protein_tracks.csv)
- [2027-01-01-b1-v11-b3-v13.csv](dynamic_protein_progress/2027-01-01-b1-v11-b3-v13.csv) · [实验归档 21db967e](https://github.com/Zerong-Sun/muscle/tree/21db967e7c1b84e432aa55e4fef88be46de52f0c)
- [B1 第十一轮 README.md](../molecular_dynamics/database/frontier/b1/v11/README.md) · [B3 第十三轮 README.md](../molecular_dynamics/database/frontier/b3/v13/README.md)
