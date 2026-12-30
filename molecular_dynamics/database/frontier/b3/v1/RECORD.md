# B3 研究记录｜怎样隔离终态、检查漏报并复算

2026-12-29，北京时间。实验检验只看起始构象 A 时，哪些方法能提出另一构象，并在独立重复中找到封存的 B。按[预先写下的判据](PROTOCOL.md)区分探索、短时存留、独立分支抵达和最终确认。结果见 [B3 固定入口](../README.md)。

[研究过程](#log) · [方法和预算](#design) · [证据追溯](#trace) · [独立复查](#extra) · [复算](#run) · [原件与来源](#refs)

<a id="log"></a>
## 哪些决定在揭盲前作出

| 时间 | 当时看到的信息、决定和证据 |
|---|---|
| 22:01–22:06 | 对照[分工表](../../../../../prd/dynamic_protein_tracks.csv)和[总计划](../../../../../prd/dynamic_protein_generation.md#b3)，由不同角色负责独立选题、合成自测、历史回放和搜索。写下预算、误报上限、离开 A 和独立重现判据。 |
| 22:07–22:09 | [二维合成对照](synthetic/README.md)和[六体系回归](regression/README.md)独立归档。评测者按实验结构选题，在看到预测前[封存 r01](panel/seal.sha256)。搜索只接收匿名 A 坐标。 |
| 22:12–22:14 | 在开发输入 1e8rA00、种子 121 上检查积分。最初五组都未提名。接触阱宽改为 0.05 nm、约化摩擦系数改为 10 后，直接组出现两段合格末窗。两项一起变化，无法单独归因。限制 BLAS 线程，降低小矩阵并行开销。冻结方案及程序。 |
| 22:14–22:15 | 顺序跑完 150 次，写出[首次冻结清单](results/2026-12-29/r01/freeze.json)，随后查看评测端。精确 B 在两题低于离开门槛，一题缺少成组接触变化。[逐题检查](results/2026-12-29/r01/scores/reference_gate.csv) |
| 22:16–22:21 | 保持算法不变，请评测者以精确 B 可提名为条件另选题。首轮有 9 个探索段末三帧匹配 B，均被离开门槛或接触条件拦截。[逐段原因](results/2026-12-29/r01/diagnostic/geometric.csv) |
| 22:22–22:23 | [第二批封存](replication/seal.sha256)后跑 120 次。查看[第二批冻结清单](results/2026-12-29/r02/freeze.json)对应的答案后发现三题参考差异均超过生成起点的 0.60 nm 上限。另对跨种子重现的候选延长复验。 |
| 22:24 起 | 第三批再要求精确 B 的位移落在 0.15–0.60 nm 内。选题根据上一批诊断逐步收窄。比较方法只在同一批、同一种子内配对。 |

三批合计 1,440 份分轮预测已在临时目录重新生成，逐字节一致。按题核对后，三批共 676 个提名，不放行物理时钟。[C3 的首次交接快照](../../c3/v1/RECORD.md#handoff)只含 r01 的 297 个提名。[A1 格式自测](a1_transfer/README.md)独立于三批自建题，未计作 A1 正式成绩。

同机各角色可访问同一文件系统，隔离靠独立职责、临时目录的输入白名单和文件摘要实现。没有外部保密服务器或独立时间戳。复跑已开封题目属于再现性测试。没有使用模型训练、模板检索或在线反馈。抽选的结构题不能估计自然界中多态的发生率。

<a id="design"></a>
## 怎样保证同一起点、同一步数和匹配费用

**共同模型。** 只保留每个残基的 α 碳（Cα），单点质量和热能都设为 1。用[约化朗之万动力学](propagate.cpp)模拟随机热运动，BAOAB 分裂积分，步长 0.002，摩擦系数 10。每段 160 步，每 32 步保存一帧。位置和速度用双精度连续传播。各组在相同的 A 参考势下演化，不施加提案方向的外力。

- 沿链相隔 1、2、3 位的点用谐振弹簧，平衡距离取 A，系数依次为 40,000、5,500、1,400。其余在 A 中距离小于 0.90 nm 的点对用有限深度接触势。距离变化为 q 时势能为 650 w² [1 − exp(−q² / (2 w²))]，w 为 0.05 nm。相隔至少 3 位且距离小于 0.36 nm 时另加系数 12,000 的谐振排斥。
- 这种势能偏好 A 的接触，可能把真实的新构象拉回。没有显式水、侧链、序列化学、配体、晶格或真实温度标定。几何筛查只能发现部分碰撞和链断裂，不能保证全原子手性或没有穿链。短时维持也不能证明亚稳态。未满足 [B1 的长段与多副本条件](../../b1/v1/PROTOCOL.md)，不移植其他体系的状态边界。

**四组主对照。** 每轮四个探索段和四个复验段，连续四轮。若没有足够提名，复验空位从 A 另起作校准，不用于搜索、提名或确认。每次恰好 32 段、5,120 积分步，计入每段起始力评估共 5,152 次模型力调用。每题每法 6 个种子，相同槽位按种子、轮次和槽号共享随机流，组间配对。各方法分开运行，按种子轮换顺序。

| 组别 | 探索段的起点 |
|---|---|
| restart | 16 段各从 A 重新赋速。 |
| direct | 从 64 个几何提案中选 8 个。第 1、3 轮各新开 4 条，下一轮原样续接，等于每条 320 步。 |
| frontier | 首轮从 A 独立发射 4 条。其后在有效末点中依次取接触改变最多、相对姿态改变最大、低频投影最大和投影方向离前三者最远者。重用完整位置和速度，子分支用新噪声。 |
| hybrid | 每轮 2 个新提案和 2 个物理分支。首轮后按轮次轮换前三种尺度并保留方向探索位。保留生成起点标签，不能把生成跳跃接成物理路径。 |
| reap_like | 补充对照。标准化三个尺度，按单位半径内邻居数选稀疏点，每轮把至多 0.10 权重移向变化最大的分量，再按加权绝对偏离取四点。借鉴 [REAP](https://pubmed.ncbi.nlm.nih.gov/30126271/) 的思路，没有复现原论文实现。 |

**怎样提案。** [几何提案实现](policy.py)围绕相邻 Cα 连线成对转动 32 次，优先切过较少内部联系的轴。另沿 [A 的弹性网络](model.py)最低六个非零模态及其组合提出 32 个构象，迭代修正相邻距离。低频模态只是慢运动的近似方向。排除断链、碰撞、保留不足 70% 原生接触或内部 RMSD 超过 0.60 nm 的起点，再依次最小化最近代表的平均平方距离选 6 个，补 2 个最远点。空位回退 A。此处借用 [B2 的提案规模和名额](../../b2/v1/design.json)，不复用看过参考的开发池。连续传播后不设 0.60 nm 上限。

**怎样计费。** [逐轮代码](search.py)在读 A 前开始计时，含弹性网络构建、提案、筛选、积分、复验、结果压缩和复读校验。CPU 核秒按进程 CPU 时间，墙钟按单调时钟。共同编译、集中写表在每批总墙钟里，独立评分与延长试验另列。解释器启动、临时目录拷贝、资料检索、下载、开发调试和人工时间没有逐项计费。没有调用 GPU，主机有并行项目。缺少单价，不报货币或端到端加速。固定 CPU 预算只接受在截点前完整写出的轮次，不足一轮照计未发现。预算用尽未确认叫右删失，首次成本留空。

<a id="trace"></a>
## 如何追溯每条发现或拒绝

以 [r01](results/2026-12-29/r01/) 为例，其他批次同序。运行号由题号、种子和方法组成。

1. [costs.csv](results/2026-12-29/r01/costs.csv) 记录各环节用量。[rounds.csv](results/2026-12-29/r01/rounds.csv) 给出每轮累计用量以及预测文件的文件名、字节数和摘要。
2. [segments.csv](results/2026-12-29/r01/segments.csv) 中每轮 0–3 号槽探索，4–7 号槽复验或校准。段号为从零开始的轮号乘 8 加槽号。父节点为 −1 表示新根。相对父节点的位移变化为负表示更靠近 A。保留前进和退回记录。
3. [predictions/](results/2026-12-29/r01/predictions/) 中首轮含原池、筛选特征和入选号。每轮的坐标数组 traces 依次按槽、帧、点、轴排列。用 A 加上整数数组除以 10,000 还原 nm。单分量舍入误差不超过 0.00005 nm。门槛和评分均用这份归档精度。无全原子力标签。
4. [validation.csv](results/2026-12-29/r01/scores/validation.csv) 中每个提名有两条独立复验。只认两条均过关、其他根也抵达同一候选、所有相关末三帧均匹配隐藏结构的结果。不同根指同次运行的不同发射起点，没有共享模拟父段。共用 A 和提案池，不能按根数计算统计显著性。
5. [discoveries.csv](results/2026-12-29/r01/scores/discoveries.csv) 按题、方法和种子计一次。正题另报复验后不能匹配的未知候选，对照题报告新状态告警。伪候选用复验淘汰数除以实际提名数，无提名留空。对照告警和复验淘汰含义不同。[summary.csv](results/2026-12-29/r01/scores/summary.csv) 的 Wilson 95% 区间是逐题、逐方法的种子重复区间，无多重比较校正。

<a id="extra"></a>
## 重复出现的未知候选能否维持更久

**揭盲后的复查不改主成绩。** [跨种子匹配](frontier.py)只用冻结的 A 与轨迹，取题目、方法均相同且两次独立初速都支持的提名。用前三个种子找候选，后三个作复核。要求双方末三帧均在对方中心 0.10 nm 内。按归档次序跨方法去除中心间距不超过 0.10 nm 的重复项。候选清单的 valid_structure 仅表示通过 Cα 检查，usage 固定为 review_only。

[延长试验](followup.py)对每个保留中心换四个新随机流，种子 64001–64004。每条用同一模型连续传播 1,600 步，从这条轨迹分别截取第 160、320、640、960、1,280、1,600 步结束的末三帧窗口。检查其相对原候选的位移和原预设门槛。同一中心的多个窗口相关，不能按帧数计算独立性或速率。复验不读隐藏坐标，增加的计算单列。离开候选中心也可能走向其他方向，不等于回到 A。

<a id="run"></a>
## 怎样离线复算

本轮的搜索、封存、重算和新增本地链接检查均已通过。2026-12-29 22:34 另跑[全库检查](../../../../tests/check.py)，在 `dynamics/README.md` 的行号链接 `conditioned_protein_properties.md#L46` 处中止，检查器把行号作为 HTML 锚点。独立遍历还发现当时 B2 记录的来源锚点未写入。未改动这些文件。

从仓库根目录执行。主试验使用 Apple M2 Pro、macOS 26.5.2、系统 Python 3.9.6、NumPy 1.26.2、Apple clang 17 和 C++17。只读复核会在临时目录编译积分器，检查力与势能有限差分、连续分段与不分段的一致性、刚体变换、镜像、重复帧和碰撞。重新验封、判分和延长复验，不覆盖原件。精确字节重放需要相同数值库、架构及编译器。

```sh
py="$PWD/.venv/bin/python"
cd molecular_dynamics/database/frontier/b3/v1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
shasum -a 256 -c SHA256SUMS
/usr/bin/python3 -B regression/replay.py
/usr/bin/python3 -B test_score.py -v
"$py" -B synthetic/verify.py synthetic/results/2026-12-29/r01 --full
/usr/bin/python3 -B a1_transfer/selftest.py -v
/usr/bin/python3 -B verify.py
/usr/bin/python3 -B verify.py --full
```

用 `--run r01`、`--run r02` 或 `--run r03` 可单独核验一批。加 `--full` 会在临时目录重新执行全部搜索，核对预测文件摘要和逐段表，耗时本身不要求复现。若只想另存一次匿名搜索，用以下命令。新目录已存在时脚本终止，不会覆盖历史。

```sh
tmp=$(mktemp -d)
sh run.sh "$tmp/new" panel
receipt=$(shasum -a 256 "$tmp/new/freeze.json" | cut -d ' ' -f 1)
/usr/bin/python3 -B rescore.py r01 "$tmp/new" "$receipt" "$tmp/score"
```

<a id="refs"></a>
## 原始条件、程序和归档

[rescore.py](rescore.py) 按已存的评分回执检查封存文件。第二、三批复算分别把上例中的 panel 和 r01 换为 replication 和 r02、midrange 和 r03。

- 选题、PDB 原文链接及逐条限制见 [panel/README.md](panel/README.md)、[replication/README.md](replication/README.md)、[midrange/README.md](midrange/README.md)。三批原件分别见 [r01](panel/sealed/sources.tar.gz)、[r02](replication/sealed/sources.tar.gz)、[r03](midrange/sealed/sources.tar.gz)。
- 搜索与判分见 [run.sh](run.sh)、[search.py](search.py)、[policy.py](policy.py)、[model.py](model.py)、[propagate.cpp](propagate.cpp)、[readback.py](readback.py)、[evaluate.py](evaluate.py)。独立评分只读取通过清单验证的预测。参考 [Atilgan 等的各向异性网络](https://pubmed.ncbi.nlm.nih.gov/11159421/)和 [REAP](https://pubmed.ncbi.nlm.nih.gov/30126271/)。本轮自行定义模型参数、筛选和预算。
- 分析与复算见 [diagnostic.py](diagnostic.py)、[frontier.py](frontier.py)、[followup.py](followup.py)、[collect.py](collect.py)、[verify.py](verify.py) 和 [test_score.py](test_score.py)。最后一项独立构造抵达、同根伪重复、复验失败和对照误报，检查即使实测没有阳性也能正确计分。
- 预测目录入口见 [r01](results/2026-12-29/r01/freeze.json)、[r02](results/2026-12-29/r02/freeze.json)、[r03](results/2026-12-29/r03/freeze.json)。各批评分回执与耗时见 [r01](results/2026-12-29/r01/scores/audit.json)、[r02](results/2026-12-29/r02/scores/audit.json)、[r03](results/2026-12-29/r03/scores/audit.json)。[B3 v1 完整性清单](SHA256SUMS)锁定本版文件。汇总保留批次和运行号，[combined/](results/2026-12-29/combined/) 不合并三批命中率。
