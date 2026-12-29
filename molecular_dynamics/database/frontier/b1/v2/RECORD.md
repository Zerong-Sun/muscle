# B1 v2 研究记录｜45 个整域条件和 36 个侧链候选均未通过分态复核

2026 年 12 月 29 日，UTC+8。目标是检验连续运动能否划成有独立再访、驻留远长于态内松弛的两个状态。**沿用 [v1 的判据](../v1/PROTOCOL.md#gate)，没有真实条件满足全部要求。** 新增结果支持连续表示和短时局部复验。保留三帧口径的原始结果，另列单帧复查。所有程序只在各自温度、副本内统计连续时间。

[整域](#whole) · [侧链](#local) · [确认时长](#confirmation) · [独立性和物理复验](#physical) · [交接格式](#handoff) · [过程与成本](#cost) · [复算](#replay) · [来源](#sources)

<a id="whole"></a>
## 九个结构域能否分成两个状态

[首批五域](../v1/FEATURES.md)与[新增四域](../../d1/v2/transfer/external.csv)来自同一版 mdCATH。按 320、348、379、413、450 K 分析，每温度取五个生产副本的前 400 帧，间隔 1 ns，首末相距 399 ns。225 条轨迹共 90,000 帧，其中副本 0、1 共 36,000 帧用于拟合，副本 2–4 共 54,000 帧用于检验。不同温度和不同副本不拼接。各域的生产副本共享平衡起点，项目已使用部分轨迹做其他研究，不能宣称全新盲测。

[增加四域前的方案](external/plan.json)与[散列](external/precheck.sha256)沿用首轮的 96 维几何表示。按序列八等分，用区段间的距离、朝向、主链扭转角的正余弦和溶剂可及表面积拟合。这里的方向描述链内区段，缺少多结构域之间相对转动的独立实测。主投影由时间滞后独立成分分析（tICA）给出，拟合滞后 4 ns。接触对以序列间隔至少 4、初始 Cα 距离小于 9.5 Å 筛选，逐帧按小于 8 Å 判定。原始蛋白轨迹缺少逐帧水坐标。[提取程序](external/extract_input.py) · [13 项检验](external/results/2026-12-29/B1-EXT-01/variants.csv)

下表汇总[逐条件结果](results/2026-12-29/B1-v2/summary.csv)和[分侧区间](results/2026-12-29/B1-v2/lifetimes.csv)。相关性达标指留出副本等权平均 4 ns 自相关至少 0.50。换侧只数相邻两次确认访问分属不同侧的次数。每域有五个条件、十个侧区间。真实轨迹缺少状态真值，表中不把初筛通过率当作识别准确率。

| 结构域 | 相关性达标的温度数 | 初筛通过数 | 确认换侧次数 | 有驻留与松弛比区间的侧数 |
|---|---:|---:|---:|---:|
| 1ha8A00 | 5 | 0 | 11 | 0 |
| 1e8rA00 | 5 | 0 | 13 | 3 |
| 1kloA01 | 5 | 0 | 18 | 2 |
| 1kwgA03 | 2 | 1 | 28 | 5 |
| 1gcyA02 | 5 | 0 | 51 | 3 |
| 1ng6A02 | 3 | 0 | 30 | 2 |
| 1pyvA00 | 4 | 0 | 80 | 7 |
| 1rquA01 | 4 | 0 | 76 | 5 |
| 2a28A00 | 1 | 0 | 21 | 3 |
| 合计 | 34 | 1 | 328 | 30 |

在[原批](../v1/results/2026-12-29/03-md/variants.csv)和[新增批](external/results/2026-12-29/B1-EXT-01/variants.csv)中，主成分分析（PCA）、tICA、马尔可夫过程变分法（VAMP）分别有 29、34、34 个条件达到相关要求，三者各只有 1 个通过相应初筛。逐轨迹打乱投影后为 0/45。tICA 的 43 个条件未见足够低的双峰间谷底。即便投影缓慢、越界很多，也可能只是同一区域内的连续运动。

共 5,507 次投影跨零，应用核心区、确认时长和退出缓冲后数到 328 次换侧。两者口径不同，差额无法认定为误报。[1,119 段记录](results/2026-12-29/B1-v2/events.csv)中有 105 段未看到入口，75 段未看到出口，242 段为经对侧返回的再访。这些段共享副本。[寿命表](results/2026-12-29/B1-v2/lifetimes.csv)按[原定义](../v1/VISITS.md)以完整副本重采样。90 侧中 43 侧可以报告驻留中位数的描述区间，30 侧可以报告驻留与松弛时间比的区间。缺项留空。

原定划分须通过初筛和全部敏感性检查，新批还要求十种两两拟合组合中至少八种通过。原定划分已全部失败。另看[首批 250 次](../v1/results/2026-12-29/04-resplit/splits.csv)和[新增 200 次](external/results/2026-12-29/B1-EXT-01/splits.csv)重分配，只有 1kwgA03 在 348 K 拟合副本 2、4 时通过原全套检查。事后改选会引入选择偏差。

<a id="local"></a>
## 局部侧链是否给出更稳定的开关

侧链第一扭转角 χ₁ 描述 N、Cα、Cβ 和侧链 γ 原子的相对取向。按[局部方案](local/plan.json)排除两端各三个残基、脯氨酸和缺所需原子的残基。在九域的 320、348 K 上，[筛查 304 个残基的 608 个温度组合](local/inputs/screen.csv)，491 个可排名。先在副本 0、1 检查核心与再访，按两条副本较低的 4 ns 相关乘以较小核心比例的平方根排名。每域每温度选两个，锁定 [36 个提名](local/inputs/nominations.json)，涉及 31 个不同残基，再提取[留出特征](local/inputs/held.json)。

主方法使用 χ₁ 的正余弦。替代表征使用 γ 原子到邻近主链七个位置的距离，原程序的 `contacts` 在本表中表示这七个连续距离。沿用整域判据，另要求三条留出副本均有双向再访。下表仅列[通过初筛的七个提名](results/2026-12-29/B1-v2/local.csv)。这里的驻留值按三帧确认，重分配通过数只统计原有联合判据。

| 结构域、温度和残基 | 两侧驻留中位数，ns | 原划分未通过的检查 | 通过的划分数 |
|---|---|---|---:|
| 1ha8A00，320 K，LEU44 | 6、14 | 隔帧 | 0/10 |
| 1e8rA00，320 K，TRP44 | 23、6 | 扩大核心阈值、增加确认时长、隔帧、滞后 8 ns、换距离 | 0/10 |
| 1e8rA00，320 K，ARG48 | 13、12 | 隔帧、换距离 | 0/10 |
| 1kloA01，320 K，VAL29 | 7、16 | 隔帧 | 1/10 |
| 1ng6A02，320 K，VAL111 | 23、17 | 换距离 | 4/10 |
| 1ng6A02，320 K，VAL130 | 23、8 | 增加确认时长、隔帧 | 0/10 |
| 1ng6A02，348 K，VAL111 | 10、13 | 换距离 | 6/10 |

1ng6A02 的 VAL111 在 320 K 下，两侧角度的圆周均值为 171.5°、−56.5°。原投影驻留中位数的 95% 描述区间为 23–98 ns、7–87 ns。换距离后，两种标签的交并比高达 0.974，但负侧未通过时间尺度要求。348 K 下两种标签的交并比降至 0。共同几何取向不足以确认稳定开关。[逐项判据](local/results/2026-12-29/B1-LOC-01/variants.csv) · [分侧区间](local/results/2026-12-29/B1-LOC-01/lifetimes.csv) · [访问](local/results/2026-12-29/B1-LOC-01/events.csv)

对原定划分的每条留出轨迹，独立循环平移距离标签 999 次，以两侧中较低的交并比检验同步性，允许整体交换符号。按 36 次提名做 Bonferroni 校正后，有 25 个组合达到 0.05，原始 p 值都落在分辨率下限 0.001，校正后为 0.036。角度与距离共用 γ 原子，漂移也会影响错位对照。该项仅说明几何同步。另有一次逐副本时间打乱，不能当作多次独立置换。[错位统计](local/results/2026-12-29/B1-LOC-01/summary.csv)

选位在读取该任务留出特征之前完成。[分析前散列](local/before_test.sha256)生成于特征提取之后。其余九种[重分配](local/results/2026-12-29/B1-LOC-01/splits.csv)沿用原提名，检验副本可能参与过选位，只用于判断敏感性。局部与整域也共用帧，样本数不得相加。

<a id="confirmation"></a>
## 三帧确认会不会抬高驻留估计

[合成对照](../v1/results/2026-12-29/02-controls/scores.csv)中，10 组双态都被识别，30 个反例没有误报，但仅 16/20 个区间包含完整驻留中位数。v2 的[区间校准](intervals/README.md#coverage)固定可区分两侧的已知坐标，以 512 组开发样本选方法，另用 3,200 组新样本验收。长窗四组同时覆盖两侧**经确认访问的中位数**从 1,089/1,600 增至 1,550/1,600，区间更宽。非对称 3 × 400 帧只有 90/400 击中，另有 305 次连两侧区间都无法给出。新法不替代真实短窗原表。

混合快慢出口时，完整中位数为 2 步，三帧确认后为 28 步。[1,600 组新样本](intervals/README.md#guard)再加一道复查。只改变确认所需帧数，要求两个侧的单帧、三帧中位数均可估计，较小值至少为较大值的一半。混合组从 199/200 通过初筛降至 3/200。单帧也可能把快速抖动算作访问。此项用于揭示敏感性，不能独立确认分态。

[合并程序](release.py)对所有条件补做同一项事后诊断。45 个整域条件中 10 个满足两侧时长稳定要求，和初筛同时满足的为 0 个。36 个侧链提名分别为 17 个、4 个。所有候选在原定联合判据下已失败，没有事后提高门槛造成的撤回。

<a id="physical"></a>
## 同一条件还能获得哪些独立证据

- **延长原窗口。** [副本核查](replicas/README.md)查过公开目录和 726 条本地相关记录，未找到 1kwgA03 同协议新增长副本。追回旧留出副本的 260 帧，320 K 的共同窗增至 450 帧，348 K 增至 420 帧。滞后 8 ns 时，320 K 较弱一侧的比值下限从 2.5 升至 6.75，但接触特征交并比只有 0.630，谷底比为 0.675，仍超过上限 0.50。348 K 的主投影谷底比为 0.671。只解除了部分观察截断。
- **改变起点周围的水和初速。** [24 次新短模拟](physical/README.md)的 12 个配对起点在所有保存帧保持同侧。使用不同力场且观察只有 1 ps。近邻水净增 45–87 个，无法视为平衡环境。[旋转复核](physical/rotation/README.md)显示一个末帧核心判断随数值细节变化。
- **核对上游交接。** [B2、C5、A1 复核](transfer/README.md)针对各自已有批次。B2 首轮 108 段共 2,100 帧，17 个起点中 15 个保留短时局部可行，4、15 号降级。C5 两次配对分歧为 70/288、129/576，1,728 条中 391 条越界，无一帧达到三对内部变化。A1 的 36 个公开起点反例无误报。未读取隐藏答案，没有改写其他方向后续批次。
- **唯一下一因素。** 两个温度各新增三条同协议独立生产副本，保持模型、温度、保存间隔、窗口和门槛。由 B1 核对来源、初速或随机流、重复片段，再应用全部原判据。[接收程序](intake/README.md)已通过旧轨迹回放和拒收测试。真实新批次尚缺，来源独立性须结合运行记录人工复核。

<a id="handoff"></a>
## 下游怎样读取连续坐标

[合并索引 states.json](results/2026-12-29/B1-v2/states.json)包含 45 个整域条件和单独拒判的 Villin。每个模型只适用于自身结构域与温度。提取的特征按记录顺序与模型权重内积后加偏置，结果为无量纲投影。一个模型的正负号和振幅不能套到其他模型。新增四域沿用原始 HDF5 文件及组路径定位，没有新增 A2 记录号。

[continuous.npz](results/2026-12-29/B1-v2/continuous.npz)以 `projection_key` 读取，每项三行按 `held_out` 顺序排列，每行 400 帧。C4 可直接检查连续运动。没有可发给 C3 的真实跨态时钟。结构、力、占比、时间四项有效性标记均为假。原来的 [C3 和 C4 对照表](../v1/results/2026-12-29/05-handoff/crosswalk.csv)仅覆盖首批 26 项。

- [summary.csv](results/2026-12-29/B1-v2/summary.csv)与[local.csv](results/2026-12-29/B1-v2/local.csv)的 `ratio_0`、`ratio_1` 表示单帧与三帧中位数中较小值除以较大值，范围 0–1。`stable_confirmation` 表示两侧都满足复查。局部表还列出每侧的帧数、圆周均值和平均向量长度。长度越接近 1，角度越集中。
- [lifetimes.csv](results/2026-12-29/B1-v2/lifetimes.csv)的 `ratio` 是驻留中位数除以态内松弛时间，采用无量纲比值。两种时间用 ns。区间不可识别时留空。未确认帧为 −1，试分 0、1 只存在于源批次的诊断记录。
- [events.csv](results/2026-12-29/B1-v2/events.csv)用零起始帧号，区间左闭右开。进入在连续满足条件后回填，在线使用时要等到 `confirmed` 帧。右删失只计至最后保存帧。未在两种访问之间经过对侧的同侧返回不计为独立再访。

<a id="cost"></a>
## 研究过程与计算开销

2026 年 12 月 29 日 23 时至 23 时 36 分在本机完成分析和首轮离线复验。下表列进程 CPU 核秒，合计时按未取整值计算。并行任务用时有重叠，分项耗时不等于用户等待时间。新增 GPU 均为 0 小时，未取得货币单价。未计入历史 mdCATH 模拟、下载、环境安装和交互调试。原五域账本见 [v1](../v1/RECORD.md)。

| 阶段 | CPU 核秒 | 逐次记录与判定 |
|---|---:|---|
| 区间开发、测试和确认复查 | 1.16、8.93、8.05 | [三批次账本](intervals/README.md#run)，8 类场景 5 类通过 |
| 原窗口尾段提取、重放、清查 | 18.46 | [费用明细](replicas/README.md#rerun)，再次重建另计 19.01 |
| 上游短轨与反例核查 | 3.21 | [逐次成本](transfer/results/2026-12-29/B1-transfer-001/costs.csv) |
| 新增四域特征、200 次划分 | 264.99、9.56 | [输入记录](external/inputs/) · [逐划分](external/results/2026-12-29/B1-EXT-01/costs.csv) · [总计](external/results/2026-12-29/B1-EXT-01/freeze.json) |
| 侧链选位与提取、360 次划分及错位检验 | 4.51、7.39 | [输入记录](local/inputs/) · [逐划分](local/results/2026-12-29/B1-LOC-01/costs.csv) · [总计](local/results/2026-12-29/B1-LOC-01/freeze.json) |
| 新起点选取、24 次短模拟、评分、旋转核查 | 0.36、984.56、1.67、24.77 | [原始计时](physical/README.md#run)，每臂独立记录 |
| 接收工具重放旧轨迹 | 10.36 | [运行记录](intake/results/2026-12-29/01-v1-replay/run.json)，新增副本数为 0 |
| 合并 81 项诊断 | 0.21 | [分批计时](results/2026-12-29/B1-v2/costs.csv) · [交付散列](results/2026-12-29/B1-v2/audit.json) |
| 独立重建七份特征或起点 | 167.07 | [重建记录](results/2026-12-29/B1-raw-check/rebuild.csv)，7/7 压缩文件逐字节一致 |

开发中，局部提取首次导入失败，改为通过实验模块访问驻留函数后才开始读取原始数据。短模拟分批后，串行任务在第 08 号遇到已有文件并按设计停止，24 份日志均成功。首次全量离线验证误把旋转表中的两列耗时纳入字节比对，已改为逐项比较科学结果，计时仍原样保存。独立目录复核耗时 57.832 秒，46 项测试通过。[复核记录](results/2026-12-29/verification/replay.log)

<a id="replay"></a>
## 如何复算与检查原件

在仓库根目录执行。第一条使用 Python 3.11.5、NumPy 2.4.6、PyArrow 21.0.0 复算 v1、区间、尾段、接收测试、交接和 v2 两批投影，另核对物理归档散列。第二种方式再从保存的原子坐标重算短轨投影、水和旋转敏感性。此处物理解释器为 base Python 3.11.5、NumPy 1.24.3、SciPy 1.11.1、MDTraj 1.11.1.post2。两者任选其一，输出只写入临时目录。不同数值库可能影响边界值及文件字节。

```sh
d=molecular_dynamics/database/frontier/b1/v2
.venv/bin/python -B "$d/verify.py"
PYTHONPATH="$PWD/outputs/properties/v35/xtc-env" .venv/bin/python -B "$d/verify.py" --physical-python "$(command -v python)"
```

另从原始 HDF5 重建时需要 h5py 3.9.0。以下按[首批清单](../../sampling/source.csv)和[新增清单](../../d1/v2/transfer/external.csv)的域名读取，先核对 SHA-256。若本机已缓存可复用原目录中的 `域名.h5`，跳过下载循环。重建不写入正式输入目录。重做 24 次短模拟的环境、脚本和计时另列在[物理复验](physical/README.md#run)。

```sh
d=molecular_dynamics/database/frontier/b1/v2
w=$(mktemp -d)
mkdir "$w/raw"
rev=5e3ed8aec62b689e01751db16275fdcdbc39e47f
for name in 1ha8A00 1e8rA00 1kloA01 1kwgA03 1gcyA02 1ng6A02 1pyvA00 1rquA01 2a28A00
do
  curl -fLsS "https://huggingface.co/datasets/compsciencelab/mdCATH/resolve/$rev/data/mdcath_dataset_${name}.h5" -o "$w/raw/$name.h5" || exit 1
done
export PYTHONPATH="$PWD/outputs/properties/v35/xtc-env"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for name in 1ng6A02 1pyvA00 1rquA01 2a28A00
do
  python -B "$d/external/extract_input.py" "$w/raw" "$w/external" "$name" || exit 1
done
python -B "$d/local/extract_sites.py" "$w/local" "$w/raw"
python -B "$d/local/extract_sites.py" "$w/local" "$w/raw" --test
python -B "$d/physical/starts.py" "$w/raw/1kwgA03.h5" "$w/phys"
.venv/bin/python -B "$d/rebuild_check.py" "$w" "$w/check.csv"
```

仅重做分析或生成同结构的交接文件时，用已归档的输入即可。前两条各自将新分析写入临时目录，最后一条汇总已经冻结的正式批次，不会自动混入刚重跑的批次。

```sh
d=molecular_dynamics/database/frontier/b1/v2
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
w=$(mktemp -d)
.venv/bin/python -B "$d/panels.py" "$w/ext"
.venv/bin/python -B "$d/local/evaluate.py" "$w/sites"
.venv/bin/python -B "$d/release.py" "$w/release"
```

<a id="sources"></a>
## 原始资料、程序和版本

[GitHub 研究分支](https://github.com/Zerong-Sun/muscle/tree/research/b1-20261229/molecular_dynamics/database/frontier/b1)从 A1、A2 公开版本 `a642f3c` 建立。依赖提交 `b69f5a3` 保留 B1 实际读取的其他方向数据、复算所需文件及引用页。引用页中指向其他方向完整实验的链接需在对应版本中打开。B1 的 45 个整域条件、36 条局部提名和所有正式结论都可在本分支内复算，不需要下载隐藏答案或原始大轨迹。

- [总计划 §B1](../../../../../prd/dynamic_protein_generation.md#b1) · [分工表](../../../../../prd/dynamic_protein_tracks.csv) · [首轮结论](../V1.md) · [v1 过程](../v1/RECORD.md) · [v1 冻结文件](../v1/LOCK.sha256) · [v2 归档校验表](LOCK.sha256)
- [mdCATH 原文第 3 节](https://arxiv.org/html/2407.14794v1#S3) · [固定数据版本](https://huggingface.co/datasets/compsciencelab/mdCATH/tree/5e3ed8aec62b689e01751db16275fdcdbc39e47f) · [侧链旋转异构体参考](https://dunbrack.fccc.edu/lab/bbdep2010_tutorial) · [原始五域清单](../../sampling/source.csv) · [四域补充清单](../../d1/v2/transfer/external.csv)
- [整域提取](external/extract_input.py) · [侧链提名](local/extract_sites.py) · [局部复验](local/evaluate.py) · [共用程序](panels.py) · [复建检查](rebuild_check.py) · [交接程序](release.py) · [测试](test_release.py) · [离线回放](verify.py)
- [新增整域原件](external/results/2026-12-29/B1-EXT-01/) · [侧链原件](local/results/2026-12-29/B1-LOC-01/) · [短模拟原件](physical/results/2026-12-29/B1-PHY-01/) · [合并交接文件](results/2026-12-29/B1-v2/)
