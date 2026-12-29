# D1 v2 研究记录｜独立留出、正式盲测、失败与复算

2026-12-29，北京时间。首轮只在五个已参与开发的域上回放。本轮增加四个从未参与坐标模型拟合的域、真实条件变化和正式盲测。**校正数据在相同例数、相同预期费用和单次开支上限下均未通过四项验收。** 未启动训练库扩产。[结论页](../README.md) · [模型卡](model_card.md)

[时间线](#history) · [费用](#cost) · [错误与限制](#fail) · [复算](#run) · [版本和来源](#refs)

<a id="history"></a>
## 哪些结果在看答案前锁定

| 北京时间 | 研究问题与执行记录 | 可核对原件 |
|---|---|---|
| 22:36–22:39 | 保留首轮全部权重，噪声沿相邻残基的局部坐标轴旋转并传播，固定相关系数 0.5。先存 264 组坐标，再按旧规则评分 | [002 冻结](runs/2026-12-29-D1-002/freeze.json) · [配对差值](runs/2026-12-29-D1-002/results/noise.csv) |
| 22:39–22:44 | 通过 CATH 4.3.0 和 mdCATH 版本清单筛选四域。这里只看元数据。22:44:38 固定分层、预算、判据和温度 | [预定规则](transfer/protocol.md) · [时间和哈希](transfer/runs/2026-12-29-D1-E02/plan.txt) |
| 22:40–22:51 | 复核全原子起点和 B3 公开起点。A1 的 12 份提交全部获得回执后，独立评测进程才判分。A1 与 B3 的子目录均使用 B02 编号，请连同目录名区分 | [物理复核](physical/README.md) · [B3 回放](endpoints/README.md) · [A1 提交](blind/README.md) · [独立汇总](reviewer/README.md) |
| 22:46–22:54 | 五旧域训练，新四域只供测试。每域先制备一次，分别在两个温度用 31901、31902 两个初速，单条 5,000 步。部分参考与训练并行生成，预测进程只读序列、权重及允许的起点。22:51 封存后再评分 | [E02 训练](transfer/runs/2026-12-29-D1-E02/fit/freeze.json) · [有起点](transfer/runs/2026-12-29-D1-E02/start/freeze.json) · [无起点](transfer/runs/2026-12-29-D1-E02/sequence/freeze.json) |
| 同期独立对照 | 核磁表观占比、连续段内首次离格、三阱联合输出分别使用独立的许可和真值。E02 预测冻结后才让 H02 使用四个域的低温数据 | [X01](experimental/README.md) · [T02](dynamics/README.md) · [J01](joint/README.md) · [H02](temperature/README.md) |
| 22:55 起 | 追加起点相似度与首发日期审计、新初速复查、共享种子重采样。未改变原权重、评分或盲题 | [20 对结构](transfer/runs/2026-12-29-D1-E02/exposure/align.csv) · [初速](transfer/runs/2026-12-29-D1-E02/velocity/domains.csv) · [交叉检验](transfer/runs/2026-12-29-D1-E02/audit/crossed.csv) |

23:07–23:13，使用相同版本及种子从原始输入完整重跑 E03。归档坐标的离线再评分可逐字节复现。从原始分子重新制备的坐标有差异，保留两次完整结果。三层平均误差的方向与联合判定不变。[逐项复查](transfer/README.md#repeat) · [E03 冻结预测](transfer/runs/2026-12-29-D1-E03/start/freeze.json) · [重跑回执](transfer/runs/2026-12-29-D1-E03/receipt.json)

<a id="cost"></a>
## 哪些费用能相加

以下为本机实测。并行工作重叠，不能把各行墙钟秒数相加作为研究历时。训练来源的历史采购成本另按[预算口径](transfer/README.md#budget)核算。设备单价、原始 mdCATH 模拟与核磁实验工时未知，金额留空。没有一对方法满足全部质量门槛，等精度加速和盈亏平衡点均不可计算。

| 范围 | 墙钟秒 | CPU 核秒 | 记录范围和原件 |
|---|---:|---:|---|
| 002 相关采样 | 1.297 | 0.889 | [216 个任务](runs/2026-12-29-D1-002/decode.csv)，含复用对照，未重复收训练费 |
| 新增全原子复核 | 160.13 | 491.14 | [40 次回放](physical/README.md#cost)，两批各用四个单线程进程，含失败 |
| E02 四次准备与 16 条新参考 | 172.356 | 18.360 | [20 项 OpenCL 记录](transfer/runs/2026-12-29-D1-E02/results/simulation.csv)。准备 18.156 秒，320 K 参考 76.791 秒，348 K 参考 77.408 秒 |
| E03 重跑四次准备与 16 条参考 | 257.156 | 14.833 | [同种子重跑明细](transfer/runs/2026-12-29-D1-E03/results/simulation.csv)，仅作复核，不并入训练或增大样本量 |
| E02 训练 | 0.749 | 0.558 | [48 个任务](transfer/runs/2026-12-29-D1-E02/fit/jobs.csv) · [训练曲线](transfer/runs/2026-12-29-D1-E02/fit/loss.csv) |
| E02 生成 | 2.441 | 1.833 | [有起点 528 次](transfer/runs/2026-12-29-D1-E02/start/jobs.csv) · [无起点 96 次](transfer/runs/2026-12-29-D1-E02/sequence/jobs.csv) · [新初速 60 次](transfer/runs/2026-12-29-D1-E02/velocity/jobs.csv) |
| E02 评分 | 23.671 | 13.538 | [首次成功评分](transfer/runs/2026-12-29-D1-E02/receipt.json)。长参考提取另用 [1.373 墙钟秒](transfer/runs/2026-12-29-D1-E02/long/costs.csv) |
| T02、H02、X01 | 3.788、6.467、0.208 | 3.481、3.733、0.206 | [短时事件](dynamics/README.md#cost) · [温度](temperature/README.md#failures) · [核磁](experimental/README.md#replay) |
| J01 合成训练与评分 | 2.094 | 1.748 | [合成费用表](joint/2026-12-29-D1-J01/costs.csv)，与两档人为设定的预算单位分开 |

A1 的 12 份提交申报墙钟合计 13.036 秒，冻结命令 1.615 秒，独立评分命令 2.534 秒。[逐次记录](reviewer/runs/2026-12-29-D1-B02/costs.csv) · [B3 另计的费用](endpoints/README.md#method)。压缩文件体积可用 `du -sh molecular_dynamics/database/frontier/d1` 复查。四个下载原件在缓存中，未随仓库上传。[下载字节与续传记录](transfer/runs/2026-12-29-D1-E02/downloads.csv)

<a id="fail"></a>
## 出现过哪些失败，怎样处理

- CATH 分类首次传输超时，重取完整 37,121,458 字节文件。三个 HDF5 大文件因低速改用 HTTP 续传，分别核对总字节及源端 SHA-256。没有用残片训练。中断前准确耗时未知。
- E02 第一次计算温度响应时，通用评分器还要求原始 Rg 分布，引发 [KeyError](transfer/runs/2026-12-29-D1-E02/failed-01/error.log)。保留[原代码](transfer/runs/2026-12-29-D1-E02/failed-01/score.py.txt)，改为直接比较四个逐项变化量，未改动预测。模拟日志中的 init_s 从同一进程启动时起计，后续任务会重复包含前项。汇总只用各次 wall_s。
- 100 个物理起点中 15 个未获得合格末帧，保留报错和形变，不重试补齐。[逐起点状态](physical/2026-12-29-D1-002/results/frames.csv)。A1 的六道已知端点路径题不属于本次单端发现评测，全部登记拒答。B3 两种噪声共 9,216 帧，有一帧初筛失败。
- G3 的核磁采集共享同一样品，荧光反例条件不一致。G4 的事件窗不等同于稳态。合成评分的首版与修订记录存于 [J01 历史目录](joint/history/scorer-v1/)。实际短时发射、合成过程和温度实验不相互授权标签。

<a id="run"></a>
## 如何在不改原件的前提下重算

主环境 Python 3.11.5、NumPy 2.4.6、pytest 9.1.1。从仓库根目录执行。公开版本重训外部模型，复算两种输入的预测、全部 E02 分数、配对区间、结构诊断、合成和真实短片段结果，并核对 A1 匿名回执。B3 只发布公开起点和评测接口，公开复算重生预测并核验归档的评分摘要。在具有 B3 本机评测材料的工作区另按原判据重算。A1 私有判分密钥和每题评测结果不在发布范围内。

```sh
V=molecular_dynamics/database/frontier/d1/v2
PYTHON=.venv/bin/python sh "$V/verify.sh"
```

如需从原件重新运行 E02，另备 h5py 3.9.0 和 NumPy 1.24.3 的解释器，以及 Apple M2 Pro、OpenMM 8.6.1、NumPy 2.5.5、Python 3.13.5 和原生 OpenCL 单精度环境。硬件与浮点实现可能改变积分轨迹。下列命令使用新目录，默认解释器路径见[脚本](transfer/rebuild.sh)，可通过 H5PYTHON 和 MDPYTHON 替换。全原子回放另用 [OpenMM 8.3.1 的 CPU 环境](physical/README.md#cost)。

```sh
V=molecular_dynamics/database/frontier/d1/v2
CACHE="$(mktemp -d)"
OUT="$(mktemp -d)/E02"
sh "$V/transfer/rebuild.sh" "$OUT" "$CACHE"
```

[相似度核对](transfer/exposure.py)另用 tmtools 0.3.0，第二个参数为存有[九个 PDBe JSON](transfer/runs/2026-12-29-D1-E02/exposure/dates.csv)的目录，按小写 PDB 号命名。复算命令为 `.venv/bin/python -B -m molecular_dynamics.database.frontier.d1.v2.transfer.exposure "$OUT" "$CACHE" "$OUT/exposure"`，需先把相应 JSON 放入缓存。其他试验的训练与核验命令见时间线中各自的记录。

<a id="refs"></a>
## 如何识别版本和来源

- 本轮开始时 Git 基线为 `36ae852`，研究分支 `research/d1-20261229`。原工作区含同步进行的其他课题，D1 以[首轮逐文件校验](../v1/SHA256SUMS)、[本轮逐文件校验](SHA256SUMS)和各实验预测冻结文件确定版本。[首轮原页](../README_v1.md) · [固定入口](../README.md) · [总计划](../../../../../prd/dynamic_protein_generation.md#d1) · [分工表](../../../../../prd/dynamic_protein_tracks.csv)
- [外部数据清单与原始链接](transfer/external.csv) · [mdCATH 数据与引用](transfer/protocol.md#ref) · [A2 来源规则](../../a2/v1/sources.py) · [总体验收程序](../../internal/assess.py)。CATH 分类文件 SHA-256 为 `39ba309f1ce007bebb3c0b1338b97f31c4638f0fce012a10acf8ef21ad5c607e`。
- [核磁数据许可与来源](experimental/README.md#replay)。主文按 CC BY 4.0 使用，涉及补图 S1 读数的联合回放按 CC BY-NC 4.0 限非商业研究，未转载原图和 PDF。
