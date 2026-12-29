# A3 v1 研究记录｜用留出荧光和核磁检验构象权重

2026 年 12 月 29 日（北京时间），运行号 `run-01`。用已发表的配对观测重放生成、冻结、评分和区间求解。研究者可以看到原图，代码隔离两种测量。**保留观测误差和可行区间，暂停把得到的权重用于监督训练。** [结论与图](../README.md) · [同管核磁独立记录](nmr/RECORD.md)

[过程](#history) · [输入与条件](#panel) · [前向计算](#forward) · [占比上下界](#limits) · [复算与费用](#verify) · [独立复核](#acceptance) · [原始资料](#refs)

<a id="history"></a>
## 哪些检查改变了分析

| 时间 | 核查与决定 | 留下的证据 |
|---|---|---|
| 23 时 09–13 分 | [A2](../../a2/README.md) 无已核验的平衡权重。公开散射论文的补充表未能核实，改从正文图 2I 的矢量标记提取两组坐标 | 保留匿名点位，逐点染料标尺、蛋白名和完整实验误差待核实，不从拟合曲线取值 |
| 23 时 14–17 分 | 设定无序链对照、固定标尺、端距事件和观测容差。用已知二聚体和数值小角斜率核对前向式 | [模型](forward.py) · [输入](inputs/guinier.csv) · [回归测试](../../../../../tests/test_dynamic_a3.py) |
| 23 时 18–20 分 | 四个种子分别生成、改权。先保存所有预测和三组分歧最大的测量编号，再读荧光。预跑写入摘要时遇到 NumPy 整数无法编码为 JSON | 改用原生数值，补逐点停止标记。原预测、总体误差表、上下界表与正式版逐字节一致 |
| 23 时 21–22 分 | 正式冻结后核对另外一路读数，再用两种观测共同求界。逐点检查极值权重、约束和单位 | [冻结回执](results/2026-12-29/run-01/freeze.json) · [评分](results/2026-12-29/run-01/observables.csv) · [审计](results/2026-12-29/run-01/audit.json) |
| 23 时 23–25 分 | 独立分支重建两套 A3 结果和 A4 分层结果。复查全部极值的配对约束、表中计数和作图方向 | A3 两模块 19 项测试通过。A1–A4 合计 90 项通过。全库 872 项通过、58 项跳过，另有 11 项子测试通过 |

<a id="panel"></a>
## 哪些测量可以配成一行

[Fuertes 等，2017，E6344 图 2I](https://pure.rug.nl/ws/portalfiles/portal/46953708/PNAS_2017_Fuertes_E6342_51.pdf#page=4)中，每个标记横轴为双标记蛋白的散射回转半径，纵轴为相同标记样品的平均能量转移效率。原文 E6344–E6345 指出浓度不同，另做浓度影响检查。只在同一点内合用两轴。核磁回放使用[另一套完整条件](nmr/RECORD.md#source)，没有跨实验或跨蛋白合并权重。

[extract.py](extract.py)核对原 PDF 的 SHA-256，读取含封面的第 4 页。用矢量圆点外框中心，横坐标 382.7525、447.0885 pt 对应 1、5 nm，纵坐标 246.4183、175.0773 pt 对应 0、1。深紫和浅紫两种标记分别有 8 和 7 个。保留绘图顺序、颜色组和四位小数，末位仅用于复算。个别圆点在图上重叠，仍按各自的矢量对象计。`D01` 和 `N01` 不代表同一蛋白。

<a id="forward"></a>
## 三种方法怎样预测同一个读数

- **无约束。** 用 32 个等对比度珠子、31 个高斯链内部模态生成坐标，期望回转半径平方设为 9 nm²。每个条件使用相同四个种子 3021–3024，每次 256 帧。帧之间没有物理时间。
- **指导生成。** 用自由端链拉普拉斯矩阵的非平移模态。给每个模态的精度加同一个偏移，使三倍模态方差之和除以 32 等于目标回转半径平方。复用相同随机数，重新生成坐标。期望命中目标，有限样本有误差。
- **最小改权。** 固定每批原帧，最小化相对均匀权重的 KL 散度，要求加权的回转半径平方等于目标平方。KL 散度衡量对原概率的改动。权重与 `exp(λ Rg²)` 成正比，二分括住根后求解 λ。超出支持范围即拒绝，不外推。有效样本量 `1/Σw²` 在 [predictions.csv](results/2026-12-29/run-01/predictions.csv)，逐帧质量见 [weights.csv](results/2026-12-29/run-01/weights.csv)。

每帧依照 [Debye 求和](https://pmc.ncbi.nlm.nih.gov/articles/PMC3425727/)计算归一化散射强度。所有有序珠对包括自身，求 `sin(qr)/(qr)` 的均值，零点取 1。`I_0` 到 `I_1` 的后缀为波数，单位 nm⁻¹。仅实际测得的回转半径进入拟合。用 `q=0.01 nm⁻¹` 的强度验证 `−3 ln I(q)/q²` 与加权回转半径平方相差不足 0.02 nm²。其他波数无实测目标。

荧光按[原文式 2](https://pure.rug.nl/ws/portalfiles/portal/46953708/PNAS_2017_Fuertes_E6342_51.pdf#page=4)逐帧计算 `1/(1+(r/R₀)⁶)`，再取期望。以珠链两端近似染料位置。若先平均端距再代入，在 180 组点位、方法和种子组合中，与逐帧结果平均相差 0.1498。端距分布见 [distances.csv](results/2026-12-29/run-01/distances.csv)，各列是 1 nm 左闭右开区间的概率，最后一列汇集 ≥15 nm 的部分。

[predict.py](predict.py)只接受半径表。按三组种子均值的最大差选定 N01，差为 0.4143。回执锁定脚本、半径、预测和选择。独立进程 [score.py](score.py)先核对回执再读取荧光。每点先等权合并四个种子的帧分布，再算绝对误差。每点权重相同，不将随机种子计作新实验。`stop_case` 表示同一编号下散射误差下降、留出误差上升。

[逐点误差范围](results/2026-12-29/run-01/seed_intervals.csv)对四个种子作配对重采样，穷举 256 个有放回的四元组。每组先平均效率，再取与读数之差的绝对值，报告 2.5% 和 97.5% 分位。D04、D05、N07 三点的指导组误差减基线，范围分别为 [0.0335, 0.0928]、[0.0211, 0.0220]、[0.1829, 0.1983]。这是种子选择的敏感性，未包含读图、蛋白间变异或模型假设的误差。[独立计算程序](resample.py)

<a id="limits"></a>
## 端距事件的上界和下界怎样核验

事件定义为端距 ≤2 nm。分别在 1,024 个原帧、加上同一点 1,024 个指导帧的扩展库内求解。权重非负、和为 1，依次最小化、最大化事件帧总质量。先只约束平均 Rg² 落在半径容差两端的平方之间，再把平均荧光效率限制在读数容差内。后者用于诊断可辨识性，不再参与预测检验。

以原文提到的典型 R₀=5 nm 为名义值，设半径 ±0.05 nm、效率 ±0.02 的诊断容差。这是分析假设，实验标准误未知。[敏感性分析](results/2026-12-29/run-01/bounds.csv)将容差减半、加倍时，扩展库允许事件从零至过半的点数分别为 7 和 9。只换 R₀ 为 4.5、5.5、6.0 nm 时分别为 9、7、7。同期指导组留出误差范围为 0.1026–0.1310，不能按留出结果挑选标尺。

线性规划采用 SciPy HiGHS。共 210 种设置，均可行。每次核对约束残差与原始、对偶目标差，阈值 10⁻⁷。[witnesses.csv](results/2026-12-29/run-01/witnesses.csv)用从零开始的帧号和非零权重记录 420 个极值。按种子升序拼接原帧，再拼接指导帧。`lower`、`upper` 是有限帧库内的可行端点，`spans_majority` 要求下限 ≤1% 且上限 >50%。无解时保持空值。没有为状态赋予物理等待时间。

<a id="verify"></a>
## 怎样从归档复现

从仓库根运行。使用 Python 3.11.5、NumPy 2.4.6 和 SciPy 1.17.1。公开数据与代码提交 `9069e79`。首条判分命令检查原件并在临时目录中重建。第二条比较图表。核磁验证成功时打印 `stop`，含义是停止采用该共同响应假设。

```sh
d=molecular_dynamics/database/frontier/a3/v1
m=molecular_dynamics.database.frontier.a3.v1
r="$d/results/2026-12-29/run-01"
.venv/bin/python -m "$m.score" "$r" --verify
.venv/bin/python -m "$m.figure" --check
.venv/bin/python -m "$m.resample" --check
.venv/bin/python -m "$m.nmr.diagnostics" verify "$d/nmr/results/2026-12-29/run-01"
.venv/bin/python -m pytest tests/test_dynamic_a3.py tests/test_dynamic_nmr_a3.py
```

自行重放时生成新目录。核对原图需要 PyMuPDF，额外运行 `.venv/bin/python -m "$m.extract" "$pdf"`，其中 `pdf` 指向下面列出的作者版 PDF。原文无需随仓库分发。

```sh
out="$(mktemp -d)/release"
receipt=$(.venv/bin/python -m "$m.predict" "$out")
.venv/bin/python -m "$m.score" "$out" --receipt "$receipt"
```

[生成与冻结](results/2026-12-29/run-01/predict_cost.json)耗时 4.104 秒墙钟、1.152 秒进程 CPU 时间。[独立评分与求界](results/2026-12-29/run-01/score_cost.json)分别为 14.184 和 4.716 秒。不含文献检索、图表读取、依赖导入、预跑、核磁或后续测试，未调用 GPU。费用单价未知。换求解器版本时应先核对输入和目标值，退化极值可能有多组解。

<a id="acceptance"></a>
## 剔除一个测量项能让四峰结果相容吗

**不能。** 2026 年 12 月 29 日，评测端在 `7583e70` 的冻结结果上另做复核，代码与结果见 `d42dcfe`。沿用原二维核磁误差带，四峰同时成立至少需要把一维峰的读图容差放宽到 ±16.24 像素。依次去掉一条峰，最有利的情况是去掉 Ile93_HD2，仍需 ±10.39 像素。依次去掉一个温度，去掉 283 K 时最小，仍需 ±5.51 像素。[9 次剔除](results/2026-12-29/acceptance-01/nmr_lp.csv)都超过原定 ±2 像素。这里只检验相容性，不能据此认定哪一条峰有误。

[独立线性规划](validation/nmr_lp.py)以各温度的折叠比例 p 和每条峰的响应系数倒数 q 为变量。读图值为 Y、容差为 w 时，同时要求 (Y−w)q ≤ p ≤ (Y+w)q。对 w 二分 28 次，核对原表的 75 项可行性和放宽条件下的 30 个区间端点，全部吻合。[运行记录](results/2026-12-29/acceptance-01/nmr_lp.json)含脚本与输入校验值，耗时 0.405 秒。剔除发生在判分之后，不用它重选温度或修改预测。

[隔离测试](../../../../../tests/test_dynamic_acceptance.py)在临时目录移除留出荧光效率和一维峰表，仍复现原预测、权重、距离分布和预选的 N01、288 K。[逐次计时](results/2026-12-29/acceptance-01/costs.csv)另按 15 点、4 个种子、每次 256 帧重跑，三法不共享生成缓存。180 次各核对 30 个数值，绝对偏差均不超过 10⁻⁸。无约束、指导生成、最小改权各 60 次，计算用时合计分别为 0.589、0.594、0.598 秒，含生成和前向计算，不含判分、求界、导入或文件读写。[计时程序](validation/timing.py)保留每次的墙钟与进程 CPU 纳秒数。

从仓库根运行下列命令。最后一条另写新计时表，只比较数值，不要求两次耗时相等。

```sh
d=molecular_dynamics/database/frontier/a3/v1
m=molecular_dynamics.database.frontier.a3.v1
r="$d/results/2026-12-29/acceptance-01"
.venv/bin/python "$d/validation/nmr_lp.py" "$r" --verify
.venv/bin/python -m "$m.validation.timing" "$r/costs.csv" --verify
.venv/bin/python -m pytest tests/test_dynamic_acceptance.py
.venv/bin/python -m "$m.validation.timing" "$(mktemp -d)/costs.csv"
```

<a id="refs"></a>
## 原件和引用

- Fuertes 等，PNAS 2017，DOI `10.1073/pnas.1704692114`。[PNAS_2017_Fuertes_E6342_51.pdf](https://pure.rug.nl/ws/portalfiles/portal/46953708/PNAS_2017_Fuertes_E6342_51.pdf#page=4)，E6344 图 2I、公式 1–2 与 E6345 的浓度核查说明。[文献记录](https://pubmed.ncbi.nlm.nih.gov/28716919/) · [guinier.csv](inputs/guinier.csv) · [efficiency.csv](inputs/efficiency.csv)
- [Debye 求和依据](https://pmc.ncbi.nlm.nih.gov/articles/PMC3425727/) · [forward.py](forward.py) · [图表源程序](figure.py) · [逐条件分析](results/2026-12-29/run-01/summary.csv) · [复核用例](../../../../../tests/test_dynamic_a3.py)
- [Yfh1 原表、补图、许可与读图记录](nmr/RECORD.md#refs) · [A4 分层复核](../../a4/v1/RECORD.md)
