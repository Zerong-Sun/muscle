# A3 研究记录｜用另一组核磁观测复核 Yfh1 的表观状态权重

2026 年 12 月 29 日，北京时间，`run-01`。使用同一研究的两次核磁采集检验相同响应模型。保持二维输入和三组预测不变，再对一维读图误差做复核。[结论](README.md)为暂停跨峰共用同一个折叠比例。

[执行过程](#history) · [样品和读图](#source) · [三组预测](#fit) · [评分与反例](#test) · [区间推导](#bounds) · [字段与复算](#commands) · [原件](#refs)

<a id="history"></a>
## 本次怎样保留分析过程

| 时间 | 操作 | 记录 |
|---|---|---|
| 23:09–23:11 | 从 D1 对照中找到公开来源，按 PMC 版本 1 复读表 1 与图 S1。两个来源原始摘要一致，前次用过的 10 个读数复核通过 | 本次留出整组一维谱，补读另外两条峰。图 S1 下方其他研究的数据因样品不同不合并 |
| 23:12–23:14 | 独立存放两个输入，预测端只读二维表。固定三个方法、归一化和选择温度的规则，用新进程冻结预测，再交独立命令评分 | [预测](results/2026-12-29/run-01/predictions.csv)和[回执原件](results/2026-12-29/run-01/lock.json)。五温中预测分歧最大的为 288 K，极差 0.04377 |
| 23:14–23:15 | 核查平均误差下降与逐温恶化的冲突。先独立评分并解不等式，再补做能实现的扰动组合、误差带宽度和代数下界 | [首轮评分摘要](results/2026-12-29/run-01/audit.json)保留。补充核验不写回模型，另存[停止决定](results/2026-12-29/run-01/decision.json) |
| 23:16–23:17 | 在线复读表格和全部 20 个图标，离线复核冻结结果和反例 | [来源校验](sources/check.py)通过。七项[专项测试](../../../../../../tests/test_dynamic_nmr_a3.py)通过 |

这是已公开材料上的回顾性检验，分析人员能查阅原文。数据隔离针对程序输入，回执用来检查内容一致性。评分端的输出不参与任一预测。

<a id="source"></a>
## 两组测量在什么条件下可比

[Roumestand 等，2025，实验方法及表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12042054/)使用约 0.5 mM 的 ¹⁵N 标记酵母 Yfh1、20 mM HEPES、pH 7.0、2 mM DTT 和 5% D₂O，未额外加盐。研究在各压力点依次采集一维谱和二维谱。以大气压附近的 1 bar 为参照，二维数据经压力系列拟合得到表观展开自由能。278 K 下没有可用的同层估计，313 K 没有配套数据。取交集 283、288、293、298、303 K。

[hsqc.csv](sources/hsqc.csv)按表 1 摘录各温度的二维平均表观展开自由能及 ± 值，单位 kcal/mol。只把 ± 值用作相对权重和误差带宽度，不推定它等于标准误或置信区间。表中的另一种荧光实验没有进入分析。

[peaks.csv](sources/peaks.csv)取[图 S1 第 3 页上图](https://pmc-oa-opendata.s3.amazonaws.com/PMC12042054.1/au5c00185_si_001.pdf)，按图例记录 Ile79 HG13、Leu85 HD1、Ile93 HD2 和 Ile79 HD1。原图 857×1211 像素，左上角起算，零线 y=263。每个温度用标记横坐标 x 左右各两列共五列，按行平均 RGB，取最大色差大于 48 的连续区段中点。283 K 的绿蓝两点相碰，按绿色和蓝色分量的大小区分。程序复读允许 0.5 像素差。以零线减 y 得相对高度，同峰比例中纵轴换算常数相消。主文说明和补图图注不支持把整张图当作同一批样品，仅读取上图。

<a id="fit"></a>
## 怎样生成和调整状态标记

[freeze.py](freeze.py)把表观自由能 g 换算为折叠比例 p=1/(1+exp(−g/RT))，R=8.31446261815324/4184 kcal/(mol·K)。分别转换 g、g−s 和 g+s，其中 s 为原表 ± 值。它描述平均自由能对应的表观比例。逐位自由能先转换再平均，数值通常不同。

- **无目标约束。** 每折去掉当前温度的 g 与 s。用另四个温度的 1、u、u² 拟合 g，u=(T−293)/10，按 1/s² 加权最小二乘。得当前温度预测 m 和工作方差 v=xᵀ(XᵀWX)⁻¹x。这里 x 是待测温度的特征向量，W 为训练权重对角矩阵。四点拟合三项的外推不确定性很大。
- **实验指导。** 在生成前把 m 更新成 m+v(g−m)/(v+s²)。前两组各将预测自由能换算成 p，把 256 个等间隔中点分位数中小于 p 的标为折叠，其余为展开。每组同样的 256 个位置，无随机数和训练轮次。这里只生成二态标记，分位点数不代表独立实验次数。
- **最小改权。** 只改第一组标记的权重，最小化新分布相对旧分布的 KL 散度，即改变原分布带来的相对信息损失。二态时把原折叠比例截到目标闭区间的最近点即为最优，各态内部仍均匀分权。需要一个当前集合没有的状态时直接拒绝。

<a id="test"></a>
## 怎样避免用拟合量证明泛化

[score.py](score.py)检查回执、代码、条件和预测摘要后读取留出读数。预测各峰的相对响应取 p 除以五温均值。观测各峰分别除以自己的五温均值。比较相对曲线，不能从归一化读数求绝对比例。四峰等权、五温等权。冻结前按每个温度三条预测相对响应的极差选择最可区分的温度。该选择无需一维实验数值。

| 温度，K | 基线四峰平均绝对误差 | 指导组四峰平均绝对误差 | 指导组相对变化 |
|---:|---:|---:|---|
| 283 | 0.29817 | 0.25700 | 改善 |
| 288 | 0.01629 | 0.02748 | 恶化 |
| 293 | 0.09379 | 0.11320 | 恶化 |
| 298 | 0.05951 | 0.03127 | 改善 |
| 303 | 0.12858 | 0.14144 | 恶化 |

[observables.csv](results/2026-12-29/run-01/observables.csv)中 `constant` 是主分析。`inverse_T` 只把响应改为 p×293/T，检查对测量模型的敏感性。`primary_contrast` 指主分析所选 288 K。`change_vs_free` 为减去基线的误差，正值表示恶化。[summary.csv](results/2026-12-29/run-01/summary.csv)中的 `guard` 只检查各峰跨温平均，不能代替逐温判断。

[diagnostics.py](diagnostics.py)补充检查目标温度、自拟合差值和单像素扰动。拟合改善而所选温度的独立误差上升时停用。兼容性和像素扰动也分别检查。[sensitivity.csv](results/2026-12-29/run-01/sensitivity.csv)按每个读数可能的归一化上下界给出保守界。若每个点能独立移动 ±1 像素，对每峰五温的 32 种符号组合逐一评分。[corners.csv](results/2026-12-29/run-01/corners.csv)保存使差值最大的实际组合，`max_change_offsets` 按温度升序给出高度的有符号增量。四峰各自的最大值可同时实现。该扰动用于识别脆弱性，没有对图像误差概率建模。

<a id="bounds"></a>
## 怎样给每个温度的比例找上下界

设 pᵢ 在二维误差带 [Lᵢ,Uᵢ]，第 j 峰的一维读数为 yᵢⱼ，测量模型为 sⱼpᵢ，sⱼ 是该峰未知的正常数。允许每个读数有 r 像素误差，且 r 小于所有读数。消去 sⱼ 后，任意两温 i、k 必须同时满足

`pᵢ ≥ maxⱼ[(yᵢⱼ−r)/(yₖⱼ+r)] pₖ`。

各峰的尺度只要存在公共可行区间，该条件也充分。将上式系数沿路径相乘、按路径取最大，记为 Mᵢₖ，主对角线至少为 1。若闭环乘积大于 1，则任何正解都不可能。否则紧下界为 maxₖ MᵢₖLₖ，紧上界为 minₖ Uₖ/Mₖᵢ。逐点检查上下界次序，并将两个极值向量代回，确认每个峰的尺度上下界有交集。展开比例取 1−p 并交换上下界。

[compatible.csv](results/2026-12-29/run-01/compatible.csv)中不可行的比例留空。[witness.csv](results/2026-12-29/run-01/witness.csv)列出由单对温度推出的必要容差和全部约束联合需要的容差，后者用 48 次二分求得。`spread_factor` 为二维 ± 带的倍数，`free_in_band` 为落在该带内的基线预测数。[intervals.csv](results/2026-12-29/run-01/intervals.csv)中的 `relaxed_px` 向上取整到首个可行像素数，仅用于展示若放宽要求会得到什么。所有联合区间均为评分后的解释性分析。

<a id="commands"></a>
## 如何复算并核对开销

在仓库根目录执行。离线流程使用 Python 3.11.5 和 NumPy 2.4.6。第一条命令核验归档，后面三条分进程重建到新目录。已有预测目录会被拒绝。

```sh
m=molecular_dynamics.database.frontier.a3.v1.nmr
d=molecular_dynamics/database/frontier/a3/v1/nmr
r="$d/results/2026-12-29/run-01"
.venv/bin/python -B -m "$m.diagnostics" verify "$r"
out="$(mktemp -d)/rebuild"
receipt=$(.venv/bin/python -B -m "$m.freeze" "$out")
.venv/bin/python -B -m "$m.score" score "$out" "$receipt"
.venv/bin/python -B -m "$m.diagnostics" run "$out"
.venv/bin/python -B -m pytest tests/test_dynamic_nmr_a3.py
```

[lock.json](results/2026-12-29/run-01/lock.json)、[audit.json](results/2026-12-29/run-01/audit.json)与[decision.json](results/2026-12-29/run-01/decision.json)依次记录冻结、评分、补充检验用时，分别为 1.23、7.64、25.42 毫秒墙钟。三段合计约 34.29 毫秒墙钟和 32.64 毫秒进程 CPU 时间，含补充检验中的一次评分复核，未计解释器启动、最后写摘要、来源下载、读图或真实实验。费用未知。本机在线核对原件另用 `/usr/bin/python3 -B "$d/sources/check.py"`，需 curl、PyMuPDF、Pillow 和 NumPy。

<a id="refs"></a>
## 哪些资料支持复核

- Christian Roumestand、Erika Dudas、Rita Puglisi、Antonino Calió、Philippe Barthe、Piero Andrea Temussi 和 Annalisa Pastore，2025，DOI `10.1021/jacsau.5c00185`，[Understanding the Relationship between Pressure and Temperature Unfolding of Proteins](https://pmc.ncbi.nlm.nih.gov/articles/PMC12042054/)，[PMC12042054.1.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12042054.1/PMC12042054.1.xml)，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)摘录表 1 的五行。
- 同文补充资料，DOI `10.1021/jacsau.5c00185.s001`，[au5c00185_si_001.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC12042054.1/au5c00185_si_001.pdf)第 3 页上图，转换为读图坐标，按 [Figshare 权限记录](https://api.figshare.com/v2/articles/28633690)所列 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/)仅作非商业研究。两份原件的 SHA-256 指纹见 [check.py](sources/check.py)。
