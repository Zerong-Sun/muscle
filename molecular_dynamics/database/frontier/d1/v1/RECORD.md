# D1 研究与复算记录｜五域训练、短时预测和物理复核

2026-12-29，北京时间。目标是测量相同模型和训练预算下增加数据的收益。本轮发现局部波动更接近参考，但近邻新接触误差上升，四项验收未通过。下表按证据区分主实验、独立对照与事后检查。原件留在各运行目录，新运行写入空目录。

[过程](#log) · [成本](#cost) · [失败](#failures) · [复算](#run) · [版本与来源](#source) · [一页结论](../README.md)

<a id="log"></a>
## 实验是怎样推进的

| 时间 | 操作与依据 | 保留的记录 |
|---|---|---|
| 22:04–22:10 | 核对总计划、可用标签和训练费用。初拟逐域留出，经 CATH 核验发现两域同源，改为共同留出。Villin 另保留在原工程测试 | [分组证据](classification.md) · [分类表](classification.csv) |
| 22:08–22:14 | 并行核验 ESM-2 特征、运行三态合成对照及短滞后预测。各自用独立目录，不向主模型提供目标值 | [静态特征](plm/README.md) · [S01 合成数据](synthetic/README.md) · [L01 连续片段](lag/README.md) |
| 22:10–22:16 | 写下主实验分组、费用和停止标准。在临时目录检查 A2 许可、输入范围、旋转等变性、全部输出有限和重采样权重守恒 | [protocol.md](protocol.md) · [split.json](runs/2026-12-29-D1-001/split.json) · [lineage.csv](runs/2026-12-29-D1-001/lineage.csv) |
| 22:16:05–22:16:08 | D1-001 运行 216 项任务，其中 192 次拟合，其余为复制和最近邻。每折对一个或两个目标解码，共 264 份集合、8,448 帧，按哈希冻结 | [任务与费用](runs/2026-12-29-D1-001/jobs.csv) · [训练损失](runs/2026-12-29-D1-001/loss.csv) · [预测](runs/2026-12-29-D1-001/predictions.npz) |
| 22:16:20 | 单独读取冻结的预测再评分。每种子保留两条参考各自的分数，未按得分选模型 | [评分凭据](runs/2026-12-29-D1-001/receipt.json) · [逐次评分](runs/2026-12-29-D1-001/results/scores.csv) |
| 22:16–22:20 | 复核原子重建及短 MD。另对 B3 晶体题做一次事后几何回放，只从公开起点解码，预测落盘后才读取目标坐标 | [全原子结果与异常](rebuild/README.md) · [D1-B01 终态回放](endpoints/README.md) |
| 22:19 起 | 独立核算费用、共享种子、温度响应。复算时从各折训练输入移除留出域所有动态标签和候选，再逐模型、逐预测比对 | [追加检查](runs/2026-12-29-D1-001/review/manifest.json) · [隔离与评分测试](../../../../../tests/test_d1.py) |

<a id="cost"></a>
## 怎样核算实际用时与等费收益

**主实验重新使用已付出的本机历史模拟时间。** [30 条原始费用](runs/2026-12-29-D1-001/acquisition.csv)按母体系和来源运行号去重。若五域都采购一次，准备 30.549 秒，首批 plain 23.376 秒，第二批 plain_b 21.835 秒或 fixed_b 26.808 秒。含准备的 G1、G2 分别为 75.760、80.733 秒。十条参考另用 326.782 秒。两组连同参考全部去重合计 429.351 秒。详见[逐域与整批账单](runs/2026-12-29-D1-001/review/batch.csv)。这些是进程墙钟秒，含设备等待，不能当作 GPU 活跃秒或货币费用。

**学习曲线按每折实际需要的训练域计算。** 不含共同准备、推理和参考，G1 每折平均 33.909 秒，G2 为 37.638 秒。等费时第一批固定，假设某域两种第二批的实测耗时为 a 和 b，各自以 min(a,b)/a、min(a,b)/b 的概率取整批。每折把所有概率断点排序，对每段对应的训练清单独立训练或复用完全相同的结果，按区间长度平均得分。三组的期望都为每折平均 33.634 秒。G5-raw 复用 G2 的费用，不能推断单独生产原始候选有多便宜。该方案依赖已知历史时间，只匹配期望，单次会超出。详见[每折费用范围](runs/2026-12-29-D1-001/review/budgets.csv)。

相对 G0，常规 G1 和混合 G2 每投入一秒历史数据生成时间，平均 RMSF 误差分别减少 0.001307、0.001262 nm，近邻新接触误差分别增加 0.0043、0.0114 个百分点。这是从起点算起的平均收益，不外推下一秒收益。两方案未达到相同质量，不报加速倍数和盈亏平衡点。[学习曲线原表](runs/2026-12-29-D1-001/results/learning_curve.csv) · [各温度的单位成本收益](runs/2026-12-29-D1-001/review/temperatures.csv)

| 新计算 | 墙钟秒 | CPU 核秒 | 计时范围与记录 |
|---|---:|---:|---|
| 特征下载、提取与核对 | 79.06 + 3.54 + 2.73 | 0.72 + 3.47 + 3.97 | [五域一次性开销](plm/README.md#cost)，不向每折重复计费 |
| 主实验训练与冻结 | 2.931 | 2.896 | [freeze.json](runs/2026-12-29-D1-001/freeze.json)，含输入准备 0.787 秒、所有对照和写盘 |
| 主评分 | 1.941 | 1.938 | [receipt.json](runs/2026-12-29-D1-001/receipt.json)，含核验与重采样，写凭据前共 5,395,778 字节 |
| 追加账目与敏感性 | 0.108 | 0.093 | [review/manifest.json](runs/2026-12-29-D1-001/review/manifest.json) |
| 短响应和合成实验 | 0.249 + 0.214 | 0.243 + 0.207 | [L01](lag/runs/2026-12-29-D1-L01/costs.csv) · [S01](synthetic/runs/2026-12-29-D1-S01/costs.csv) |
| 全原子与 0.1 ps 短 MD | 195.643 | 833.601 | [5 个 CPU 进程并发](rebuild/2026-12-29-D1-001/manifest.json)，计入失败。开发测试另耗 66.73 秒 |
| B3 题几何回放 | 0.519 + 1.925 | 0.512 + 1.860 | [预测](endpoints/2026-12-29-D1-B01/freeze.json) · [核验与评分](endpoints/2026-12-29-D1-B01/receipt.json) |

本次未启动 GPU。机器同时运行其他项目任务，以上为分项观测，存在并行时段，不能合计为独占总时长。临时调试、人工研究和本次之前的外部原料下载未完整计时，费率未知。

<a id="failures"></a>
## 哪些结果决定停止扩库

- 预设的 G1 对 G0、G2 对 G1 和等费 G2 对 G1 均未通过。新接触误差在五域的 G2 均高于 G1，1gcyA02 上升最多，约 0.589 个百分点。G2 的最差域 1e8rA00 仍有 0.03410 nm 的 RMSF 误差。[逐域区间](runs/2026-12-29-D1-001/results/domains.csv)
- 全原子阶段保留了 5 次无效坐标错误和 2 次严重形变。原运行记录缺帧后返回非零，复核程序按实际缺失位置检查，未补样。三道晶体变化题均未命中，近同态对照未出现越界。两套测试都不足以建立新稳态。
- 等费和[共享种子重采样](runs/2026-12-29-D1-001/review/shared_seeds.csv)未扭转判定。下一轮固定既有数据和模型参数，只改变相邻位点采样噪声的相关性，检查误报和重建失败。新家族独立测试前，仍保留暂停扩库的决定。

<a id="run"></a>
## 怎样验证原件和复算新版本

在仓库根目录使用 Python 3.11.5、NumPy 2.4.6 和 pytest。第一段核验所有冻结结果，复算各评分，测试会重新训练主模型并与原件比较。无需网络、OpenMM 或语言模型权重。上游文件改变时先核对清单，不要重写旧摘要。

```sh
V=molecular_dynamics/database/frontier/d1/v1
shasum -a 256 -c "$V/SHA256SUMS"
sh "$V/verify.sh"
```

2026-12-29 已在空目录完整重跑。训练面板、参数、预测、训练损失、七张主评分表、四张追加核验表及曲线均与原件逐字节一致。D1 的 23 项测试与相邻 A1、A2 的 17 项测试共 40 项全部通过。

第二段在新目录重跑主实验。使用相同环境时可逐字节对照表格。计时、路径和日期不参与对照。全原子重跑依赖 OpenMM 8.3.1，详见[重建命令](rebuild/README.md#run)。

```sh
V=molecular_dynamics/database/frontier/d1/v1
M=molecular_dynamics.database.frontier.d1.v1
ID=2026-12-29-D1-001
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
OUT="$(mktemp -d)/$ID"
.venv/bin/python -B -m "$M.experiment" fit "$OUT"
.venv/bin/python -B -m "$M.experiment" score "$OUT"
.venv/bin/python -B -m "$M.experiment" verify "$OUT"
.venv/bin/python -B -m "$M.review" "$OUT" "$OUT/review"
diff -r "$V/runs/$ID/results" "$OUT/results"
.venv/bin/python -B -m "$M.figure" "$OUT/learning_curve.svg"
cmp "$V/learning_curve.svg" "$OUT/learning_curve.svg"
```

<a id="source"></a>
## 版本和原始资料在哪里

- [主实验入口 experiment.py](experiment.py) · [复核脚本 verify.sh](verify.sh) · [首轮文件校验清单](SHA256SUMS) · [图表 figure.py](figure.py) · [模型卡与全部方法](model_card.md) · [主实验输入和版本](runs/2026-12-29-D1-001/freeze.json)。运行时 Git 基线为 `36ae852`。部分输入和脚本当时尚未提交，实际版本以逐文件 SHA-256 为准。
- [内坐标实验来源与许可](../../internal/METHODS.md#data) · [原始坐标](../../internal/results/conformations.npz) · [模拟费用](../../internal/results/costs.csv) · [准备与参考费用](../../internal/results/controls.csv) · [mdCATH 接触观测](../../sampling/observations.npz) · [原始文件摘要](../../sampling/source.csv)。mdCATH 由 Mirarchi、Giorgino 与 De Fabritiis 发布，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 使用，五域数据经单位换算、Cα 提取与本项目模拟后用于回放。
- [总计划 D1](../../../../../prd/dynamic_protein_generation.md#d1) · [分工表](../../../../../prd/dynamic_protein_tracks.csv) · [本次索引变更留档](runs/2026-12-29-D1-001/index_changes.patch)。共享索引只更新本方向，历史训练结果保留在版本目录内。
