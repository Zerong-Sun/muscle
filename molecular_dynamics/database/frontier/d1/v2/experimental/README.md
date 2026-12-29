# G3 实验回放｜加入核磁观测后，占比误差下降，但改善不稳定

2026-12-29，2026-12-29-D1-X01。酵母蛋白 Yfh1 在五个温度各留出一次。加入另一次采集的一维核磁峰后，**折叠态表观占比的平均绝对误差从 5.16 降至 4.36 个百分点，五个温度中只有三个改善**。留出的另一条峰也只在三个温度改善。两项差值的区间都跨零。当前证据不足以把该估计用作真实平衡权重。

[实测结果](#results) · [证据与模型](#fit) · [复算与来源](#replay)

<a id="results"></a>
## 温度变化能预测多准

| 越小越好的指标 | 仅二维核磁 | 加一维约束 | 温度错配对照 | 加约束减原模型，95% 重采样范围 |
|---|---:|---:|---:|---:|
| 折叠态占比误差，百分点 | 5.16 | 4.36 | 5.97 | −0.79 [−2.52, +1.02] |
| 占比变化误差，百分点 | 5.16 | 4.38 | 6.13 | −0.78 [−2.49, +0.92] |
| 留出峰相对面积误差，无量纲 | 0.1511 | 0.1473 | 0.1669 | −0.0038 [−0.0312, +0.0279] |

[汇总与区间](runs/2026-12-29-D1-X01/summary.csv)按未舍入值计算差。先在每个温度平均八个配对种子的误差，再对五个温度等权平均。对五个配对均差有放回枚举 3,125 次，取 2.5% 和 97.5% 分位数。各折训练样本重叠且来自同一蛋白，范围只反映温度选择敏感性，不能推断新蛋白的置信区间。

加约束后，288 K 和 293 K 占比误差增加，303 K 误差仍有 11.15 个百分点。留出峰在 288 K 和 298 K 变差。按原表的 ± 数值换算上下界，落入范围的预测由 32/40 降至 29/40。作者给出的误差并非本模型的预测区间，40 次预测也只对应五组实测。[逐温度与种子评分](runs/2026-12-29-D1-X01/scores.csv) · [实测量、变换值及界限](runs/2026-12-29-D1-X01/targets.csv)

<a id="fit"></a>
## 哪些证据能够合用

[Roumestand 等，2025，方法与表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12042054/)在同一样品、相同压力与温度下先采一维氢谱，另采二维氢氮相关谱（HSQC）。样品为约 0.5 mM 的 ¹⁵N 标记 Yfh1，20 mM HEPES，pH 7.0，2 mM DTT，5% D₂O，无额外加盐。取 1 bar 下的 283、288、293、298 和 303 K。278 K 二维数据未给可靠估计，313 K 无对应核磁数据。

- 二维输入为[表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12042054/#tbl1)根据峰强度拟合的平均表观展开自由能 ΔG，单位 kcal/mol。按两态假设计算折叠比例 p = 1 / (1 + exp(−ΔG / RT))，R = 8.31446261815324 / 4184 kcal/(mol·K)。两态总变差等于折叠比例绝对差。先平均自由能再换算通常不等于逐位换算后平均。与[图 6 正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12042054/#fig6)的 283、288、303 K 三点 0.72、0.75、0.53 相比，差均小于 1 个百分点。两者来自同批二维谱，只作核对。[原表摘录](sources/thermal.csv)
- [补图 S1 上图，PDF 第 3 页](https://doi.org/10.1021/jacsau.5c00185.s001)中 Ile79 HD1 峰在训练温度约束模型，Ile93 HD2 峰整列只评分。一维与二维分别采集，共享样品和仪器。两条一维峰来自同一张谱，只能算留出读数，缺少同协议独立制备复验。
- [Puglisi 等，2022，图 2 与表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9072581/)的独立荧光实验浓度约 9 μM，探针、浓度和添加剂记录不一致。用 2025 年表 1 已换算的荧光列检查协议错配，五温差 7.01–24.32 个百分点。完全排除于训练和同条件验证。[另一篇二维核磁研究](https://www.nature.com/articles/s42004-021-00566-3)用圆二色光谱给出的室温近七成折叠比例校准峰体积，无法再把该圆二色读数当作独立验证。

每折只取另外四个温度。用温度的一次、二次项和截距拟合逻辑回归，交叉熵监督二维表观比例。假定折叠相关峰面积与该比例成正比。加约束组增加一半归一化峰面积的均方误差，预测与观测分别除以各自四个训练温度的均值。错配组把训练温度从低到高排好后，将一维信号向后循环移动一位。三组各用相同三个参数、四个温度、八个初始种子和 128 次全批更新。

先冻结系数和预测，再独立评分。占比变化指留出温度减其余四温均值。留出峰相对面积指该温度读数除以另外四温的同峰读数均值。这条峰从未送入训练，只在评分器内归一化。图上两个像素的读数偏差就可能使该比值变动约 0.03–0.05，大于平均误差降幅。该敏感性检查只扰动评分端。[图中标记坐标](sources/area.csv) · [模型](model.py) · [评分](replay.py)

<a id="replay"></a>
## 如何复算与调用

从仓库根目录执行。第一条复算读取封存预测，第二条重训到新目录，已有目录会被拒绝。前三条离线运行。末条为可选的联网核验，需 curl、PyMuPDF、Pillow 和 NumPy。它在内存核对原始 XML 和补图 PDF 的 SHA-256、五行表值及十个点位。

```sh
m=molecular_dynamics.database.frontier.d1.v2.experimental
d=molecular_dynamics/database/frontier/d1/v2/experimental
.venv/bin/python -B -m "$m.replay" verify "$d/runs/2026-12-29-D1-X01"
.venv/bin/python -B -m "$m.replay" run "$(mktemp -d)/X01"
.venv/bin/python -B -m pytest -q tests/test_d1_experimental.py
/usr/bin/python3 -B "$d/sources/check.py"
```

```python
from molecular_dynamics.database.frontier.d1.v2.experimental import model

model.predict(293, model.PROTOCOL)   # 留出该温度的二维模型估计约 0.6972
model.predict(310, model.PROTOCOL)   # 范围外拒答
```

接口只接受原协议和原有五个温度，载入[独立保存的二维模型](runs/2026-12-29-D1-X01/weights.csv)，只返回表观概率，平衡和时间许可保持关闭。各组回放同一份数据，只改变监督信号。原始实验工时与费用未知，不能声称实验等费。封存与评分共计墙钟 0.208 秒、CPU 0.206 核秒，未计原始数据获取、解释器启动和末次写表。[逐次训练与推理](runs/2026-12-29-D1-X01/fits.csv)已包含在[分段耗时](runs/2026-12-29-D1-X01/costs.csv)中。

- 来源为 Roumestand、Dudas、Puglisi、Calió、Barthe、Temussi 和 Pastore 的 [2025 年主文](https://doi.org/10.1021/jacsau.5c00185)，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 摘录表 1。补图另按 [ACS Figshare 许可记录](https://api.figshare.com/v2/articles/28633690)列为 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/)，相关读图与联合回放仅供非商业研究。未转载图版或原 PDF。
- [check.py 原始数据核验](sources/check.py)读取 [PMC 主文 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12042054.1/PMC12042054.1.xml) 和 [S1 原件](https://pmc-oa-opendata.s3.amazonaws.com/PMC12042054.1/au5c00185_si_001.pdf)。上图标记中心取横向五像素色差分组中点，原图 y 坐标 263 对应零，55 对应六单位。图上面积未给绝对单位，仅比较比值。
- [manifest.json 版本与摘要](runs/2026-12-29-D1-X01/manifest.json) · [predictions.csv 冻结预测](runs/2026-12-29-D1-X01/predictions.csv) · [test_d1_experimental.py 防泄漏与复算](../../../../../../tests/test_d1_experimental.py) · [总计划 D1](../../../../../../prd/dynamic_protein_generation.md#d1)
