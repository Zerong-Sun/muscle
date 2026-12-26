# 5 种工业酶的 ProteinMPNN 对照试验未显示耐碱矩阵带来稳定提升

2026 年 12 月 26 日。两组使用相同的骨架、可变位点和随机数。限制在有实测记录的组合时，160 对中 5 对不同，2 对变好、3 对变差。按历史残活回查，原版平均 **64.22%**，加矩阵 **64.09%**。对全部已测组合按采样概率加权后，差值为 **−0.41 个百分点**。建议保留原版作为默认方案。此次只做单轮局部重设计，没有对新序列做实验。[汇总数据](aggregate.csv)

**2026 年 12 月 26 日修订。** 旧版 GlcDH 在逐篇留出时按序列保留最后一条记录，混用了不同 pH。现改为各工况内与野生型相减后再合并。默认采样温度下五种蛋白的留出差值由 −0.47 修正为 +0.10 个百分点。实际采样及冻结模型比较不受影响。[旧版归档](history/v1-before-matched-ph.zip) · [动态矩阵三组复测](../alkali_dynamic/README.md)

[实测对照](#panel) · [序列变化](#seq) · [稳定性](#robust) · [方法与复核](#method) · [来源](#refs)

<a id="panel"></a>
## 实测组合中，提升集中在哪些蛋白

下表只允许选择文献测过的组合，含野生型。每种蛋白每组各抽 32 次。前两列残活是按采样次数回查的均值，后两列差值按全部组合的选择概率计算，单位为百分点。正数表示矩阵组更好。[逐蛋白采样](outcomes.csv) · [组合概率](probabilities.csv) · [逐篇留出](expectations.csv)

| 蛋白 | 原版残活 | 矩阵残活 | 不同序列对数 | 按概率加权的差值 | 留出目标研究后的差值 |
|---|---:|---:|---:|---:|---:|
| BPN′ | 55.17% | 55.17% | 0/32 | 0.00 | 0.00 |
| GlcDH | 53.39% | 53.67% | 2/32 | +0.07 | +3.20 |
| XynR | 71.44% | 72.53% | 1/32 | +1.15 | +0.55 |
| BacPelA | 75.60% | 75.60% | 0/32 | 0.00 | 0.00 |
| BSP165，探索性 | 65.50% | 63.50% | 2/32 | −3.27 | −3.27 |
| 五种等权 | 64.22% | 64.09% | 5/160 | −0.41 | +0.10 |

**两组在每个蛋白上都抽到了相同的一组独特序列，变化在出现次数。** 每组共抽到 9 种不同的蛋白序列。按每种蛋白选出实测均值最高的已抽中序列，两组也打平。重复抽样不能当作独立实验。

<a id="seq"></a>
## 哪些选择改变了残活

- **XynR** 有 1 次从 T315S 改为野生型。pH 11、37°C、24 小时的残活分别为 43% 和 78%。改善来自少选了一次有害替换，没有产生超过野生型的新变体。[图 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10987496/)
- **GlcDH** 有 1 次从野生型换成 E170K，四个 pH 条件的平均残活由 5.0% 升至 53.0%。另 1 次从 E170K/Q252L 换成 E170K，由 92.13% 降至 53.0%。两次的得失接近抵消。[图 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC1151818/)
- **BSP165** 有 2 次从 Q91R 换成 Q91R/E226G，六个 pH 条件的平均读数从 79.5% 降至 47.5%。在 pH 10.5，野生型、Q91R、E226G、双突变的图读值约为 87%、88%、90%、3%。单独看两个替换容易漏掉组合的损失。[图 4C](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0014608) · [图读数据](../../2026-12-25/alkali_external/fig4c.csv)
- **BPN′ 和 BacPelA** 两组分别始终抽到 M50F 和 R150G/A238C。原版在各自组合上已接近 100% 的采样概率，矩阵没有改变实际选择。[配对明细](transitions.csv)

### 允许每个位点选任意常规氨基酸时

同样固定其余位点，开放 20 种氨基酸后，160 对中 6 对改变。能同时查到实测值的有 95 对，其中 92 对相同，XynR 有 1 对改善，BSP165 有 2 对下降。其余 65 对没有对应的实测结果，包括 GlcDH 的 3 对变化，因此无法估计开放设计的整体收益。两个模型在各蛋白抽到的独特序列集合仍相同。[每次采样](draws.csv) · [完整序列与次数](sequences.fasta)

序列文件按蛋白、范围、模型和位点编码去重。panel 代表限定组合，open 代表开放选择，standard 和 matrix 分别代表原版和矩阵。位点编码按归档序列从左至右排列，例如 GlcDH 的 KQ 指 170 位为 K、252 位为 Q。XynR 归档序列 316 位对应文献 315 位，BSP165 归档序列 80、215 位对应文献 91、226 位。未解析的末端和缺口沿用参考序列。

<a id="robust"></a>
## 结论对样本和采样温度有多敏感

BSP165 的归一化基准和受测末端仍待核实，故同时报告排除它的结果。采样温度 0.1 下，剔除后四种蛋白的加权差值为 **+0.31** 个百分点，按研究留出后为 **+0.94** 个百分点。后一项仅考虑已有读图区间就可落在 +0.67 到 +1.20 之间。现有证据既不足以说明普遍改善，也不足以说明普遍变差。[分组汇总](aggregate.csv) · [归一化与温度限制](../../2026-12-25/alkali_external/README.md)

| ProteinMPNN 采样温度 | 现有矩阵，5 种 | 留出目标研究，5 种 | 留出目标研究，去掉 BSP165 |
|---:|---:|---:|---:|
| 0.1 | −0.41 | +0.10 | +0.94 |
| 0.2 | −0.18 | +0.61 | +1.69 |
| 0.3 | +0.09 | +0.85 | +2.01 |

表中为选择概率加权后的残活差，单位为百分点。0.2、0.3 仅复算概率。采样温度与实验暴露温度是两个独立变量。BacPelA 和 BSP165 分别在 60°C 和 50°C 测量，超过基础回归训练的 25–40°C 范围。[逐工况结果](conditions.csv)

<a id="method"></a>
## 对照怎么做，如何复核

1. 选取骨架和目标位点能对齐、各工况下有完整组合的 5 种蛋白。共 9 个可变位点、24 种已测序列、15 个工况、62 条残活记录。BPN′ 排除涉及其他位点的多突变体。仅使用 A 链，所有已解析残基与归档参考序列一致，所有目标位点均有完整骨架坐标。[实测值和区间](measurements.csv)
2. 调用官方 ProteinMPNN 的 v_48_020，采样温度 0.1，无额外坐标噪声。两组用同样的位点限制和随机种子 20261226 至 20261229，每批 8 条。现有矩阵以野生型为起点，按暴露温度加权线性 M2 和 ESM-2 150M 的方向，强度 0.5，按采样温度缩放后传入 bias_by_res。本轮内不更新矩阵。初跑强度 1.0 与复算设置不同，已按 0.5 全部重跑，表中仅用重跑结果。[矩阵实现](../../../datasets/alkaliprotein/mpnn_bias/export_bias.py)
3. 每种蛋白内部各实验工况等权，蛋白之间等权。区间读数取中点。lower_pp 和 upper_pp 按同一变体两组共用同一个实测值计算可达边界，仅反映标签区间，不代表统计置信区间。缺测留空。不同研究的实验条件不同，主要比较同一蛋白两组之差。
4. 针对实际使用的 32 个解码顺序，逐一计算完整已测组合的条件概率乘积并求均值。与官方采样沿途返回的条件概率逐项比对，最大绝对误差小于 0.000003。这一步减少了随机抽取氨基酸的波动，仍以这 32 个顺序为限。
5. 逐篇留出时，基础回归去掉目标研究，用先前相应外层留出折的温度权重重新计算偏置。BacPelA 和 BSP165 原本就未进入基础回归。此前已用这批研究比较过加权方案，预训练数据重叠也未排除，因此属于回顾性检验。[权重与划分](../../2026-12-25/alkali_weighting/folds.csv)

在仓库根目录使用 Python 3.10 以上和 NumPy 即可从[归档记录](traces.json.gz)重建表格及 FASTA。

```bash
D=evaluations/2026-12-26/alkali_sampling
python "$D/summarize.py" --replay
```

完整模型复跑需要本项目的评估环境、特征缓存、ESM 权重、outputs/ProteinMPNN 和 outputs/alkali-sampling/pdb 下的五个 PDB 文件。依次运行 [prepare.py](prepare.py)、[paired_sample.py](paired_sample.py)、[expectation.py](expectation.py)、[summarize.py](summarize.py)，最后一步不带 --replay。

<a id="refs"></a>
## 原始记录与代码

| 蛋白 | 实测来源 | 结构文件 | 已测序列数 |
|---|---|---|---:|
| BPN′ | [US5700676 图 33，第 40 页](https://patentimages.storage.googleapis.com/88/4e/a0/66e686520b0183/US5700676.pdf#page=40)，按[研究 DOI](https://pubmed.ncbi.nlm.nih.gov/3334089/)分组 | [2ST1.pdb](https://files.rcsb.org/download/2ST1.pdb) | 3 |
| GlcDH | [Baik 等，图 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC1151818/) | [1GCO.pdb](https://files.rcsb.org/download/1GCO.pdb) | 4 |
| XynR | [图 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10987496/) | [7CPK.pdb](https://files.rcsb.org/download/7CPK.pdb) | 5 |
| BacPelA | [图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC9820310/) | [7XKS.pdb](https://files.rcsb.org/download/7XKS.pdb) | 8 |
| BSP165 | [图 4C](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0014608) | [3JUG.pdb](https://files.rcsb.org/download/3JUG.pdb) | 4 |

[官方 protein_mpnn_utils.py](https://github.com/dauparas/ProteinMPNN/blob/8907e6671bfbfc92303b5f79c4b5e6ce47cdef57/protein_mpnn_utils.py) · [序列和工况加载 evaluate.py](../../2026-12-25/alkali_external/evaluate.py) · [结构对应 panels.py](panels.py) · [逐篇复测说明](../../2026-12-25/alkali_weighting/README.md)
