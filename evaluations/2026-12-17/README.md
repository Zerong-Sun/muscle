# 用物化规则能否减少所需的训练样本？

[数据库 v0.3.0](https://huggingface.co/datasets/kongdee/muscle-properties/tree/944d522a9c0d42cf6281cbe558c3c812ffc91fae) · [训练代码](../../properties/thermal.py) · [结果与种子间标准差](learning_curve.json) · [本地配对入库](../../properties/panels.py)

**目前没有观察到稳定的小样本优势。** 热转变任务可以支持跨序列测试。化学变化与功能的成对测量另存，尚不能从热转变预测推出处理后功能。此前的 64 个曲妥珠单抗实验也不计作 64 条新序列。

## 独立数据和重复来源

- [RosettaCommons/FireProtDB2](https://huggingface.co/datasets/RosettaCommons/FireProtDB2/tree/2b198600cdaa759bb32caf211d091cf255b4bf94) 的 mutation_dtm 子集按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 转为序列摘要及表格，保留上游分区、簇、PMID、DOI、方法和缓冲液分类。请同时引用 [FireProtDB 2.0](https://academic.oup.com/nar/article/54/D1/D409/8329105) 和原始来源。校验文件哈希、原始位置与参考残基，并检查跨分区同序列、簇及来源冲突。
- thermal 表共 4,870 行。缺序列 87 行，缺 pH 10 行，来源跨分区排除 5 行。可用 4,768 行来自 430 个 PMID、218 条不同亲本序列和 178 个上游序列簇。序列簇只是多样性的近似指标，未验证独立三维折叠数量。
- 按亲本和变体序列摘要去重有 3,128 对，186 条亲本有多个变体。339 对有跨 pH 数据，其中 157 对至少在一篇相同论文、相同且非空的缓冲液分类、处理与检测方法下跨 pH 复测。浓度及其他细节仍须回查，不能直接解释为 pH 因果效应。
- [GitHub OmegaTherm S4346](https://github.com/CSUBioGroup/OmegaTherm/blob/423b16a2361500a44c1afe7e383ad5167a8fabf7/data/Train_dTm/S4346.csv) 共 4,346 行、346 条亲本序列。其中 488 行与 FireProtDB2 的亲本、变体和 pH 同时相符。其余也可能有截短、构建体和编号差异。259 条亲本摘要未在上游精确匹配。未确认逐条文献和 pH 实测依据，单列 s4346_review，仅限本地核查。

## 化学与功能的配对层

以下新增资料暂限本地，不提供未经核实的再分发文件。paired_evidence 共 9 组，化学和功能数据保留原尺度与非数值标记。

| 文献 | 新增对照组 | 联结依据及局限 |
|---|---:|---|
| [DiCara 等，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6204805/) | 2 | 同一抗体的对照、应力两组。肽图与归一化 SPR 响应，共同样品组 |
| [Chen 等，表 1–5](https://doi.org/10.1016/j.jpba.2026.117716) | 3 | FD-1、5、6，化学读数与两项结合读数。标称缓冲液 pH，批次和分样未确认 |
| [Caputo 等，图 1–3](https://doi.org/10.1016/j.peptides.2013.04.005) | 2 | 两个 pH 组的定性化学变化和 EC50 变化区间，同工况关联 |
| [Evans 等，表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11042060/) | 2 | 补热处理和低 pH 终点，时长为方法上限。高 pH 已在旧库。低 pH 曲线不相似，不能填零或认作定量结果 |

另有 variant_confirmation 表。DiCara 等表 4 的 5 个变体各有两个条件的位点化学读数，与补表 1 中同编号、通过质控的功能筛选比值对应。化学确证使用重新表达材料。10 行仅含 5 个筛选值，不能作同批训练样本。原文的未测、不适用、未见升高保留文本。以上没有新增可直接用于跨亲本强监督的同分样功能对。

## 配对训练对照

主终点为 ΔTm，保留上游符号，单位 °C。先按上游的 146 个训练簇、18 个验证簇、14 个测试簇隔离。训练只抽训练簇，验证集未用于选参。对同一来源、同一测量分类与缓冲液分类、相同序列对和 pH 的重复值取中位数，得到 4,119 个汇总项。缺失类别下仍可能合并不同协议。另有 [仅按序列对和 pH 汇总的敏感性对照](pooled.json)，该口径有 212 组跨检测类别，故不作为主表。

三种回归共用簇等权和相同的抽样，岭惩罚固定 0.01。常数模型使用训练簇等权均值。基础特征为替换前后氨基酸类别与 pH 一次、二次项。规则组另加侧链电荷和疏水性变化及绝对值，使用 [模型肽 pK 测量](https://pmc.ncbi.nlm.nih.gov/articles/PMC2242523/) 和 [Kyte–Doolittle 疏水性](https://pubmed.ncbi.nlm.nih.gov/7108955/)。按 Henderson–Hasselbalch 近似计算侧链电荷，Arg 在此范围近似为 +1。没有局部 pK 偏移或动力学模拟。规则只作输入特征，不生成标签。

| 训练簇数 | 常数 MAE | 基础 MAE | 加规则 MAE |
|---:|---:|---:|---:|
| 15 | 6.646 | 7.973 | 8.084 |
| 36 | 6.749 | 6.979 | 7.018 |
| 73 | 6.498 | 6.624 | 6.609 |
| 146 | 6.448 | 6.157 | 6.133 |

前三档为种子 0–9 的平均，最后一档使用所有训练簇。按测试簇等权计算 MAE。全量改善约 0.024 °C，仅 14 个测试簇，未做显著性主张。该实验衡量样本效率，没有测量硬件速度。对两个汇总口径均已查看测试结果，后续方法比较应另设独立验证。

## 复算

从仓库根目录使用 [依赖](../../properties/requirements.txt) 和已授权 Hub 账号。只读复算无需下载原始序列。

```bash
hf download kongdee/muscle-properties --type dataset --revision 944d522a9c0d42cf6281cbe558c3c812ffc91fae --local-dir outputs/properties/verified3
python - <<'PY'
import duckdb
from properties.thermal import evaluate
with duckdb.connect("outputs/properties/verified3/properties.duckdb", read_only=True) as db:
    print(evaluate(db))
PY
```

无私有权限时可按[上游重建](../../properties/README.md)准备原表，再运行以下命令。第二条命令创建新的发布目录。附加 GitHub 和论文资料时应使用本地副本，不能将该副本直接上传。

```bash
hf download RosettaCommons/FireProtDB2 --type dataset --revision 2b198600cdaa759bb32caf211d091cf255b4bf94 --local-dir outputs/properties/v3/subsets data/subsets/mutation_dtm/train.parquet data/subsets/mutation_dtm/validation.parquet data/subsets/mutation_dtm/test.parquet
python -m properties.release outputs/properties/upstream outputs/new-v3 --thermal outputs/properties/v3/subsets
```

本地扩展使用 v3 目录下的 S4346.csv、PMC6204805.1 正文 dicara.xml 和补表 dicara.xlsx、PMC11042060.1 正文 evans.xml。源文件版本通过哈希检查。review 目录沿用原有 B-Body 和 Caputo 摘录。对全新副本执行一次。

```bash
cp outputs/properties/local/expanded.duckdb outputs/properties/v3/muscle.duckdb
python -m properties.thermal outputs/properties/v3/muscle.duckdb outputs/properties/v3/subsets --github outputs/properties/v3/S4346.csv
python -m properties.panels outputs/properties/v3 outputs/alkali-mac-training/optimization-v2/source-review
```
