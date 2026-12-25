# 耐碱残活偏好矩阵与 ProteinMPNN 接入

本工具对当前工业酶序列的单点替换进行相对评分，输出 ProteinMPNN 可直接读取的逐位偏置。已附 [1XNB 示例矩阵](example/bias_by_res.jsonl)，共 185 行、21 列，覆盖 3,515 个非原位氨基酸选择。换结构或序列后需要重新导出。适用于计算研究，尚未验证设计后实际残活是否提高。

[直接试跑](#run) · [新结构与轮间更新](#round) · [矩阵规则](#contract) · [评分依据与限制](#limits) · [复核](#verify) · [来源](#refs)

<a id="run"></a>
## 如何试跑已有矩阵

从仓库根目录运行。现成示例只需 Python、NumPy、PyTorch 和官方 ProteinMPNN 的默认全骨架模型。以下命令使用独立输出目录，已有目录会保留。

```bash
P=datasets/alkaliprotein/mpnn_bias
M=outputs/ProteinMPNN
mkdir -p outputs
git clone https://github.com/dauparas/ProteinMPNN.git "$M"
git -C "$M" checkout 8907e6671bfbfc92303b5f79c4b5e6ce47cdef57
python -m pip install numpy torch
python "$P/sample.py" "$P/example" "$M" outputs/alkali/sample1 --count 2
```

[sample.py](sample.py) 检查矩阵、结构与固定位置文件的哈希，读取采样温度，调用官方程序并核对输出。每个样本生成一个 candidate_N.json，保存下一轮所需的逐链序列。直接调用官方程序时等价的核心参数如下。

```bash
python "$M/protein_mpnn_run.py" --jsonl_path "$P/example/parsed.jsonl" \
  --fixed_positions_jsonl "$P/example/fixed_positions.jsonl" \
  --bias_by_res_jsonl "$P/example/bias_by_res.jsonl" \
  --sampling_temp 0.1 --num_seq_per_target 2 --seed 41 \
  --out_folder outputs/alkali/direct
```

<a id="round"></a>
## 怎样为当前设计刷新矩阵

默认温度加权使用冻结 ESM-2 150M。下面下载一次项目指定版本，导出时核验模型文件摘要。已有本地权重时把 E 指向相应目录即可。若仅使用线性 M2，导出只需 Python 3.11 以上，将下方的 `--checkpoint "$E"` 换为 `--model m2`。

```bash
python -m pip install 'transformers==4.57.6' 'huggingface_hub==0.36.2' safetensors
E=outputs/alkali/esm150
hf download biohub/esm2_t30_150M_UR50D --revision a695f6045e2e32885fa60af20c13cb35398ce30c \
  --local-dir "$E" --include config.json model.safetensors vocab.txt tokenizer_config.json special_tokens_map.json
echo '{"1XNB":{"A":[1,2,3,4,5]}}' > outputs/alkali/sites.json
python "$P/export_bias.py" "$P/example/parsed.jsonl" outputs/alkali/round2 \
  --current outputs/alkali/sample1/candidate_1.json --positions outputs/alkali/sites.json \
  --celsius 37 --ph 10 --hours 1 --sampling-temp 0.1 --checkpoint "$E"
python "$P/sample.py" outputs/alkali/round2 "$M" outputs/alkali/sample2
```

换用自己的结构时，先用官方解析器处理只含目标 PDB 文件的目录。以下示例导出整个可评分区域。

```bash
python "$M/helper_scripts/parse_multiple_chains.py" --input_path path/to/pdb_folder \
  --output_path outputs/alkali/input.jsonl
python "$P/export_bias.py" outputs/alkali/input.jsonl outputs/alkali/round1 \
  --celsius 37 --ph 10 --hours 1 --sampling-temp 0.1 --checkpoint "$E"
```

- **更新时机**为采用新的完整候选后。每个候选单独运行。用原解析文件保持坐标与编号，传入当前序列覆盖残基身份。单次解码期间外部矩阵保持不变。
- **输入映射**以结构名、链 ID 两级定位。`--current` 的值是等长序列，`--positions` 与 `--fixed` 的值是从 1 开始的链内位置数组。固定优先。没有 positions 时默认全链，有 positions 时未列位置全部固定。例子中的前五位仅用于接口测试。
- **缺口**不压缩编号。缺失骨架坐标的行固定。待评分链若含未知残基或缺口，需用可靠的等长序列补齐后评分，原缺口仍固定。不支持插入删除、仅 Cα 输入或跨链联动约束。多链独立打分，不估计链间相互作用。
- **运行开销**随设计位置数增加。每条链计算一次当前表征，再对每个可变位置计算 19 次替换表征。可用 `--batch` 调节批大小，默认 4，设备默认 CPU，可选 mps 或 cuda。示例全链在本机 CPU、批大小 16 下约 226 秒。

<a id="contract"></a>
## 矩阵里的数字如何解释

| 文件 | 内容 |
|---|---|
| [bias_by_res.jsonl](example/bias_by_res.jsonl) | 单行对象，结构名 → 链 ID → L × 21。列序 ACDEFGHIKLMNPQRSTVWYX，原残基与 X 都为零 |
| [fixed_positions.jsonl](example/fixed_positions.jsonl) | 固定位置。零偏置本身不会禁止替换 |
| [parsed.jsonl](example/parsed.jsonl) 和 [current.json](example/current.json) | 当前序列对应的骨架输入与逐链背景 |
| [contrasts.csv](example/contrasts.csv) | 每个非原残基候选的分项预测差、方向票、最终偏置，差值单位为百分点 |
| [manifest.json](example/manifest.json) | 输入、温度、权重、列序、每条链的覆盖量与输出校验值 |

同一背景下分别取 M2 与 ESM 的预测差方向，绝对差不超过 10⁻⁹ 个百分点记零。用温度模型给两票加权。导出值为方向票乘以采样温度及强度。官方采样器会除以采样温度，所以示例强度 0.5 对应相对原残基最多 ±0.5 的对数几率变化。该值是可调的工程默认值，没有实测最优性依据。`--strength 0` 可用于零偏置对照。改变采样温度时应重新导出。

<a id="limits"></a>
## 评分能支持哪些判断

默认 temperature 模式按暴露温度调整两模型的相对权重，m2 和 esm 可分别作为单模型对照。温度权重由 9 篇论文留出预测中的 47 次分歧拟合。基础回归用原 62 条正式观测重新拟合，保留同工况差分所需系数。[逐篇留出](../../../evaluations/2026-12-25/alkali_weighting/README.md)的温度方案论文等权一致率为 84.26%，核模型为 78.70%。此数字只评价历史比较的方向，外部设计收益未知。

工况项在同一背景的线性预测差中抵消。pH 和时长用于范围核对与记录，不单独改变排序。输入范围为 pH 8.5–13、0.5–24 小时、25–60°C，超过 40°C 在清单中标记为外推。这些是边际范围，不代表每个组合均有数据。权重对家族划分敏感，不能外推到浓碱清洗、循环寿命或结合性能。单点结果也不能直接相加预测多点效应。

未混入脱酰胺、断裂、消旋和交联分数。现有规则主要说明原序列风险，缺乏同尺度的替换收益验证。[历史评分盘点](../../../prd/alkali/scoring_inventory.md)

<a id="verify"></a>
## 如何复核

```bash
python -m pytest tests/test_alkali_mpnn_bias.py
python "$P/check_upstream.py" "$M"
```

第二项实际运行官方采样器，检查全链样例、固定位置、零偏置复现和单位置采样概率。使用固定版本、种子 41 与默认模型，零偏置概率和序列完全一致，非零偏置的最大概率误差为 2.42×10⁻⁸。已另用五个位置实跑两轮，确认候选回读及矩阵更新。

[freeze.py](freeze.py) 与 [verify.py](verify.py) 供保有本地训练快照的维护者使用。前者重建 [weights.json](weights.json)，后者核对 66 次同工况外部比较。两模型预测差与原回归结果偏差均小于 10⁻¹² 个百分点。已提交的权重和示例可独立使用，无需本地训练表。

<a id="refs"></a>
## 原件与代码

- [1XNB 原始结构](https://www.rcsb.org/structure/1XNB) · [ProteinMPNN 读取与采样源码](https://github.com/dauparas/ProteinMPNN/blob/8907e6671bfbfc92303b5f79c4b5e6ce47cdef57/protein_mpnn_utils.py) · [ESM-2 150M 指定版本](https://huggingface.co/biohub/esm2_t30_150M_UR50D/tree/a695f6045e2e32885fa60af20c13cb35398ce30c)
- [export_bias.py](export_bias.py) · [sample.py](sample.py) · [check_upstream.py](check_upstream.py) · [mac_training_baselines.py](../mac_training_baselines.py) · [folds.csv](../../../evaluations/2026-12-25/alkali_weighting/folds.csv) · [外部四篇复测](../../../evaluations/2026-12-25/alkali_external/README.md)
