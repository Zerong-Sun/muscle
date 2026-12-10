# AlkaliProtein 理化计算

理化层直接计算电荷与可用坐标的描述量，并列出待核的序列位点。它也能用已知速率按原实验范围计算保留比例。三个输出各自保留单位、来源和适用状态，无需训练模型。酶活预测仍由单独入口提供。

## 单点与 pH 扫描

把下面保存为 `d24.json`。在已有项目 Python 环境中，从仓库根目录运行命令。加上 `"physchem": {}` 即可在原负分报告中启用理化计算。

```json
{
  "case_id": "D24",
  "chains": [{
    "chain_id": "A",
    "sequence": "DDDDDDDDDDDDDDDDDDDDDDDD",
    "copy": 1,
    "termini": {"n": "free amine", "c": "free carboxyl"}
  }],
  "conditions": {"condition_id": "D24-ph10", "ph": 10, "temperature_c": 25, "duration_h": 1},
  "include_total": true,
  "physchem": {}
}
```

```sh
python3 datasets/alkaliprotein/alkali_risk_score.py d24.json d24_report.json --tsv d24_risk.tsv
```

这个自由端 D24 的 pH 10 计算净电荷约为 **−25.00 e**。D1–D24 标为富酸性、低复杂度的复核区间。缺少适用的整链速率，断裂率和整链保留率留空。 [全 Asp 证据核查](../../outputs/alkali-mac-training/optimization-v2/source-review/polyasp-chain-evidence/README.md)

扫描时将案例放在 JSON 数组中，删去 `conditions.ph`，在案例顶层填写 `"ph_values": [8, 9, 10, 11, 12]`，其余工况固定。保存为 `d24_grid.json` 后运行以下命令。结果逐格点输出理化读数、序列位点和适用状态。

```sh
python3 datasets/alkaliprotein/ph_tolerance_profile.py --physchem-only \
  --cases d24_grid.json --output d24_profile.json \
  --points-tsv d24_points.tsv --risk-tsv d24_grid_risk.tsv
```

## 电荷、位点与装配

- 单链可用 `sequence` 简写。多链逐条填写 `chain_id`、`sequence` 和已知的正整数 `copy`。只有各链计量齐全才汇总复合体电荷。遗漏的末端按自由端估算并标记假设。可显式声明 N 端 `acetyl` 或 C 端 `amide`。遇到未知残基或不支持的末端，链总电荷留空，保留可计算部分。
- `physchem.charge.reference_ph` 默认是 7，用于报告净电荷差。按位点覆盖默认 pKa 时，在 `physchem.charge.pka_overrides` 中写入 `{"chain_id":"A","position":1,"residue":"D","pka":3.9,"source":"合成算例"}`。位点从 1 编号，并须匹配原序列。经来源确认在模型中应视作不滴定的侧链可用 `"pka": null`。净电荷采用 EMBOSS 固定 pKa 和独立质子化假设。缓冲液和温度作为工况记录。 [EMBOSS pKa 参数表](https://github.com/kimrutherford/EMBOSS/blob/474664aa2e37f669a216cb21a80899bb0499163f/emboss/data/Epk.dat)
- 可在工况中直接填 `ionic_strength_molar`，或在 `physchem.ionic_species` 中列出最终溶液的各离子，例如 `[{"ion":"Na+","molar":0.15,"charge":1},{"ion":"Cl-","molar":0.15,"charge":-1}]`。从足量且电荷平衡的输入计算离子强度。扫描沿用所填写的离子组成。
- `review_priority` 是核对顺序，例如碱性工况的 N–G 脱酰胺提示，和明确氨处理时的 N–P 主链位点提示。坐标按输入链编号。未触发提示的位置仍可能有损伤，位点提示不提供断裂率或整分子化学保留率。 [肽段原始实验](https://pubmed.ncbi.nlm.nih.gov/1939272/) · [氨暴露切割研究](https://doi.org/10.1046/j.1399-3011.2003.00089.x)
- 每个位点行带 `mechanism_module`，指明它属于哪个机制模块：Asn、Gln 和 Asp–Gly 归 M1，Asn–Ser 和氨处理的 Asn–Pro 归 M2，Cys 归 M3。`physchem.mechanisms` 按链给出 M1 脱酰胺/异构化、M2 肽键断裂、M3 β-消除/消旋、M4 交联/氧化四个蛋白分（0–10，越高越不稳定），以及取四者最高值的化学先验。工况取 `ph`、`temperature_c` 和 `alkali`，只用序列。Asn–Ser 主链候选由 M2 的 `asn_ser` 规则给出，只有声明 pH ≥ 7 时才列出。含 `X` 的链记为 `non_canonical_sequence`，pH 超出 0–14.5 记为 `exposure_outside_module_range`，这两种情况都不给模块分。先验只用于排序，没有校准，不进入 `indices`，`negative_score` 仍为空。表格输出对应 `physchem_mechanism_module` 行。 [机制模块说明](mechanism_library/README.md)

**已有坐标时**，可在 `physchem.structure` 下提供以下对象。示例假定查询链模板名为 `H`，`copy` 为 2，且文件内的 A、B 两链均对应 `H`。

```json
{
  "path": "native_assembly.cif",
  "source": "填写坐标文件的来源",
  "chain_map": {"A": "H", "B": "H"},
  "model_index": 0,
  "biological_assembly": {"id": "1", "source": "填写生物学装配的证据"}
}
```

坐标支持本地 PDB 和 mmCIF，相对路径以案例文件所在目录为准。PDB 用作者链号，mmCIF 用 `label_asym_id`。计算需要 Biopython。报告核对序列和坐标覆盖，输出残基溶剂可及面积、带电侧链近邻及随 pH 变化的电荷乘积。显式声明生物学装配、满足计量且坐标完整时，可进一步计算界面埋藏面积和链间接触。静态坐标描述的是输入构象，碱暴露后构象与装配的保留率仍需对应证据。 [结构计算实现](alkali_physchem_structure.py)

## 按已登记速率计算

在 `physchem.kinetics` 提供有原始来源且适用的不可逆一级反应速率。查询与记录逐项核对构建体、分子形态、各链序列 SHA-256、计量、末端、固定暴露、测量状态和恢复流程。暴露中测量填写 `"measurement_state": "during_exposure"` 与 `"recovery_protocol": {}`。暴露后测量填写实际测量状态和结构化恢复条件。把固定工况放入记录的 `exposure`。查询的 `duration_h` 必须落在原速率适用的 `time_range_h` 内。匹配后，保留比例为 `exp(−k × t)`。速率可给 `rate_per_h` 或 `rate_bounds_per_h`，只有区间时保留区间。

以下是单点输入的**纯合成算例**。以位点 N2 为例，2 小时的估计保留比例为约 **0.6703**。整链、整体化学和总分点值仍为空。不要把示例速率用于真实样品。

```json
{
  "case_id": "kinetics-demo",
  "construct_id": "synthetic-ANG",
  "molecular_form": "synthetic demonstration",
  "chains": [{"chain_id": "A", "sequence": "ANG", "copy": 1,
             "termini": {"n": "free amine", "c": "free carboxyl"}}],
  "conditions": {"condition_id": "demo-ph9", "ph": 9, "temperature_c": 25,
                 "duration_h": 2, "buffer": "phosphate", "buffer_molar": 0.05},
  "measurement_state": "during_exposure",
  "recovery_protocol": {},
  "include_total": true,
  "physchem": {"kinetics": [{
    "rate_id": "synthetic-N2",
    "model": "irreversible_first_order",
    "reference": "same_construct_initially_unchanged",
    "endpoint": "chemical_site",
    "reaction": "asn_deamidation",
    "site": {"chain_id": "A", "start": 2, "end": 2, "sequence": "N"},
    "construct": {"construct_id": "synthetic-ANG", "molecular_form": "synthetic demonstration",
                  "chains": {"A": {
                    "sequence_sha256": "428ac89ea662a034e7896f56358051dd962c54a23580cce538b7910ec6e6c268",
                    "copy": 1, "termini": {"n": "free amine", "c": "free carboxyl"}}}},
    "exposure": {"ph": 9, "temperature_c": 25, "buffer": "phosphate", "buffer_molar": 0.05},
    "measurement_state": "during_exposure",
    "recovery_protocol": {},
    "time_range_h": [0, 5],
    "rate_per_h": 0.2,
    "source": {"url": "https://example.invalid/synthetic", "locator": "合成算例",
               "quantity": "unmodified_site_molar_fraction"}
  }]}
}
```

## Asn 脱酰胺系数

每个非末端 Asn 都按 Robinson 五肽表给出半衰期。表中 306 个 GlyXxxAsnYyyGly 的半衰期来自 pH 7.4、37.0 °C、0.15 M Tris·HCl，单位是天。后继为 Pro、Asn 或 Gln 时，用同一方法里给出的估计值 500、40、60 天。链末端 Asn 没有完整五肽上下文，半衰期留空。

这个半衰期只排序内禀序列敏感性，不换算成给定碱暴露下的修饰百分比。已登记的碱暴露速率仍走 `physchem.kinetics`。

有结构观测时，可在 `physchem.deamidation_observations` 中逐个 Asn 填写原文的 S1–S12。系数按 \(C_D = 0.01 \times t_{1/2} \times e^{0.48 \times f(S)}\) 计算，数值越小越容易脱酰胺。十二项必须全部给出，缺项不补零。血红蛋白 β 链 Lys-Asn145-His 的原文算例复算为 **1.70** 天。

```json
"deamidation_observations": [{
  "chain_id": "A",
  "position": 4,
  "source": "填写结构观测的来源",
  "observations": {
    "S1": 0, "S2": 0, "S3": 0, "S4": 0, "S5": 1,
    "S6": 0, "S7": 1, "S8": 0, "S9": 1,
    "S10": 0, "S11": 1, "S12": 5
  }
}]
```

Sydow 等 2014 用 37 个抗体在 pH 6.0、40 °C、2 周下的肽图，把热点定义为构象柔性、后继残基大小和二级结构，分类器是剪枝决策树，并用 40 轮蒙特卡洛交叉验证对照纯序列规则。NGOME-Lite 用序列倾向和局部结构保护估计完整蛋白的半衰期。这两套都还没有可复算的公开参数表，因此不并进当前系数。 [五肽半衰期表](https://doi.org/10.1073/pnas.98.3.944) · [脱酰胺系数](https://doi.org/10.1073/pnas.071066498) · [Sydow 等](https://doi.org/10.1371/journal.pone.0100736) · [NGOME-Lite](https://doi.org/10.1016/j.ymeth.2020.11.001)

`chemical_site` 对应 `unmodified_site_molar_fraction`，要求一个残基的准确位置。`scissile_bond` 对应 `intact_bond_molar_fraction`，要求相邻两个残基的准确位置。整构建体的 `intact_construct` 和 `unchanged_construct` 分别要求 `recovered_full_length_construct_amount` 和 `recovered_chemically_unchanged_construct_amount`。同源记录用 `population_id` 标明同一测量群体后，多个已列举位点可给出这些事件均未发生的范围。计算层的结果留在 `physchem`，`indices` 继续按实测或校准证据计分。 [速率匹配与量纲](alkali_physchem_kinetics.py)

源模型若以拟合起点估计同一位点的母体信号，可用 `reference: same_construct_fitted_initial_parent_signal` 和 `source.quantity: normalized_unmodified_site_signal_proxy`。匹配结果进入 `signal_fraction`，该位点的分子保留比例、负分和联合界限留空。 [Pilhál 等原文](https://doi.org/10.1038/s42004-024-01374-1)

## 公开数据复核

复算脚本生成 `cases.json`、`profiles.json`、`points.tsv`、`risk.tsv` 和 `validation.json`。`cases.json` 包含三条 pH 曲线的输入，`risk.tsv` 记录分项、单位、位置与来源。`validation.json` 包括四种短全 Asp 肽的 pI 对照、一个位点分类面板和一个已定位的短肽断键对照。固定 pKa 对短 Asp 肽的 pI 高估 0.24–0.67。 [短 Asp 肽滴定原文](https://doi.org/10.2306/scienceasia1513-1874.2003.29.045)

- 酵母 TIM 的 1YPI 生物装配含两条各 247 残基的链。计算的界面两侧合计埋藏面积为 **3,224 Å²**，含 6 对链间近邻电荷接触。坐标固定，随 pH 扫描改变的是计算电荷。 [原结构生物装配](https://www.rcsb.org/structure/1YPI)
- 在已公布条件下，Ac–NGAA–NH₂ 的 pH 7.8、55 °C、2 小时母体信号，相对拟合起点为 **58.63%**。原表同一时刻母体峰占四物种峰和的 **56.60%**，这两个数字的分母不同。高 pH 格点没有相同速率依据，计算结果留空。 [原文式 3、表 1 和补表](https://doi.org/10.1038/s42004-024-01374-1)

从新检出的仓库根目录运行。脚本按 SHA-256 核对 1YPI 坐标、出版方 NMR 补充数据与 NISTmAb FASTA，已下载且校验一致的文件可以继续使用。数值锚点及其原始位置随仓库保存，生成的文件保存在 Git 忽略的 `outputs/`。 [复核脚本](audit_alkali_physchem.py) · [公开数据锚点](validation/physchem_anchors.json)

```sh
python -m pip install -e '.[alkali]'
python datasets/alkaliprotein/audit_alkali_physchem.py \
  outputs/alkali-physchem --download-public-inputs
```
