# AlkaliProtein 完整性与功能训练结果

2026-12-09 · MacBook Pro M2 Pro · 依据同日训练计划和只读审计脚本执行。

## 数据和证据

用随附脚本复核了公开 v0.6.2 的 3,522 条观测和本地序列复核版的 3,942 条观测，两版各自的 12 张原始表均通过哈希和引用检查。本地 SQLite 收录原始端点、单位、上下界、参照、复测状态和来源，另提供 A–E 证据视图。A 层 118 条是当前正式拟合候选，B 层 2,556 条、C 层 48 条、D 层 27 条、E 层 371 条按各自用途保存，822 条未建立对应训练资格。59 条 A 层记录符合公开发布版的再分发口径，另 59 条来自已有来源并保存在本地复核范围内。

P0 原始来源复核新增 **41 条 HEWL 参考观测**和 **2 条 Protein A 定性断裂位点**，都已登记到 `supplemental_reference_evidence`。HEWL 的 DLS、MALS 和荧光各向异性保留各自读数、样品形态与测量条件。Protein A 保留 0.05 M 与 0.5 M 的原文冲突。FDA 三批 infliximab 的 44 条记录沿用现有批次映射。新增 A 层全链监督为 0 条。 [HEWL 原始研究](https://doi.org/10.1371/journal.pone.0087256) · [Protein A 原始研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC3776335/) · [FDA 原始评审](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2017/761072Orig1s000ChemR.pdf#page=101)

EpHod pHopt 的 9,855 条原始记录和 pHenv 的 1,896,603 条记录分别作为辅助监督与环境预训练来源。pHopt 从拟合分区排除了跨官方分区的 24 个精确序列组，共 51 条，原始记录和官方分区都可回查。为给现有端点生成迁移特征，在全部 49 条受测链上先搜索并排除辅助训练数据中的同源命中。随后用 7,028 条 pHopt 和 1,706,922 条 pHenv 拟合轻量序列特征。搜索条件为 30% 序列一致性、双向覆盖至少 80% 和 E 值不大于 0.001。 [EpHod 数据与复现](../../datasets/alkaliprotein/mac_training_ephod.md) · [Zenodo v2 原始数据](https://zenodo.org/records/14252615)

已将 PCL、rXynAHJ3 和 XynA4 的 **26 条**碱后残活观测登记到同一 SQLite 参考表，新增 3 项研究、4 个参考构建体和 8 条固定暴露曲线。它们保留读数上下界和来源，按 B 层公开回顾性验证存放。逐项复核原有 43 条参考记录及其余 30 张表，正式候选共 118 条，其中纯碱后残活 62 条。 [参考表和复算](../../outputs/alkali-mac-training/optimization-v2/reference-catalog/README.md) · [本地 SQLite](../../outputs/alkali-mac-training/ephod-training/data/training.sqlite)

## 独立端点训练与两轮优化

复用冻结的 ESM‑2 35M、150M 和官方 EpHod 缓存，按既有研究、家族、同源和同家族变体划分复算基线。第一轮给工况模型加入新拟合的最适 pH 特征。第二轮根据第一轮的退步，降低辅助特征的影响，再在训练侧组内比较工况、理化、ESM 和辅助组合。外层组只用于出预测。每个端点独立保留原单位和标签。下表的误差为按研究等权的区间距离 MAE，单位为百分点。

| 端点与划分 | 观测 | 工况 | 理化加工况 | ESM‑2 35M | 最适 pH 直接加入 | 第二轮内层选择 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 碱后酶残活，联合严格 | 62 | 30.02 | 31.49 | 28.72 | 35.89 | 30.77 |
| 碱后酶残活，同家族新变体 | 54 | 27.34 | 22.17 | 21.01 | 39.16 | 24.93 |
| 碱热酶残活，同家族新变体 | 25 | 21.87 | 20.45 | 18.25 | 22.68 | 18.30 |
| DBC₁₀，同家族新变体 | 27 | 13.59 | 16.68 | 15.28 |  | 15.47 |

在 62 条严格留出观测上，降低最适 pH 特征权重后，误差从 35.89 降至 30.93。把缩权后的 pHopt/pHenv 特征加入 35M，误差为 29.96。35M 对工况基线的独立组等权配对差仍为 −0.87 个百分点，95% 重采样区间为 [−2.52, +1.03]。纯碱残活模型保留 35M 开发候选和工况回退。12 条点值上，工况和 35M 的普通 MAE 分别为 44.48 和 41.75。其他 49 条为区间，1 条为右删失。逐研究、逐构建体、逐家族、逐组误差和不同标签类型的误差均保存在运行报告中。

公开口径的 59 条均已在本地开发数据中出现。另用这 59 条复跑两轮，在共同的冻结划分下，碱后酶残活的 21 条可评分同家族观测中，工况和 35M 的误差分别为 20.27 和 13.78。公开子集在该分组口径下没有可评分的联合严格折。另行核查的 Cel5A 具备未处理对照，但无法核实重组受测链，且 50 °C 超出冻结纯碱残活模型的暴露温度范围。本轮采用历史嵌套组验证，独立公开最终保留集和外部校准仍无可用样本。 [Cel5A 原始研究](https://doi.org/10.3390/microorganisms13030552)

独立的 EpHod 催化最适 pH 任务另做两轮优化。从组成岭回归，依次加入局部序列特征和训练序列同源检索。以 756 条验证记录选择配置，在 1,947 条官方留出记录上的 MAE 为 **0.982、0.826、0.630 pH 单位**。其中 pHopt ≥ 10 的 22 条误差为 1.755，平均低估 1.754 pH 单位。官方留出中未检出达到 30% 一致性且双向覆盖至少 80% 的 625 条，MAE 为 0.788。该数据继续作为单独任务与辅助特征来源。

## 完整性与功能分开交付

| 分量 | 当前可用结果 | 适用范围 |
| --- | --- | --- |
| P 构象和装配 | 冻结热转变变化和纤维化滞后各一个探索性原读数头。HEWL 固定协议的各向异性时序用 6 点拟合、3 点按时间留出，常数和对数时间模型的区间 MAE 为 0.0593 和 0.0113。 | HEWL 为单研究、同一参考构建体、同一荧光读数。24 小时点仍被高估。三个结果分别保留原单位。 |
| P 链完整性 | 登记两个 Protein A 断裂位点。 | 定性位点证据，暴露浓度有冲突，整链比例缺失。 |
| C 整体和位点 | 胰岛素的 2 条相关物质读数形成操作性原读数头。Lu 38 条已报道正例、32 个抗体的局部脱酰胺试验中，90% 近重复分组留出误差为常数 13.36、NG 规则 14.19 个百分点。 | Lu 只估计已报道受损位点的变化程度。85% 和 80% 阈值敏感性没有稳定的基序增益。 |
| F 功能 | 独立模型覆盖纯碱酶残活、碱热酶残活和 DBC₁₀。 | 碱热和 DBC₁₀ 当前只具备同家族可评分验证。 |

六个端点模型均保存拟合预处理和参数，在训练数据上逐条重载验证，最大重载差为 0。物理和化学的三种操作性读数合计 4 条 A 层观测，各端点只有一个研究。全蛋白完整性百分数和外部校准仍需可比的独立公开来源。输出按端点给出原始量、单位、支持状态和校准状态。独立的应用评分规则只在定义明确的比例、已校准概率或事先指定阈值的情况下生成 0–100 分。化学位点保留位点范围，缺项的完整性指数留空。

## 本地复现入口

本机产物根目录为 `outputs/alkali-mac-training/ephod-training/`。`readiness-attached/`、`data/`、`plan-baseline/`、`endpoint-round-1/`、`endpoint-round-2/`、`endpoint-round-2-public/`、`integrity/`、`phopt/` 与 `holdout-screen/` 保存审计、数据库、基线、新训练、逐条预测和来源复核。旧的 M1、35M、150M、EpHod 和 AF2 产物保留在原位置。

- [端点和来源登记](../../datasets/alkaliprotein/endpoint_registry.py) · [SQLite 数据库构建](../../datasets/alkaliprotein/build_training_database.py)
- [EpHod 辅助数据入口](../../datasets/alkaliprotein/mac_training_ephod.md) · [新迁移特征构建](../../datasets/alkaliprotein/build_ephod_transfer_features.py) · [独立 pHopt 训练](../../datasets/alkaliprotein/train_ephod_phopt.py)
- [两轮端点训练和冻结](../../datasets/alkaliprotein/train_integrity_endpoints.py) · [完整性位点对照](../../datasets/alkaliprotein/train_integrity_evidence.py) · [推理入口](../../datasets/alkaliprotein/predict_integrity_endpoints.py) · [评分规则](../../datasets/alkaliprotein/integrity_scores.py)

在已验证含 NumPy 的本机 Python 环境，从仓库根目录运行以下命令复算两轮。追加 `--public-only` 并使用另一对输出目录，可复算仅公开版观测的对照。读取每轮 `metrics.json` 和 `heldout_predictions.csv` 核对组别与原始标签，第二轮另生成 `frozen_endpoint_models.json`。

```bash
work=outputs/alkali-mac-training
study="$work/ephod-training"
public=outputs/alkaliprotein/release-v0.6.2
run=(python3 datasets/alkaliprotein/train_integrity_endpoints.py
  --views "$work/views" --auxiliary "$study/transfer-features"
  --registry "$study/data/endpoint-registry" --public-snapshot "$public"
  --embedding "M3=$work/embeddings/esm2_150m.npz"
  --embedding "M3_35M=$work/embeddings/esm2_35m.npz")

"${run[@]}" --round 1 --output "$study/replay-round-1"
"${run[@]}" --round 2 --output "$study/replay-round-2" \
  --previous-report "$study/replay-round-1/metrics.json"

python3 datasets/alkaliprotein/predict_integrity_endpoints.py \
  --models "$study/replay-round-2/frozen_endpoint_models.json" \
  --views "$work/views" --cases "$study/inference-smoke/cases.json" \
  --embedding "M3_35M=$work/embeddings/esm2_35m.npz" \
  --output "$study/replay-round-2/predictions.json"
```

推理填写 `task_id`、`domain`、`unit` 和 `denominator`。整链、复测和暴露输入可由已核验的构建及协议登记回查。新构建传入实际链与计量，序列头需要相同固定编码器生成的缓存。残活端点在读取序列后核对冻结训练中的链长范围，目前为 244–480 残基。范围内且工况受支持的查询在缺少序列编码缓存时可返回工况估计，输出标明使用的模型。链长超出范围或缺序列的构建体不出残活值。已登记的来源实测可单独查询。 [适用范围回归验证](optimization_v2_results.md)
