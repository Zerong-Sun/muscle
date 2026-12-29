# B　酸碱处理后恢复证据复核｜7 条白蛋白轨迹可比较尺寸，未确认可计算的恢复比例

2026-12-29 复核指定的 6 个入口和 3 篇速率反例。本地阶段表中，没有一组同时具备受测链证据、可比的基线、暴露中与回调后实测值。去掉链要求，固定回调条件下也未确认定量三联。连续变动的 pH 下，[白蛋白 10 条轨迹](albumin_trajectories.csv)中有 7 条可比较原液与首末帧尺寸。Hong 的 10 条配方时序另有 25 个回调后图读数。两者均不足以回答损伤恢复了多少。

[计数](#scope) · [白蛋白](#albumin) · [抗体](#antibody) · [其他来源](#other) · [交接](#handoff) · [复算与验收](#audit) · [原始依据](#sources)

<a id="scope"></a>
## 哪些计数可以相加？

[来源表](screening_log.csv)按 DOI 去重，本地配对表按同一轨迹的复测时长或循环编号登记。57 个候选编号包括图注安排、单次流程对照和微粒循环，不能按独立材料统计。9 篇中可单列的名义亲本标签为 6 个，主查 5 个（HSA、BSA、PEM、DENO、鸡卵清蛋白），速率反例另有去辅基肌红蛋白。仅知亚类、匿名样品和复合材料的不并入亲本数。实际独立亲本总数待核实，受测链核实数为 0。

| 证据类型 | 候选编号数 | 配对表行数 | 允许解释 |
|---|---:|---:|---|
| [Del Giudice](#albumin) 小角 X 射线散射（SAXS） | 10 | 81 | 61 个首帧后尺寸差值可用，20 个时点隔离。7 组末帧可用 |
| 同文荧光峰位 | 1 | 42 | 25 个复测点有对应 pH，17 个只有时间。末帧缺 pH |
| [Hong](#antibody) 回调后时序 | 10 | 25 | 另有 5 个未孵育参照，仅在阶段表登记一次 |
| [Skamris](#antibody) 图注安排 | 9 | 18 | 观察时钟和归一化定义可查，定量值待核 |
| [卵清蛋白](#other) 两阶段 | 2 | 2 | 仅定性，独立的同臂定量两阶段记录为 0 |
| [酪蛋白微粒](#other) 循环 | 1 | 3 | 同一微粒三个循环，不确定单链构象 |
| [Kent](#other) 流程对照 | 24 | 24 | 冻融效应和 pH 改变并存，按图分组 |
| 合计 | 57 | 195 | 严格三联 0，固定回调定量表型三联 0，恢复比例 0 |

337 行阶段记录含 229 行作者数据表、1 行原文取整值、60 行图读估值、6 行定性结果、30 行仅图注的测量安排和 11 个速率坐标。后两类不提供数值。各轨迹可引用同一原液。不同读出、复测与参照共享均不产生新亲本。

<a id="albumin"></a>
## 连续回调的白蛋白数据能说明什么？

[原文图 3–5](https://pubs.rsc.org/en/content/articlehtml/2024/ob/d4ob01289e)、[补充表 S2、图 S3、S4](https://iris.uniroma1.it/bitstream/11573/1722304/1/DelGiudice_supplementare_An-albumin_2024.pdf)和[作者绘图数据](https://doi.org/10.5281/zenodo.13169259)可以互相对照。取同一配置原液作为外部基线，取首个可用酸后帧作早期观测。首帧距混合已有 4.08–5.13 分钟，不能称为最大损伤。原液名义 pH 8.1，源表为 8.015–8.1081。10 条曲线文件的末点 pH 为 5.1007–5.801，包含需隔离的末点。作者所述构象恢复与溶液回到原 pH 是不同判据。

| [配置](albumin_trajectories.csv) | 动态条目，沿用作者 NAA 浓度（mM） | 末点可比条目 |
|---|---|---|
| HdT5，去脂人白蛋白 | 20、40、50、80 | 20、40、50 |
| HdT10，去脂人白蛋白 | 40、60 | 40、60 |
| HfT5，带脂人白蛋白 | 40、80 | 40 |
| BfT5，带脂牛白蛋白 | 40、80 | 40 |

- [摘录](albumin_data.csv)保留 4 行原液、92 行动态位置和 43 行荧光值。按源文件时钟、帧号和离线对齐的 pH 联结同臂散射数据。原液的 1800 不作暴露时间。HdT5 的 50 mM 组见图 4，其余见补图 S3。
- 80 mM 三组超过 10 分钟的 20 个位置受离线 pH 对时限制。其中 HdT5 在 13.95 分钟一行被作者注释，保留在摘录中，未导入阶段表。其余 19 个保留并隔离。另据图 S4，HdT10 的 40 mM 组在 7 分 26 秒至 7 分 40 秒可能受气泡影响，本次保守隔离相交的 7.55 分钟一行，不能据此认定整帧损坏。共剩 71 帧，其中首帧 10 个。
- 回转半径 Rg 以 nm 计，保留原表 RgErr。原液与动态帧可作同法尺寸比较，原样分装关系未获证实。同帧 Kratky 值按整条序列最大值归一，缺对应原液分母，复核时不能拿它代表绝对恢复，也不宜用它预测后续时间点。
- 荧光与散射分开。原文原液峰位约 340 nm，动态文件首点 330.03 nm。绘图脚本的 ±0.5 nm 只作图示误差。43 个动态点中 26 个有 pH，余下不插值。尺寸与峰位均无统一的“越高越好”解释。

<a id="antibody"></a>
## 抗体文献里的 T0 代表哪个时刻？

[Hong 图 1A](https://pmc.ncbi.nlm.nih.gov/articles/PMC12736099/#pharmaceuticals-18-01846-f001) 的 PEM 与[图 5A](https://pmc.ncbi.nlm.nih.gov/articles/PMC12736099/#pharmaceuticals-18-01846-f005) 的 DENO 各分无辅料、甘露醇、山梨醇、海藻糖和蔗糖五组。前者 pH 3.3，后者 3.2，均为 1 小时后回调至 5.5。图中 T0 对应处理组回调即刻，另有 PEM 6、12 小时与 DENO 24 小时的复测。方法中另一个 T0 是洗脱液分开后直接调到 5.5 的未孵育参照，供表 1 校正总峰面积使用。表 1 的 10 行由 D 负责。

同批洗脱液平行分装，酸中缺同法读数。图示为离心后可溶聚集峰面积占各自总峰面积的百分比，沉淀已移去。按本地核查的原图坐标还原时，原点取图像左上，按 `(y0 - pixel_y) × units_per_pixel` 计算。两图各留 ±2 像素读图容差，对应约 ±0.50 和 ±0.12 个百分点。容差只反映人工定位，无法替代仪器误差与重复间变异。

[Skamris 出版商预览](https://link.springer.com/article/10.1007/s11095-015-1821-0)、[图 2](https://www.researchgate.net/figure/SE-HPLC-results-for-three-IgG-subclasses-after-acidification-a-and-neutralization-b_fig2_283739949)和[图 3](https://www.researchgate.net/figure/The-percentage-of-monomer-dimer-and-higher-molecular-weight-species-HMWS-peak-areas_fig3_283739949)的公开图注显示采用体积排阻色谱（SE-HPLC）。每条曲线按自身总面积归一，同一算法不代表回收总量相同。按 3 亚类、3 个处理时长、2 个回调间隔建 18 个核对位置。缺可复核的逐点数值、分装对应和分离损失，暂留作追补索引。获取授权原图或积分表后需核实各组合是否确实测量以及酸处理样品上柱时的状态。

<a id="other"></a>
## 哪些结果容易误作恢复？

- [Gebhardt 图 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10058559/#micromachines-14-00678-f002)的 9 个代表位置均取自非灰区。按横轴约 ±29 秒、纵轴约 ±0.039 读图。浴液切换引发微粒面积变化，指示剂信号未换算成样品 pH。排除模拟拟合参数。
- [Klausner 原文](https://portlandpress.com/biochemj/article-pdf/212/3/801/580185/bj2120801.pdf)中形成和稳定性一节记录了碱侧回滴检出改变态 OAR，酸侧未检出。未检出不等于完全恢复。表 1 的盐酸胍实验不与两条 pH 记录合并。
- [Kent 图 1–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC6191964/#f0010)对照解冻中和解冻后调液。图 2、图 3 插图、图 4 共 21 个估读值，图 5 有 3 条定性比较。图 1 仅定位洗脱峰。过滤后聚集量、组间差值和峰形不能充当同一原样的三阶段测量。图 3 按稀释液标称 pH 记录，图 4 单位为百分点。
- 速率反例共 11 坐标，前两篇各 3 个来自 [PMC2827033 表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC2827033/#T1) 与 [PMC3143293 表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3143293/#T1)。任务卡概述的 T1/1 对第三篇不适用。[PMC4067146 表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4067146/#tbl2)和快照均为 T2/2，5 个坐标按原表记录。速率单位为每秒，只作类别核查。原快照未改动。

<a id="handoff"></a>
## D、G、H 如何接收？

- D 可用 DOI 与图号去重。Hong 只取图 1A、5A，表 1 与其他工艺来源归 D。B 未新增质量回收率。
- G 可按 `kind`、`status`、`quant_gaps`、`same_scale_dynamic` 与 `flag` 过滤证据。连续轨迹用 `elapsed_min` 和 `reported_ph`，固定处理才用 `hours` 与 `post_delay_h`。阶段未登记看 `missing`，已登记但缺数值看 `quant_gaps`。空白表示不适用、未报告或未核实，依据见同一行的时间、分装、限制和说明。未获可信检测下限，空值不得补零。
- H 应按论文、材料、共用的 `reference_id` 和 `trajectory_id` 一起分组。各阶段用 `record_id` 对接配对表三阶段编号，未孵育外参用 `context_id`。同一轨迹的多时点、同帧两指标、同原液多个处理臂均有关联。匿名样品不跨论文按名称合并。
- 计算恢复比例还要求同法同分母、同尺度、高值更好，且损伤差超过有根据的噪声界。本批仅保留可解释的差值。无一行满足全部条件。实际可计算时，分数超出 0 到 1 仍保留原值并标记复核。

<a id="audit"></a>
## 如何复算和验收？

在仓库根目录执行，Python 3.10 及以上，使用标准库。完整复算需要白蛋白数据摘录、项目输入快照与两份本地图读依据。脚本只写 B 目录，输入与输出摘要见 [audit.json](audit.json)。

```sh
D=evaluations/2026-12-29/ph_window_runs/B
.venv/bin/python "$D/build.py"
.venv/bin/ruff check --no-cache "$D"
```

如需独立核对摘录，先运行 `.venv/bin/python "$D/extract_albumin.py"`，也可传入本地 DataInPlots.zip 文件路径。脚本核对归档 SHA-256 后在内存中读取，保留所需列、原始行号和排除标记。实际用作者归档复提，139 行摘录散列一致。原图不入库。

[交接清单](handoff.json) 的 `local_only` 列出下表 4 个仅限本地的文件，`sha256` 覆盖所有交接文件。仓库副本可查方法和汇总。完整复算先由 [build.py](build.py) 核对本地文件、原图标识和像素范围，再核算估值。缺少图读依据时会停止，避免把缺项当成零条观测。脚本不会自动重新判读论文。

| 本地文件 | 用途 |
|---|---|
| `figures.csv` | 8 张原图的来源、尺寸与散列 |
| `figure_readings.csv` | 60 个图点、坐标、标尺与读图容差，另有 3 条图示定性记录 |
| `recovery_stages.csv` | 逐项阶段明细，含图读估值和定位 |
| `recovery_pairs.csv` | 阶段配对、共享参照和差值 |

本轮验收通过。6 个入口与 3 篇反例均有处置，4 种配置、10 个动态条目、两图时间与配方、11 个速率坐标、各表编号和图点范围均已核对。比例函数通过 9 例测试，覆盖缺失暴露值、分母改变、近零差、无噪声界及越界复核。Skamris 数值未核实，不能据此断言原研究缺少相关数据。

<a id="sources"></a>
## 原始依据与使用边界

[任务卡 B.md](../../../../prd/alkali/ph_window_tasks/B.md) · [B_sources.csv](../../../../prd/alkali/ph_window_tasks/inputs/B_sources.csv) · [leads.csv](../../ph_window/leads.csv) · [screening.csv](../../ph_window/screening.csv) · [return.csv](../../ph_window/return.csv) · [audit_return.py](../../ph_window/audit_return.py) · [papers.csv](../../ph_window/primary/papers.csv) · [cells.csv](../../ph_window/primary/cells.csv)

[来源与许可逐篇表](screening_log.csv) · [白蛋白原文和附件目录](https://iris.uniroma1.it/handle/11573/1722304) · [Del Giudice 等，2024，DataInPlots.zip](https://doi.org/10.5281/zenodo.13169259) · [摘录脚本](extract_albumin.py)。数据归档按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 署名，摘列、改字段名并新增标志。Kent 原文采用 [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)，本次仅作内部核查。对外再利用前按来源逐项核实，不能把整表统一按白蛋白归档许可发布。
