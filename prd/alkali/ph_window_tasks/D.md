# D　核对回调后回收量与样品组成，交出可直接判定的实测面板

你负责判断回调后实际收回了多少蛋白，以及收回的部分由什么组成。首批 40 个处理组来自两篇抗体研究。样品经过过滤或离心，剩余部分的单体占比升高，仍可能伴随总量损失。请把这两类指标、分母和质量标志分开，交给 G 做实测判定。

[读取文件](#read) · [执行步骤](#do) · [交付物](#give) · [验收标准](#check) · [交接与来源](#end)

**负责人**　物性与计量复核 · P0　｜　**建议节点**　第 1 周交 40 组首版，第 2 周交扩展与复核差异

**工作区**　`项目根目录`

**本窗口只写**　`evaluations/2026-12-29/ph_window_runs/D/`

直接执行到验收。目录不存在就创建，脚本、缓存和结果均放在本窗口目录。原库、输入快照和其他窗口的目录只读。日期标识基准批次，实际执行日另记。已有成果先按版本归档，保留可回退的入口。

<a id="read"></a>
## 01　先读哪些文件？

1. 先读 [return.csv](../../../evaluations/2026-12-29/ph_window/return.csv)、[return.json](../../../evaluations/2026-12-29/ph_window/return.json)、[audit_return.py](../../../evaluations/2026-12-29/ph_window/audit_return.py) 和 [panels.json](../../../evaluations/2026-12-29/ph_window/panels.json)。再查 [ph_sec.csv](../../../properties/sources/v7_form/ph_sec.csv)、PMC12407640.1.xml（本地路径 `outputs/properties/v6/documents/20261218/open/PMC12407640/PMC12407640.1.xml`）、[Siegmund 表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12407640/#t0003)与 [Hong 表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12736099/#pharmaceuticals-18-01846-t001)。
2. 扩展用 [D01 的 14 个来源](inputs/D_sources.csv)、B-Body 处理组（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/bbody-paired-panel/sample_arms.tsv`）、对应读数（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/bbody-paired-panel/assay_readouts.tsv`）及 Çelik 原表（本地路径 `outputs/alkali-mac-training/optimization-v2/source-review/soliris-eculizumab-celik-2025/matched_readouts.tsv`）。[groups.csv](../../../evaluations/2026-12-29/ph_window/groups.csv) 用于核重。

<a id="do"></a>
## 02　具体怎么做？

1. 在 D 的空目录运行原复算脚本，再独立对照两张原表和方法。按 `pmcid, table_no, tr, material, exposure_ph` 定位，保留原始值与修正值。先固定 40 组，新增证据单独分表。
2. **区别两种回收率。** Siegmund 用处理前后的吸光度测量，回调后过滤，尺寸排阻色谱（SEC）读数是滤液单体占比。Hong 的回收率以立即回调 T0 的总峰面积为参照，组分是离心后可溶聚集体比例。不能用 100 减去聚集体占比替代单体占比。
3. **审查缺失与异常。** 逐行保留回调 pH、复测时长、分离方式、分母、单位及不确定度。标明 33.3% 和 29.2% 两组因回收不足缺组分，118.4% 保留原值并标复核。标明舍入差异，缺标准差留空。量损失和组分变化只报告可识别的部分。
4. **交首版后扩展。** 逐条核 D01，区分只有汇总、图读、只有组成、有质量回收和两者兼有。B-Body 的 `sample_id` 与读数表的 FD-5、FD-6 列匹配，核实 FD-1 参照。Çelik 检查旧库重叠和对照条件。只做读数复核，不重复计算 A 已纳入的条件。
5. 写明文献使用范围、未明许可和来源质量。Hong 图 1、5 的额外时间点归 B，D 只维护表 1 基线。

<a id="give"></a>
## 03　交付哪些文件？

文件名均相对于本窗口目录。CSV 使用 UTF-8 和表头。原始缺失留空并标原因，保留原单位与来源定位。涉及不同研究时，先核对 DOI、PMCID 或其他来源标识，再核对研究内材料、处理组和读数，不能只按名称合并。

| 文件 | 内容与粒度 |
|---|---|
| `return_review.csv` | 每个原处理组一行，保留 `return.csv` 全部字段，追加 `qc_status, qc_reason, recovery_usable, composition_usable, source_locator`。共享 `reference_id` 不按行复制成独立对照 |
| `discrepancies.csv` | 每处异常一行，列原值、复核值、依据和对两个指标分别造成的影响 |
| `extension.csv` | D01 和两份本地补表逐来源处置。新增数值按处理组和指标分行，明确匹配记录及增量。无合格数据也保留来源和原因 |

在本目录附 `README.md`，写清运行命令、输入版本、实际处理范围、未解决项和验收结果。保存可复算脚本或逐项复核记录。

<a id="check"></a>
## 04　怎样判定完成？

- [ ] 40 组对应 17 个参照编号，`reference_id + exposure_ph` 在原面板唯一。25 酸、15 碱。40 个回收率和 38 个组分值共 78 个处理后数值，组成与回收配对为酸 24、碱 14。
- [ ] 2 条低回收缺失、1 条超百、4 条舍入差异可定位。排除超百值时 37 组成对。第一篇 28 组可比单体值中 27 组升高、26 组同时回收低于 100%。
- [ ] D01 的 14 条与两份本地面板均已处置。B-Body 有 16 个物理与 18 个化学值，13 个化学值有数值对照。Çelik 的 8 个处理读数中 3 个重复，其余 5 个逐项核实。

以上数量用于核对 **2026-12-29 快照**。发现原始证据有误时并列旧值、新值、原因与出处，不为凑数修改原始读数。确实无法核对的项目单列，完成其他可独立验收的部分。

<a id="end"></a>
## 05　如何独立启动并交接？

不等待 A。首版保持原始列名，G 可直接读取。若 A 的字段或映射已经发布，在 D 目录附映射表，不改原始快照。向 H 提供共同参照和同源材料提示。若原文无法重取，区分本地转录核验与独立原文核验。

交付前核对所有可独立完成的项目。最后写 `handoff.json`，列出 `task`（D）、`status`（`ready` 或 `partial`）、`as_of`、`files`（相对路径列表）、`checks` 和 `open_items`。只发布已核查文件，缺项写明影响。回到对话报告交付路径、实测结果、未决项及接收方。

**依据**　[总计划](../ph_window_plan.md) · [原始分工](../../../evaluations/2026-12-29/ph_window/workstreams.csv) · [回调表字段](../../../evaluations/2026-12-29/ph_window/README.md) · [历史补表复核](../../../evaluations/2026-12-29/ph_window/audit_panels.py) · [八个窗口入口](README.md)
