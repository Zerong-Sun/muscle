# E　五类外部数据复核｜只能按测量目标分开使用

2026-12-29 重取外部数据。原脚本返回的输入哈希、UniProt 2026_04 版本和各级数量与快照一致。已完整下载 CamSol 补充 DOCX，压缩包 CRC 检查通过，内部表格 XML 与旧哈希相同。逐值核对和访问范围分开记录。没有把辅助记录并入回调面板。

[筛查结论](#result) · [分终点复算](#thermal) · [重叠](#links) · [复算与来源](#run)

<a id="result"></a>
## 可用记录和限制

| 来源及读数 | 本次核实 | 使用范围 |
|---|---|---|
| [酸性裂解液，表 S3 与 S4](https://academic.oup.com/jimb/article/doi/10.1093/jimb/kuag016/8722935) | 1,675 个 S4 标识中 1,051 个有催化注释。余 624 个，要求正向功能支持后 232 个，要求共同有效参照后为 227 个和 1,660 个比值 | 去除正文 5.6 与表格 5.8 冲突列后为 1,441 个，其中 427 个高于 1，保留不截断。要求至少两个唯一肽段后为 175 个候选、1,198 个值。24 与 48 小时记录冲突，限同研究相对量 |
| [K-Pro](https://folding.biofold.org/k-pro/data.html) | 1,529 行中有 44 个构建键，仅 [1 个亲本](https://pubmed.ncbi.nlm.nih.gov/10704314/) | 展开条件 12.4 和速率列对应的 pH 5 分列。原始对数速率仅能在亲本内比较，不能作恢复率 |
| [CamSol，S4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10025429/) | 原表 57 行，去掉溶菌酶后 51 行、42 个材料与 pH 组合、7 种材料。44 个定量中点、7 个定性状态 | 复取原表 PEG 中点与上下界，未把 0/1 字段当测量结果。按原文 CC BY-NC 4.0 仅保留本地工作表 |
| [Martell 数据](https://huggingface.co/datasets/cmartell/pH4_Aggregation/tree/5ab3cb5dc7c1cfe4524f94351b64f7cb2fa5a2f8) | 13,853 个编码，原拆分 9,774 训练、1,279 验证、2,800 测试 | 单个 pH 4 的可溶量变化，非酶身份未逐条确认，整项隔离 |
| [热力学索引](../../../../properties/catalog_card.md) | 522 组，363 个子序列摘要。108 组跨档，53 个子序列摘要、9 个亲本摘要、11 个 PMID | 跨档 Tm 21 组、ΔG 44 组、ΔΔG 43 组。未确认条件等价，不能直接当作耐受标签 |

[用途清单](auxiliary_tasks.csv)中 n_raw 与 n_eligible 沿用各来源单位。热力学为索引条数，CamSol 为中点数，裂解液为相对值数。空白表示未能确认，不能相加。[逐层复核](filter_counts.csv)

<a id="thermal"></a>
## 哪些热力学终点覆盖酸碱两档？

从 V10（本地路径 `outputs/properties/v10/local/properties.duckdb`） 的 multi_ph 表逐终点统计。仅当同一索引的最低 pH ≤ 6 且最高 pH ≥ 8 时才计入跨档。它仍须核实材料身份与测量条件。[分终点清单](thermal_endpoints.csv)沿用五类总表字段，n_eligible 指跨档索引数，n_parent 指跨档亲本摘要数。

| 终点 | 全部索引 | 跨档索引 | 跨档亲本摘要 | 跨档子序列摘要 | 跨档 PMID |
|---|---:|---:|---:|---:|---:|
| Tm | 295 | 21 | 5 | 21 | 7 |
| ΔG | 116 | 44 | 6 | 41 | 6 |
| ΔΔG | 111 | 43 | 5 | 40 | 5 |
| 合并去重 | 522 | 108 | 9 | 53 | 11 |

同一亲本、子序列或论文可以贡献多个终点。末行直接从原表统计，不能把三行亲本数相加。分终点清单是热力学行的展开，合并时只取一份。

<a id="links"></a>
## 如何处理重复？

[条件表](../../ph_window/groups.csv)的 15 个来源有 13 个 DOI，另有 1 个 FDA 编号和 1 个专利号。[回调表](../../ph_window/return.csv)的 40 组按 PMCID 唯一匹配 [Siegmund](https://doi.org/10.1080/19420862.2025.2553622) 和 [Hong](https://doi.org/10.3390/ph18121846)，分别由 V10 目录和[题录快照](../../ph_window/leads.csv)提供 DOI。两个主表合计 17 个来源、15 个可比 DOI。[来源对照](reference_sources.csv)

五类辅助来源可解析的 DOI 均未命中上述 15 个 DOI。V10 热力学索引的 84 个 PMID 中，81 个可追溯 DOI。Martell 仅有仓库版本和[预印本线索](https://pmc.ncbi.nlm.nih.gov/articles/PMC12642396/)，数据集 DOI 未核实。未知标识和同源关系仍需隔离。[逐源处置](overlap.csv)

[匹配明细](source_matches.csv)另列 V10 文献目录、[原文表格索引](../../ph_window/primary/papers.csv)及已交接的 [A（本地）](../artifacts.csv)、[B（本地）](../artifacts.csv)、[C](../C/source_review.csv)、[D](../D/source_review.csv)、[F（本地）](../artifacts.csv) 对照结果。裂解液研究在题录中出现一次，题录命中不增加训练记录。V10 的 522 组索引有 1 个亲本摘要精确命中 chains，子序列命中为零。该亲本不在 108 个跨档组内。索引与 V10 文献目录的 PMID 无重合。五类来源均未参与 G 的测试或拟合。

<a id="run"></a>
## 复算与来源

从项目根目录使用 Python 3.11、DuckDB 和 curl。下列命令把本次复算输出写入临时目录。已有[完整 S4 附件](https://pmc-oa-opendata.s3.amazonaws.com/PMC10025429.1/camsol_ph_si_r1_bbad004.docx)时直接指定其文件路径，跳过下载。

```sh
e=evaluations/2026-12-29/ph_window_runs/E
out=$(mktemp -d)
docx="$out/S4.docx"
curl -fSL https://pmc-oa-opendata.s3.amazonaws.com/PMC10025429.1/camsol_ph_si_r1_bbad004.docx -o "$docx"
.venv/bin/python "$e/sources.py" --s4 "$docx" --out "$out" \
    --reviews A/registry.csv B/recovery_stages.csv C/source_review.csv D/source_review.csv F/mixtures.csv
for file in auxiliary_tasks.csv thermal_endpoints.csv overlap.csv reference_sources.csv source_matches.csv filter_counts.csv camsol_local.csv verified_public.json verified_s4.json
do
    diff -q "$e/$file" "$out/$file"
done
```

默认核对已存外库统计与[初始快照](../../ph_window/audit_public.json)，重新读取 S4、V10 及本地对照。添加 `--refresh` 时重新获取公共来源并核对哈希。外部数据改变时保留旧版并另作差异分析。缺少其他组的交接时可省略 `--reviews`，只减少来源对照和匹配明细中的附加项。后续可按[脚本](sources.py)接受的文件名加入其他已交接的来源。

[原始输入与版本](verified_public.json) · [DOCX 哈希](verified_s4.json) · [原库脚本](../../ph_window/audit_public.py) · [任务书](../../../../prd/alkali/ph_window_tasks/E.md) · [验收交接](handoff.json)
