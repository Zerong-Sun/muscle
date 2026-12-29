# E　评估五类外部数据，划清辅助训练与独立验证的边界

你负责评估外部数据能补充什么。裂解液相对可溶量、复折叠速率、沉淀中点、单条件结构域读数和热力学指标各有不同含义。按来源复算实际规模、核查非酶身份和使用条件，给出可用、仅可辅助或暂缓的判断。首版不把这些量合成通用耐受标签。

[读取文件](#read) · [执行步骤](#do) · [交付物](#give) · [验收标准](#check) · [交接与来源](#end)

**负责人**　外部数据与方法审查 · P1　｜　**建议节点**　第 2 周提交五类来源的准入和重叠清单

**工作区**　`项目根目录`

**本窗口只写**　`evaluations/2026-12-29/ph_window_runs/E/`

直接执行到验收。目录不存在就创建，脚本、缓存和结果均放在本窗口目录。原库、输入快照和其他窗口的目录只读。日期标识基准批次，实际执行日另记。已有成果先按版本归档，保留可回退的入口。

<a id="read"></a>
## 01　先读哪些文件？

1. 读 [audit_public.py](../../../evaluations/2026-12-29/ph_window/audit_public.py) 和 [audit_public.json](../../../evaluations/2026-12-29/ph_window/audit_public.json)。重点看 `inputs` 中的来源、哈希和 UniProt 版本，以及 `acid_lysate`、`kpro` 和 `aggregation` 的统计分支。
2. 读 [inspect_camsol.py](../../../evaluations/2026-12-29/ph_window/primary/inspect_camsol.py) 与 [camsol.csv](../../../evaluations/2026-12-29/ph_window/primary/camsol.csv)。`numeric_midpoint` 的 0 或 1 表示有无数值，不是原实验中点。回查 [CamSol 附件 S4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10025429/)。
3. 读 [catalog_card.md](../../../properties/catalog_card.md)、[inventory.py](../../../evaluations/2026-12-29/ph_window/inventory.py)、[inventory.json](../../../evaluations/2026-12-29/ph_window/inventory.json)，只读核对 V10（本地路径 `outputs/properties/v10/local/properties.duckdb`） 的 `stability` 和 `multi_ph`。用 [groups.csv](../../../evaluations/2026-12-29/ph_window/groups.csv)、[return.csv](../../../evaluations/2026-12-29/ph_window/return.csv) 做已知来源对照。

<a id="do"></a>
## 02　具体怎么做？

1. **区分快照复核和重新获取。** 先对保存的摘要做算术核对，再对可访问原表独立重跑。保存来源版本、获取日期、哈希、许可原文位置及差异。仅拿到摘要的项目标为摘要级核对。
2. **酸侧裂解液。** 查 [原文及附件](https://academic.oup.com/jimb/article/doi/10.1093/jimb/kuag016/8722935) 的 S3 和 S4。沿用原脚本的非酶正选规则，列出排除催化注释、要求非酶功能支持、共同 pH 6.8 参照、排除争议列和肽段支持各步损耗。保留 24／48 小时、pH 5.6／5.8 的冲突和高于 1 的比值。不得赋予纯蛋白恢复或绝对时间标签。
3. **K-Pro 与 CamSol。** 前者分别保存展开条件和速率测量条件，记录对数尺度和亲本。后者分开定量中点与定性结果。核到的表格 XML 与完整文档的核验状态分开写，不能把坐标当测量值。
4. **单点结构域与热力学。** 固定 [Martell 数据版本](https://huggingface.co/datasets/cmartell/pH4_Aggregation/tree/5ab3cb5dc7c1cfe4524f94351b64f7cb2fa5a2f8)，确认原始标签含义和现有拆分。V10 按终点及子序列摘要统计跨档记录。未核身份的条目单列。多 pH 索引仍需验证方法、缓冲条件和亲本。
5. **给出来源级决策。** 每项写明适用场景、材料形态、非酶身份置信度、最小可比单位和不能支持的结论。核查与现有论文、亲本、对照或测量行的重叠。标识不足时将重叠记为未知，交 H 隔离。

<a id="give"></a>
## 03　交付哪些文件？

文件名均相对于本窗口目录。CSV 使用 UTF-8 和表头。原始缺失留空并标原因，保留原单位与来源定位。涉及不同研究时，先核对 DOI、PMCID 或其他来源标识，再核对研究内材料、处理组和读数，不能只按名称合并。

| 文件 | 内容与粒度 |
|---|---|
| `auxiliary_tasks.csv` | 每个来源与读数类型一行。含 `source_id, version, endpoint, unit, matrix, reference, n_raw, n_eligible, n_parent, identity_status, allowed_use, limitation, licence, locator` |
| `filter_counts.csv` | 每次筛选前后的唯一材料、读数数和排除依据。保留来源冲突和本次复算差异 |
| `overlap.csv` | 按可核对的研究或材料组记录与主库的重叠、证据与待隔离范围。无法解析的来源保留一行 |

在本目录附 `README.md`，写清运行命令、输入版本、实际处理范围、未解决项和验收结果。保存可复算脚本或逐项复核记录。

<a id="check"></a>
## 04　怎样判定完成？

- [ ] 裂解液原 S4 有 1,675 个标识。共同参照后的非酶候选为 227 个、1,660 个非参照值，去争议列后 227 个、1,441 个值，再要求至少两个唯一肽段后 175 个、1,198 个值。
- [ ] K-Pro 总表 1,529 行，其中 44 个构建键仅 1 个亲本。CamSol 51 行、7 种材料、42 个材料与 pH 组合，44 项定量、7 项定性。两库均未被当作恢复比例。
- [ ] 13,853 条结构域单点数据保留身份未筛标记。522 组热力学索引中 108 组跨档、53 个不同子序列摘要。五类来源均有使用边界和重叠处置。许可未明不记为已获训练许可。

以上数量用于核对 **2026-12-29 快照**。发现原始证据有误时并列旧值、新值、原因与出处，不为凑数修改原始读数。确实无法核对的项目单列，完成其他可独立验收的部分。

<a id="end"></a>
## 05　如何独立启动并交接？

无需等待 A、H。用现有标识先核对，缺映射的条目列入未决项。A 的主表可用后再补映射。H 读取本任务的适用性和重叠清单。G 的实测窗口不直接读取这些数值。未能获取某个来源时完成其他可访问项和该来源的快照审查。

交付前核对所有可独立完成的项目。最后写 `handoff.json`，列出 `task`（E）、`status`（`ready` 或 `partial`）、`as_of`、`files`（相对路径列表）、`checks` 和 `open_items`。只发布已核查文件，缺项写明影响。回到对话报告交付路径、实测结果、未决项及接收方。

**依据**　[总计划](../ph_window_plan.md) · [原始分工](../../../evaluations/2026-12-29/ph_window/workstreams.csv) · [K-Pro 数据页](https://folding.biofold.org/k-pro/data.html) · [速率原文](https://pubmed.ncbi.nlm.nih.gov/10704314/) · [复算步骤](../../../evaluations/2026-12-29/ph_window/README.md) · [八个窗口入口](README.md)
