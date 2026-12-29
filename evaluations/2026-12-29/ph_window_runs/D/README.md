# D　回调后质量验收｜38 组配对，隔离异常回收后有 37 组

2026-12-29。两个来源共 40 组，17 个参照编号，25 个酸侧、15 个碱侧。逐格核对 40 个回收率和 38 个组分值。两项同组能说明特定流程下剩下多少及其组成，不能单独确定原位损伤或复性率。

[原表核对](#original) · [扩展证据](#extended) · [复算与来源](#run)

<a id="original"></a>
## 原表与分母如何核对？

- [Siegmund 等，2025，表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12407640/#t0003)有 15 个构型各两个处理组。吸光度回收参照处理前样品。SEC 单体比例来自回调后滤液。28 个可比组成中 27 个升高，26 个同时回收率不到 100%。过滤可能改变分母，未测的损失不能全部归为沉淀。CC BY-NC 4.0，按原表标示来源并重排。
- [Hong 等，2025，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12736099/#pharmaceuticals-18-01846-t001)有两种材料，每种 5 点。回收是稀释校正峰面积相对立即回调 T0 的比例，聚集体为离心后上清中的 SEC 占比。基准共享，无法按未经处理的原样反推。CC BY 4.0。
- 酸侧 24、碱侧 14 组成对。2 处低回收缺单体，1 处 118.4% 保留原值并隔离该指标，4 处舍入差保留原文及由显示精度重算值。所有 7 处有来源行列。[原表快照](../../ph_window/return.json) · [本次验收](checks.json)。本地 return_review.csv 含原字段与逐项可用性，discrepancies.csv 含例外。两个研究均未补造精确复测间隔。

<a id="extended"></a>
## 扩展证据如何处理？

[source_review.csv](source_review.csv)列 14 篇及两个本地面板。9 篇读取 XML，1 篇核 PMC HTML，其余 4 篇核对可访问的原刊索引章节和表段，未视为完整全文核验。独立 extension.csv 的 58 个位置含参照、上限与争议项，全部留在主面板外。未将其计作 58 个独立样品。

| 来源 | 数值位置 | 限制 |
|---|---:|---|
| [PMC10497874，图 1 结果段](https://pmc.ncbi.nlm.nih.gov/articles/PMC10497874/) | 5 | 3 个点和 2 个小于号，缺总量 |
| [PMC12006759，表 5、6](https://pmc.ncbi.nlm.nih.gov/articles/PMC12006759/) | 26 | 工艺得率和三种组分。标称洗脱 pH 不能当收集液 pH |
| [PMC6816434，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6816434/) | 7 | 同一初始参照和 3 个流程各两次测量。高分子组分有阶段变化，混合和规模不一致，缺受测链确认和质量平衡 |
| [PMC6748598，表 3B 和图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC6748598/) | 20 | 4 个起点及 8 个双指标时间位置。表与正文 24 小时的蛋白损失数值不同，构型列名有出入，按原列次序整组隔离 |

B-Body 的 FD-5 和 FD-6 共 16 个物理值、18 个化学值，13 个化学值有数值参照。34 个已在 A。Çelik 的 8 个应力读数中，3 项已在冻结库，其余 5 项保留为室温且缺同程对照的候选。逐条判定在本地 panel_links.csv，未合并。以上冲突无法靠数值换算消除。

<a id="run"></a>
## 复算与来源

从仓库根目录执行 `.venv/bin/python evaluations/2026-12-29/ph_window_runs/D/review.py --cache "$CACHE" --out "$OUT"`。缓存按 PMC 编号命名 XML，另含 PMC3256859.html。核心核对依赖原工作树的本地全文、冻结库与补表。两篇受限表段的 27 项手录保存在本地 transcription.csv，脚本先核对文件摘要和隔离标志，再按原列顺序复算。文件哈希及表号见 [checks.json](checks.json) 和 [source_review.csv](source_review.csv)。使用范围逐来源核定，未推断商业训练许可。

[任务书](../../../../prd/alkali/ph_window_tasks/D.md) · [来源清单](../../../../prd/alkali/ph_window_tasks/inputs/D_sources.csv) · [原始补表位置与哈希](../../ph_window/panels.json) · [验收交接](handoff.json)
