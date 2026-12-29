# 回调流程复核｜三条流程共用一个起点，另有两组循环后测量

2026-12-29 至 30 日。复查上一轮 D 的两个争议来源、F 转交的五篇及 C 的七个估读点。得到 25 个此前未抄录的数值位置，含参照和汇总项。没有增加严格的定量恢复三联。[来源处置](sources.csv) · [计数](audit.json)

[回调与冲突](#stage) · [分流](#route) · [复读](#marks) · [验收](#audit)

<a id="stage"></a>
## 哪些阶段可以配对？

[PMC6816434 表 1 和脚注](https://pmc.ncbi.nlm.nih.gov/articles/PMC6816434/)在同一起始液后报告三个处理臂各两次高分子组分占比。可按流程列三组前中后读数，底层仍为上一批 7 个位置。回调后占比相对暴露中分别高 5.4、1.1、9.5 个百分点。规模和搅拌条件不同，表中未给每臂的完整复测时钟。图 1c、d 另有不同条件的色谱，不能补入表 1。同一峰面积分数不能推出全样品的质量守恒或恢复比例。

[PMC6748598 表 3B 与图 4 相邻正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6748598/)中 24 小时的两列损失分别与正文相差 −4.6 和 +6.4 个百分点。不同位置的构型列名也不一致。原 20 个位置继续隔离。复核仅覆盖可访问的原刊表段和结果段，未取得作者更正。

<a id="route"></a>
## 五条线索确认了什么？

| 来源 | 复核结果 | 使用边界 |
|---|---|---|
| [Filipe 等，表 I](https://pmc.ncbi.nlm.nih.gov/articles/PMC3399096/#Tab1) | 5 次 pH 循环后按缓冲液、血清及三种测量拆分。12 个位置中 11 个有均值及标准差，1 个 N/A。5 对稀释后时间点可比 | 稀释前有未定时冷藏。不能把稀释后 0 和 24 小时作为回调时长。粒径、颗粒浓度、流式计数各自使用原分母 |
| [Filipe 等，另一项表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3502241/) | 对照和 3 次 pH 循环后各 7 个数值，含 1 个总聚集汇总栏。回收、单体和寡聚体同表 | 只有回调后终点，缺暴露中读数。不可与上一行的标记样品合并。重复亲本关系保守隔离 |
| [PMC2835945 表 1–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC2835945/) | 6 和 7.5 两个 pH 的热转变及溶液物性 | 热扫描不等同固定时间回调 |
| [PMC5006049 图 3b](https://pmc.ncbi.nlm.nih.gov/articles/PMC5006049/) | 核磁共振谱反映不同制剂的结构差异 | 不能直接当作损伤比例 |
| [PMC5627599 图 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5627599/) | 5、7、9 三种背景，多种辅料与浓度 | 只有一个碱侧 pH |

第一项的 5 对中，2 对来自缓冲液、3 对来自血清。血清是混合材料。独立比较要求同一测量方法，不可跨技术补缺。只读入物性结果，未使用其他生物终点。

<a id="marks"></a>
## 原图与旧热力学索引有没有净增？

[Rieder，第 2374 页图 3](https://www.jci.org/articles/view/106456/files/pdf#page=6)以 1040 × 1400 像素复读普通溶血液的 7 个原记录空心圆。按纵轴 1% 和 100% 刻度像素位置 693 与 108 重新换算。全部落在上一批区间，最大差 0.7 个百分点。未对模糊点补值。混合物和配方变化仍不满足单链梯度条件。

[V10 热扫描索引复查](thermal.csv)中另核了[麦芽糖结合蛋白](https://pubmed.ncbi.nlm.nih.gov/14635128/)和[枯草杆菌蛋白酶抑制剂](https://pubmed.ncbi.nlm.nih.gov/7981212/)。同一材料键至少有两个碱侧 pH 的 8 组共 30 条热转变值，均在原库。缺恒温暴露时钟，另作热学任务，不增加本批读数。

<a id="audit"></a>
## 怎样复查？

使用 [review.py](review.py) 与本地 `notes_local.csv`，按照 [checked_sources.csv](checked_sources.csv) 的文件摘要核对 4 个 XML 和单独的 JCI 期刊 PDF。无当前 PMC 云版本的条目保留为 checked，表格依据另见上述论文。版本元数据本身不提供实验结论。以项目根目录为起点，缓存文件名为 PMCID 加 `.xml` 及 `jci.pdf`。

```sh
s=evaluations/2026-12-29/ph_window_followup/review
.venv/bin/python "$s/review.py" --cache "$CACHE" --out "$(mktemp -d)"
```

[原交接](../../ph_window_runs/D/README.md) · [转交清单](../../ph_window_runs/routed_leads.csv) · [本次交接与本地文件说明](handoff.json)
