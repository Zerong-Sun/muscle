# 碱侧梯度复核｜一篇胶原研究可按时间对齐，严格训练仍缺原表

2026-12-29 检索，12 月 30 日完成验收。按[第二批规则](../protocol.md)复查 16 项旧证据，另得 **31 个处理读数和 6 个参照**。新增中，纯化 I 型胶原有 7 个同背景原位浊度图读点，另有 8 个蛋白单项定量值缺时长或配方，16 个处理值来自两种混合材料。严格可训练的单蛋白梯度为 **0 组**。[审计计数](audit.json) · [分组表](comparisons.csv)

[新增范围](#new) · [旧记录](#old) · [复算验收](#check) · [来源与交接](#sources)

<a id="new"></a>
## 哪些点能在相同背景下比较？

| 证据与定位 | 可比范围 | 限制 |
|---|---|---|
| [I 型胶原图 1b](https://pmc.ncbi.nlm.nih.gov/articles/PMC9967780/#ijms-24-03889-f001) | 37 °C，监测第 10 分钟可对齐 pH 8、9、10，第 12 和 20 分钟可对齐 pH 9、10。共 3 组同时间对照 | 同一来源、同一基础介质，混合后用仪表调整 pH。7 个图读值缺作者原始数表。浊度反映组装，不能换算全链存留。3 组共享 1 个实验实体 |
| [人 αS1 酪蛋白图 7E 结果段](https://pmc.ncbi.nlm.nih.gov/articles/PMC10855866/) | 两档碱侧 pH 各有光谱谷位与对应摩尔椭圆率，共 4 项 | 各自极小值对应的波长不同。缺处理温度、停留时间和分档缓冲条件，不借用图 7F 的测量温度 |
| [卵清蛋白表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11617681/#tbl0001) | 5% 水相材料，4 个碱侧沉降均值，保留均值标准误 | 预试有不同温度和时长，表格未逐行关联。沉降比例的分母未明确，不用后续饮料处理条件补齐 |
| [冷冻猪肉表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11241723/#foods-13-01988-t001) | 无磁场，4 °C、20 分钟，3 个碱侧 pH，2 个热转变峰及各自焓值，共 12 个处理值和 4 个参照 | 原料为肉样，回调后再分离肌原纤维组分。只作提取流程内对照，混合物成分可能随处理改变 |
| [紫苏分离蛋白表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9364021/) | 无超声，25 °C、2 小时，两个碱侧 pH 的粒径及电位，共 4 个处理值和 2 个参照 | 回调后复测，延迟未核，仍属混合材料。原文使用范围受限 |

6 个混合材料对照组按指标拆分，涉及 2 种材料。冷冻肉的第一步回调后还有提取，标为 `other`。紫苏的 `returned` 只标记复测阶段，两者均不贡献恢复三联。上述 31 个处理值中，24 个来自作者表格或正文，7 个为估读。所有配对共享的参照只登记一次。

**最值得补的原始数据**是[胶原图 1b 的作者浊度表](https://doi.org/10.3390/ijms24043889)。监测每两分钟一次，图内有几个时间点重合或接近仪器上限，本轮只读可分离的标记。时间轴从监测开始，不能确定调 pH 到首读间的精确等待时间。各组用同一基础介质调节 pH，滴定带来的微量体积、盐差未单独定量。若取得原表，可核两次重复和监测起点，先评估材料内组装任务。

图读采用[原刊 3986 × 2037 像素图](https://mdpi-res.com/d_attachment/ijms/ijms-24-03889/article_deploy/html/images/ijms-24-03889-g001.png)，按图例区分灰、黄、青三条曲线。纵轴第 1830 至 1001 行对应 0 至 1200 NTU，横轴起点约在第 226 列。每点保留圆心和上下 12 像素敏感性范围，仅表示图读偏差。已另验原图散列、中心颜色、时间格点和单位换算。补充 PDF 未见对应数表。

<a id="old"></a>
## 为什么旧有多点仍不升级？

- 牛乳球蛋白 B 的本地转录（本地 `outputs/alkali-mac-training/optimization-v2/source-review/bovine-porcine-lactoglobulin/alkaline_conformation_readouts.tsv`） 与 [Invernizzi 原文](https://doi.org/10.1002/jms.1019) 对应 6 项碱侧估值。pH 为加样前设定，交换表暴露 pH 留空，原设定另存 `stock_ph`。离子强度有变化，平衡时长未知。仪器进样口温度和单张质谱积分时间均不作暴露条件。
- Yamamoto 图 1 的本地转录（本地 `outputs/alkali-mac-training/optimization-v2/source-review/ovalbumin-fold-and-chain/readouts.tsv`） 中 3 种初态各有一个处理和一个参照。[人、牛白蛋白原文表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6155906/#molecules-22-00034-t003) 中 2 个材料各有一次碱侧储藏和对应参照。这 5 个单点和 5 个参照均按旧 C 编号复核，未跨材料拼接。
- [F 转交记录](../../ph_window_runs/routed_leads.csv) 中，[PMC2192414](https://pmc.ncbi.nlm.nih.gov/articles/PMC2192414/pdf/) 的 XML 缺正文，另查原文 PDF 的弱酸结构观察。[PMC6905150 图 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC6905150/) 的圆二色谱由 pH 8 降至 3，只有一个碱侧端点。两项均无目标梯度。

<a id="check"></a>
## 如何复算和验收？

在项目根目录运行。主程序用 Python 标准库，独立色点核验用已装 Pillow 的系统 Python。

```sh
.venv/bin/python evaluations/2026-12-29/ph_window_followup/gradient/gradient.py
python3 evaluations/2026-12-29/ph_window_followup/gradient/checks.py
.venv/bin/ruff check --no-cache evaluations/2026-12-29/ph_window_followup/gradient/*.py
```

1. [检索式](queries.csv)记录 21 个 Europe PMC 查询和 8 个补查网页查询。Europe PMC 共 760 条索引命中，含 623 个去重 PMCID，另有 1 行无 PMCID。[命中编号](query_ids.csv)固定当轮集合。网页检索只用于定位和交叉核实，不并入数据库命中数。检索为目的性抽查，不能用命中率估计全库。
2. 从标题优选普通食品蛋白、纯化蛋白、胶原和可能含原表的材料研究。核 60 篇候选 XML 加 2 项转交，21 项有逐篇判定，41 项只核关键词、表头或方法线索。另列 3 项旧 C 来源，合计 65 行。[原文清单](xml_manifest.csv)保留版本、授权入口和散列。[审查表](source_review.csv)中的 pH 字面命中包括检测缓冲液，不自动当成暴露。
3. [去重表](overlap.csv)匹配原库观测、冻结观测、来源登记与 A–F 的 37 张 CSV，核对原始表位置、材料和指标。两种新增混合物均只在 F 初筛出现。不同文章不能据此算独立亲本，同一卵清蛋白参考亲本保守合并。原库全程只读。
4. [生成脚本](gradient.py)按 [exchange.csv](../exchange.csv) 写本地读数，原文缺失留空，背景未对齐的点按独立 `context_id` 隔离。[验收脚本](checks.py)核旧键、原表、每组时温与像素。完整缓存已归档于本地 `outputs/properties/ph_window/2026-12-30/sources/gradient`。复算时将 `PH_GRADIENT_CACHE` 指向该目录。缺原文时按固定 URL 和散列回读。设置 `REFRESH_GRADIENT=1` 可查最新索引计数，不替换快照。原库、A–F 本地表和本地圆心记录是完整复算的输入。

<a id="sources"></a>
## 哪些文件可交接？

[handoff.json](handoff.json)列出公开代码、输入索引、审计摘要和校验值。仅本地的 `observations.csv` 为 53 项交换读数，`readout_detail.csv` 保留原始单元格、误差和分层，`figure_centres.csv` 保留读图坐标。授权状态按原文声明登记，未知、估读和受限资料不进入严格训练。未生成序列，未改旧库。

其他输入包括 [A–F 清单](../../ph_window_runs/artifacts.csv)、[旧 C 审查](../../ph_window_runs/C/README.md)、[原始表坐标](../../ph_window/primary/papers.csv)与来源库入口（本地 `outputs/alkali-mac-training/ephod-training/data/training.sqlite`）。各篇原刊及版本链接见 [xml_manifest.csv](xml_manifest.csv) 和 [source_review.csv](source_review.csv)。
