# 压力、处理顺序与模拟资料复核　哪些读数可以配对

2026 年 12 月 18 日，按 v0.6 的压力与分子动力学检索标签复核 29 篇。19 篇提取了表格数值，6 篇待补证，4 篇只作背景。**压力实验仍缺与模拟同材料、同配方、同处理史的功能测量。** 在这批文献中另找到 4 篇可补入热稳定性对照的研究。检索标签不代表论文一定提供模拟数据。

**目录**　[热转变与失活](#heat)　[压力与物性](#pressure)　[模拟与活性](#md)　[复算与来源](#sources)

<a id="heat"></a>

## 哪些热稳定性记录能进入比较

[thermal.csv](thermal.csv) 的 41 个表格位置中，16 个同时有可用的失活半衰期和热转变温度，6 个未测半衰期，1 个只报下限，18 个存在温度冲突。按同一篇、同一组材料、同一失活温度和同一热转变测法匹配参照，得到 11 个非参照比较。这两项检测的测量环境可能不同，不能解释为同管测定。

| 原表 | 可用比较数 | 取舍 |
|---|---:|---|
| [表 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13763107/) | 5 | 游离巯基比例按材料单列。空白未补值 |
| [表 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC6383135/) | 3 | 仅保留无甲苯组，分两个失活温度。其余组的溶剂比例不匹配 |
| [表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC9105970/) | 2 | 分开记录扫描温度和失活测量条件 |
| [表 3 及方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC9778158/) | 1 | 两个时间尺度差异大，单独检查去掉这篇后的结果 |
| [表 1 与方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC10883975/) | 0 | 表题及结果为 95 °C，方法为 90 °C。保留原始秒数并换算分钟，分析温度留空 |

<a id="pressure"></a>

## 哪些物性数据要保留配方和顺序

[readouts.csv](readouts.csv) 有 489 个原表位置，其中 462 项为已报告的实验数值，15 项为模拟值，9 项缺报，3 项配方冲突。每行的 `locator` 可回到表格位置。比例、速率和时长的单位与分母分开保存。

- [乳清复合凝胶表 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11353826/)中三个配方各有四种压力，保留核磁测量与电泳组分。斜线表示原表未报。
- [流变与二级结构表 1、3、4](https://pmc.ncbi.nlm.nih.gov/articles/PMC8916044/)末档浓度分别出现 0.75% 与 0.7%。三项流变数值标为 `formulation_conflict`，暂不跨表连接。
- [乳清水解物表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5302329/)分别报告两组各 35 个峰的相对面积。峰号不能直接用作肽的身份。
- [处理顺序原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9689503/)已在上期核查，沿用 [physics.csv](../v6_literature/physics.csv)，不重复计入本批。先后两步的 pH 也要相同，才能减少顺序和酸碱条件的混杂。

<a id="md"></a>

## 为什么模拟值没有并入活性标签

[结构偏移表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC4133394/)提供 6 项均方根偏差，描述模拟结构相对参照的位移。[修饰与水解研究表 1、4](https://pmc.ncbi.nlm.nih.gov/articles/PMC8899502/)提供 9 项模拟回转半径，描述结构的空间分布。后者的水解活性按各自最适条件测定。材料名称一致不足以确认测量条件一致。15 项均标为 `channel=simulation`。

<a id="sources"></a>

## 如何复算并查原件

资料维护人员在更新前，从仓库根目录运行 `.venv/bin/python properties/sources/v7_history/extract.py`。程序依据清单校验所用原文的 SHA-256 后重算两张数值表，逐篇判读另存。原文或判读发生变更时另开批次，保留本版。复算后按[阶段报告](../../../evaluations/2026-12-18/v7/README.md)重建并校验数据库。

[review.csv 逐篇判读](review.csv) · [extract.py 提取逻辑](extract.py) · [papers.csv 题录](../v6_literature/papers.csv) · [documents.csv 原件位置与摘要](../v6_literature/documents.csv) · [工业酶核查](../v7_enz/README.md) · [完整检索目录](../../../evaluations/2026-12-18/v7/library.html)
