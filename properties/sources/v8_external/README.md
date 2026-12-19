# v0.8 外部资料库　43 篇新增原文中 9 篇可做热稳定性主比较

2026 年 12 月 18 日，新增 43 篇研究论文、39 份补充材料。主分析取得 9 篇的 27 个热稳定性比较。新增的结合活性证据主要来自不同检测平台和曲线估读，不能当成相同实验的独立重复。详见[复验结论](../../../evaluations/2026-12-18/v8/README.md)。

**目录**　[筛选](#intake)　[热测量](#heat)　[结合功能](#binding)　[更新与原件](#files)

<a id="intake"></a>

## 哪些论文进入了数据室

[四组 PubMed 检索](queries.csv)分别返回 69、20、67 和 14 条，去重后有 158 条。按题名、文献类别和标识完整度初筛剩 113 条。结合网页检索和 Undermind 语义检索，人工选取 72 个 PubMed 命中及 5 个补查标识。该过程以寻找可直接复算的数据为目标，未做系统综述，不据此估计领域中的成功率。

[77 项候选](screen.csv)中，23 项不满足开放或文件完整条件，3 项未通过来源或元数据过滤，8 项因范围、材料或潜在重复风险未纳入。保留的 [43 篇](papers.csv)均取得 PMC 开放原文，下载时未标撤稿。按 DOI、PMID、PMCID、规范化题名与旧表比对，核对 XML 内的标识。27 篇附有共 39 份文件，原文与补充材料共 82 份，均有校验摘要。图件单列。授权方式按各篇题录及原文核实。

[逐篇判读](review.csv)按读数进入的位置分类。10 篇有热相关数值，其中 1 篇仅报告温差。1 篇有竞争结合效价表，3 篇有结合曲线，其余 29 篇提供背景或不满足本轮比较条件。题录表的 screened 表示采集时的状态，最新状态在数据库 v8_catalog。

<a id="heat"></a>

## 哪些表格能提供实测温差和半衰期

[thermal.csv](thermal.csv) 的 47 个位置包括 37 个主分析位置、4 个仅提供温差的位置、2 个无法测量的时间、2 个正文仅给降低方向的位置和 2 个端点名称冲突的位置。主分析位置中有 10 个组内参照。材料编号只用来回查原表，原始单位和误差字符串单独保留。下表各链接指向原论文。

| 原始位置 | 比较数 | 复核要点 |
|---|---:|---|
| [表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5286519/) | 5 | 半衰期在 60 °C 测量，材料曾按残余活性初筛 |
| [表 1 及脚注 b](https://pmc.ncbi.nlm.nih.gov/articles/PMC7821111/) | 3 | 取热转变温度，跳过固定时长失活温度 |
| [表 2 和补表第 9 页](https://pmc.ncbi.nlm.nih.gov/articles/PMC8461973/) | 2 | 两个无法测量值未填零 |
| [表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9986629/) | 6 | 排除固定时点残活百分比 |
| [表 2 与正文第 29 段](https://pmc.ncbi.nlm.nih.gov/articles/PMC11380507/) | 4 | 两个温度共用一组转变温度。表末行正文误标风险，两个比较都隔离 |
| [表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11685841/) | 1 | 三种方法只取表中第一项。另两项不能视为独立材料 |
| [表 3 与图 1b](https://pmc.ncbi.nlm.nih.gov/articles/PMC4839689/) | 3 | 以正文直接报告时间为准，另两条下降只作图估读 |
| [表 1 与图 4c](https://pmc.ncbi.nlm.nih.gov/articles/PMC12112969/) | 1 | 从小时换算成分钟 |
| [图 2、4B 相应正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9490058/) | 2 | 温度和时间均取原文直接给出的数值 |
| [表 1 与图 3 相应正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8091735/) | 另 3 | 仅用报告的温差另行核算，空缺的绝对温度不回填 |

[图 1b 原件](../../../outputs/properties/v8/documents/20261218v8/open/PMC4839689/pone.0154036.g001.jpg)纵轴 0 和 100 分钟对应像素 900 和 513。对两项正文只给方向的柱高取 2 像素偏差，约为 0.52 分钟。估读约为 20.4 和 26.9 分钟，均低于正文的参照 59 分钟。[估读坐标](thermal_graph.csv)仅用于方向检查。最右柱的高度与正文 87.5 分钟也有差别，因此禁止将图的柱高当成全表精确值。[另一篇的 Tm 定义](https://pmc.ncbi.nlm.nih.gov/articles/PMC3503730/)取决于何时损失一半活性，已与结构转变测量分开。

<a id="binding"></a>

## 如何处理时间与标准品分母

[竞争结合原表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC7132411/)中，冷藏行第 2 至 4 天的空白横跨三列。解析时展开列宽，保留每个[未测格](binding.csv)。同组第 0、7、14 天分别为 96%、101%、97%。按评估方案另算相对本组第 0 天的变化。室温仅有第 0、1、7 天，不与等距组汇总。

[三篇图形资料](../v8_chem/README.md#extra)原分母为标准品。原始百分比保持不变，复验中的同组零时归一化仅用于检查历史校正能否迁移。只有月数没有小时的 9 个图点保留在库内。估读区间按图坐标构造，不能解释成实验误差。

<a id="files"></a>

## 如何复算、更新和回查原件

资料维护人员在项目根目录执行以下命令。前三个程序使用上期已有的下载环境和文献客户端，读取同批缓存，复查原件时不会重复下载已有的完整文件。若只需要核对已交付的版本，直接执行末行。新检索要使用新日期批次和单独的候选清单，不能沿用旧搜索命中位置。发现撤稿或版本变化，先隔离关联结果并保留原件，待重新核定后再发新版。

```bash
export NCBI_SKILLS="$HOME/.codex/plugins/cache/openai-curated-remote/life-sciences-literature/0.1.5/skills"
export PYTHONPATH=.:properties/sources/v6_literature:properties/sources/v8_external
outputs/properties/v6/cache/env/bin/python properties/sources/v8_external/discover.py
outputs/properties/v6/cache/env/bin/python properties/sources/v8_external/collect.py
outputs/properties/v6/cache/env/bin/python properties/sources/v8_external/index.py
.venv/bin/python properties/sources/v8_external/extract.py
.venv/bin/python -m properties.review_v8 --check
```

[检索 discover.py](discover.py) · [候选 candidates.txt](candidates.txt) · [下载 collect.py](collect.py) · [编目 index.py](index.py) · [数值提取 extract.py](extract.py) · [表格位置 table_index.csv](table_index.csv) · [原件索引 documents.csv](documents.csv) · [图件索引 figures.csv](figures.csv) · [全部原文及补充文件](../../../outputs/properties/v8/documents/20261218v8/open/)
