# 抗体化学修饰与功能读数核验说明

截至 2026 年 12 月 18 日，[主表](panels.tsv)收录 7 篇论文的 75 组数据，对应 9 个研究内材料。32 组是处理后直接测量，其中 23 组以原表数值报告、材料和处理条件无已知文本冲突。它们仅覆盖 3 篇论文的 4 个材料。其余组别适合核对参照、比较分离组分和查找证据缺口。没有逐次测量的配对键或可验证的跨论文材料标识。

[可比较的范围](#compare) · [分表与质控](#quality) · [复核方法](#verify) · [原始资料](#sources)

<a id="compare"></a>
## 哪些材料可以放在一起比较

主表中 23 组满足 `role=treated` 且 `quality=reported`。下表按论文与测量方法汇总。SPR 指表面等离子体共振。CFCA 指不依赖校准曲线的活性浓度分析。

| 论文与原表 | 材料 | 处理组数 | 可比范围 |
|---|---|---:|---|
| [Diepold，表 2、3](https://pmc.ncbi.nlm.nih.gov/articles/PMC3260267/) | HER2、Mab1 | 5 + 5 | 同一 SPR CFCA 方法、相同五组温度和时长。制剂浓度、缓冲浓度及各自靶标有别。 |
| [Haberger，表 1、3、4](https://pmc.ncbi.nlm.nih.gov/articles/PMC3984323/) | mAb2 | 4 + 2 + 4 | 热处理和两组氧化面板，SPR 按各表参照响应归一。两个氧化面板的过程对照分开保留。 |
| [Hensel，表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3048405/) | recombinant IgG1 | 3 | SPR CFCA，室温未给数值。7 天对照未测结合。 |

同一研究内最清楚的比较来自 Diepold 表 2、3。40 °C、7 天后两种材料相对各自未处理参照的结合活性为 90% 和 85%，40 °C、2 个月后分别为 59% 和 22%。研究同时改变了材料和制剂，不能把差异单独归因于序列。23 组中仅这两种材料的 7 天组同时有明确的数值 pH、温度和小时数。原文按月记录的时间保留在 `arm`。

[Diepold 表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC3260267/) 中 Mab1 的 HC-Asu-99/101 各有两行。40 °C、2 个月后，LysC 消化测得 38.2%，胰蛋白酶消化测得 6.7%。两项读数在 `method` 和 `locator` 中分别标记，不能作为重复测量求均值。

另 9 组处理中，4 组的表头和结果写 25 °C，方法写 37 °C，温度留空。4 组的结果写 mAb3，SPR 方法段写 mAb2，保留冲突标记。1 组只报告相对变化。未找到同一材料跨独立实验室和测量协议的复测证据。[原表及定位](panels.tsv)

<a id="quality"></a>
## 哪些记录需要分开使用

- [panels.tsv](panels.tsv) 另有 27 组分离峰、9 组参考、4 组分离前样品、3 组过程对照。全表 666 个化学读数含限值，119 个功能读数含结合、亲和常数和相对效价。各读数保留单位和分母。一个处理组即使有多个读数也只计一次。
- [proxy.tsv](proxy.tsv) 存放 10 组电荷峰与功能读数。电荷峰百分比不能替代位点脱酰胺率。[Liu 正文表 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC11906491/)和[补表 12，第 18 页](../../../outputs/properties/v6/special/chemistry/40259_2024_698_MOESM1_ESM.pdf#page=18)
- [unmatched.tsv](unmatched.tsv) 保留 46 组单侧记录。Liu 补表 10 只列浓度，正文表 5 分第 1 和第 2 天，故分别保存 12 组化学和 20 组功能。其他记录涉及未测、基线或拟合失败，均未补零。

<a id="verify"></a>
## 如何复核和更新

数据维护者在每次入库前从仓库根目录运行 `python3 properties/sources/v6_chemistry/verify.py`。脚本校验 14 个原件的 SHA-256 摘要、[PDF 表格转录](supplement.tsv)和三个结果表。缺少原件时加 `--restore`，优先读取本轮归档，缺失时按清单下载，核对摘要后仅写入空缺文件。更新批次另存原件，复核来源与匹配规则后用 `--write` 重建结果。主键为 DOI、材料和处理组，TSV 使用标准双引号转义，两个 JSON 数组需分别读取。限值以 `relation` 为准，不能把界限当作精确值。

<a id="sources"></a>
## 原始资料

[assets.tsv](assets.tsv) 列出 8 篇 XML、6 份补充文件、原始链接、正文许可与校验值。本文献子集与本轮总库有重叠，按 DOI 和文件摘要去重。第 8 篇仅归档，未在原表发现同组定量结合读数。正文许可中的 NC 表示非商业使用限制，补充文件的复用条件需单独核对。

- [Hensel 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC3048405/) · [PMC3048405.1.xml](../../../outputs/properties/v6/special/chemistry/PMC3048405.1.xml)
- [Diepold 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC3260267/) · [PMC3260267.1.xml](../../../outputs/properties/v6/special/chemistry/PMC3260267.1.xml)
- [Haberger 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC3984323/) · [PMC3984323.1.xml](../../../outputs/properties/v6/special/chemistry/PMC3984323.1.xml)、[mabs-6-327-s01.pdf](../../../outputs/properties/v6/special/chemistry/mabs-6-327-s01.pdf)
- [Stracke 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC4622569/) · [PMC4622569.1.xml](../../../outputs/properties/v6/special/chemistry/PMC4622569.1.xml)、[kmab-06-05-972774-s001.tif](../../../outputs/properties/v6/special/chemistry/kmab-06-05-972774-s001.tif)
- [Haberger 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC4622615/) · [PMC4622615.1.xml](../../../outputs/properties/v6/special/chemistry/PMC4622615.1.xml)、[kmab-07-05-1052199-s001.docx](../../../outputs/properties/v6/special/chemistry/kmab-07-05-1052199-s001.docx)
- [Cao 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC10660493/) · [PMC10660493.1.xml](../../../outputs/properties/v6/special/chemistry/PMC10660493.1.xml)、[antibodies-12-00068-s001.zip](../../../outputs/properties/v6/special/chemistry/antibodies-12-00068-s001.zip)
- [Liu 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC11906491/) · [PMC11906491.1.xml](../../../outputs/properties/v6/special/chemistry/PMC11906491.1.xml)、[40259_2024_698_MOESM1_ESM.pdf](../../../outputs/properties/v6/special/chemistry/40259_2024_698_MOESM1_ESM.pdf)
- [Pamukcu 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC13509498/) · [PMC13509498.1.xml](../../../outputs/properties/v6/special/chemistry/PMC13509498.1.xml)、[biomedicines-14-01683-s001.zip](../../../outputs/properties/v6/special/chemistry/biomedicines-14-01683-s001.zip)
