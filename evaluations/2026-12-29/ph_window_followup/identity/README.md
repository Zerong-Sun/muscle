# 受测分子身份复核｜102 项旧身份中 16 项有作者报告的完整链

按[第二批协议](../protocol.md#gates)复核 2026-12-29 冻结的 17 项研究。15 个抗体构型和 1 个商品主链可定位至作者报告的完整链组成。其余 86 项能核到实际受测实体。16 项均在同一保守隔离组内，尚不能据此验证跨亲本泛化。本次只补身份，新增实测读数为 0。[复算结果](audit.json)

[完整链](#chain) · [其他样本](#other) · [连接与分组](#join) · [如何验收](#run) · [输入与来源](#source)

<a id="chain"></a>
## 哪些证据支持完整链？

- **Siegmund 等的 15 个构型**。原文的表达、处理步骤及[表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12407640/#t0003)逐一对应 15 个名称。[补充说明 SM1025](https://pmc-oa-opendata.s3.amazonaws.com/PMC12407640.1/KMAB_A_2553622_SM1025.docx)的文档主体第 27 段明确将所有构型的完整序列指向另附文件。再经论文附件关系找到 SM1024，核对 3 个仅重链、12 个重轻链构型和旧 D 的 30 个处理组。27 条链记录去重后含 15 种重链和 3 种轻链，共享 Fc 区。原文许可为 CC BY-NC 4.0。过滤后组成和处理前后回收各用自己的分母。
- **Kronsbein 等的一个受测制剂**。[正文 §4.1](https://doi.org/10.1016/j.ijbiomac.2026.152614)指定唯一抗体商品，[补图 S19](https://ars.els-cdn.com/content/image/1-s2.0-S0141813026025419-mmc1.docx)明确该商品的两条链。核对图中 900 格，663 格有字。文字识别定位 629 格，628 格与旧商品参考一致。逐格排除自身后，用同图已识别字形的最近 1、3、5、7 个邻居分别投票，四次均为 663 格一致。参考链只用于最后比对。此为印刷图核对，未证明实际批次的逐分子末端和糖型。[原始 mmc5 表](https://ars.els-cdn.com/content/image/1-s2.0-S0141813026025419-mmc5.csv)共 64 个实验编号，旧 A 覆盖其中 48 个编号，3,552 个表格位置的编号、温度、pH 和数值逐格吻合。

两项均只通过作者报告主链的身份条件。若问题要求实物批次的确切加工或修饰组成，合格数为 0。A 的读数和 D 的处理组应分列。身份核实不改变使用许可、读数质量、重复观测或独立性判定。

<a id="other"></a>
## 其余材料能确认到哪一层？

- [Lu 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC6343770/)把所有样本重表达为 IgG1。旧 A 的 57 个读数逐条按原表编号、名称与数值核对 S1、S2、S5A、S5B，再将 48 对可变区核对附件工作簿和本地库。四个名称在其他受测系列中也出现，共名无法证明全链相同。补表缺完整恒定区及连接边界。
- [Okuda 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC13112020/)的两种构建按补表 S3 对回 12 个非零时间读数。另加标签的结合试验材料与模拟输入不补齐浓度试验所用链。[Hong 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC12736099/)区分购入、内部制备两种样品，不能从药品名称补全链。
- 鸡卵清蛋白的 [7 种重组样品](https://pmc.ncbi.nlm.nih.gov/articles/PMC2895244/)和 [A1 制备物](https://doi.org/10.1074/jbc.M305926200)可定位至实验。保留旧成熟链重建结论，后选晶体和参考加工区间不足以确定起始溶液的全部链。其余匿名样品、商业面板和批次证据逐研究列于[来源表](sources.csv)。
- **另外复核 C 的 5 个候选和 B 的 4 个配置**。[三类卵清蛋白起始制备](https://doi.org/10.1271/bbb.67.830)及[两类有批号的白蛋白](https://pmc.ncbi.nlm.nih.gov/articles/PMC6155906/#molecules-22-00034-t003)各保留一个对照。B 按[制剂与脂质状态](https://pubs.rsc.org/en/content/articlehtml/2024/ob/d4ob01289e)、[补表 S2](https://iris.uniroma1.it/bitstream/11573/1722304/1/DelGiudice_supplementare_An-albumin_2024.pdf)及[归档数据](https://doi.org/10.5281/zenodo.13169259)区分 4 个配置，涉及 3 个商品号、2 个物种，回连 230 个阶段记录。这 9 项均只核到实体，未计入 H 的 102 项。

<a id="join"></a>
## 如何连接旧表并防止泄漏？

本地 `identity.csv` 保留 H 的原始 `study, material` 和顺序。按这两列一对一连接。`old_identity` 保留原分类。`entity` 表示论文明确将产品、构建或研究内代号与实验对应。`chain` 另要求完整链组成和直接关联。`reference` 仅指外部参考，`unknown` 表示无法定位样品。本批后两类均为 0。旧等级与新等级口径不同，不把所有变化计成新增合格样本。

`alias` 是可识别的实验名，`alias_group` 是同名或同亲本排查线索，禁止据此合并读数。`parent_group` 供保守隔离。H 中 92 个免疫球蛋白相关样本、8 个卵清蛋白样本和 2 个受体构建分别隔离。补充白蛋白按同一近缘组隔离，仍保留物种。组内可能有不同亲本，组间独立性需要按任务另核。

本地 `additional.csv` 用研究、材料、配置标识 B/C 项。`record_links.csv` 以来源层和旧键连接 A 读数、D 处理组、B 阶段或 C 候选与对照。D 的原键由 `reference_id` 和 `exposure_ph` 以 `@` 拼接。4,217 个映射键中，A、D 的 3,977 个与旧 H 清单完全一致。

<a id="run"></a>
## 如何复算与验收？

在原项目根目录用 Python 3.11、NumPy 1.24.3、SciPy 1.11.1、Pillow 12.3.0 及 Tesseract 5.5.3 运行。需要本地未裁剪库、附件及第一批交付。脚本只读旧库，原链在内存中核对。版本或识别结果变化引起断言失败时需重核原图。

```sh
D=evaluations/2026-12-29/ph_window_followup/identity
OUT=$(mktemp -d)
python -B "$D/build.py" --out "$OUT"
for file in identity.csv additional.csv record_links.csv sources.csv audit.json handoff.json
do
  cmp "$D/$file" "$OUT/$file" || exit 1
done
```

[核表代码](check_evidence.py)复核关键附件和原始表格。[映射代码](build.py)应用逐研究人工判断并检查主键、分级和计数。复跑不自动替代对正文方法及制备描述的阅读。验收以所有断言通过、六个文件逐字节一致为准。

<a id="source"></a>
## 输入与来源

[20 项来源与定位](sources.csv) · [文件摘要和验收](audit.json) · [交接清单](handoff.json) · [第一批交付索引](../../ph_window_runs/artifacts.csv) · [独立性预案](../../ph_window_runs/H/protocol.md)

本地原件名称与相对路径见验收文件的 `inputs`。原文、受限逐项表及序列不随公开摘要分发。部分出版商附件可能限制自动访问，可从论文页核对附件编号。
