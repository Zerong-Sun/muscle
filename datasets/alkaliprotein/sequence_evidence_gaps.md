# 3,942 条观测的序列证据缺口

序列复核快照有 3,326 条观测已关联序列，其中 229 条有完整受测链证据，3,097 条只有参考链或片段。剩余 616 条逐条列于核验表。观测 ID、原始读数、工况和评估准入均已与复核前的快照对照。 本地生成的逐条核验表位于仓库根目录下的 `outputs/alkaliprotein/sequence-coverage-3942/current/observations_sequence_evidence.csv`。

## 甘露聚糖酶原件勘误

WIPO 公开件 WO2018206302A1 的 PDF SHA-256 为 `c2e29ba367bdbb1cc07a01531ae0abb2d4e4ff2a07c0d27577175d54a8a94e0a`。表 3 的第 9、43、54 行均按 PDF 原图纠正转写，并用同一行的残活、HIF 和暴露工况确认对应关系。3 条只更新参考链证据，原始测量保持不变。表 2 的另外 11 条在原件上确实印有与成熟亲本不符的标记。 [表 3 第 9 行](https://patentimages.storage.googleapis.com/09/eb/a2/97b807dfaf4f5a/WO2018206302A1.pdf#page=233) · [第 43 行](https://patentimages.storage.googleapis.com/09/eb/a2/97b807dfaf4f5a/WO2018206302A1.pdf#page=234) · [第 54 行](https://patentimages.storage.googleapis.com/09/eb/a2/97b807dfaf4f5a/WO2018206302A1.pdf#page=235)

## 仍需原始材料的 118 条观测

| 来源 | 条数 | 可解决缺口的证据 |
| --- | ---: | --- |
| Yan / Evans | 81 | 匿名样品和克隆的对应表。Yan 有 70 条待核，Evans 有 11 条。计算模板、肽段质量和匿名结构不足以识别全链。 [Yan 原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6152450/) · [Evans 原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11042060/) |
| 甘露聚糖酶表 2 | 11 | 受测构建的原始编号、亲本版本或作者勘误。现有成熟亲本为 298 aa，部分原始位置超出范围，另有一些原位残基不一致。 [实验原表](https://patents.google.com/patent/US20210130743A1/en) |
| 两项淀粉酶专利 | 12 | 测定样品的成熟链及批次身份。旧 SP722 面板有 10 条。另外两条的商品名和供体信息仍缺独立佐证。 [SP722 专利](https://patents.google.com/patent/CA2308119A1/en) · [商业酶测定专利](https://patents.google.com/patent/US20210189363A1/en) |
| 依库珠单抗生物类似物 | 4 | Turgut 候选制剂的批次序列。研究仅确认该候选与原研 Soliris 的制剂及分析对照关系。 [原文 §3.1](https://www.mdpi.com/1424-8247/18/4/579) |
| PsXlnI / MaChi1 | 5 | 两条 PsXlnI 需要实际测定用克隆的读出，以区分补充表与基因组参考。三条 MaChi1 需要实际供体和受测构建的全链证据。 [PsXlnI 补充表](https://ars.els-cdn.com/content/image/1-s2.0-S1871678422000358-mmc1.xlsx) · [MaChi1 原文](https://www.mdpi.com/1660-3397/22/6/287) |
| nanoCLAMP | 2 | 图 9 的类别读数需要具体试验配基或独立构建标识。 [原始研究](https://doi.org/10.1016/j.jbc.2023.104910) |
| PelN / PL-STR | 3 | 列出实际受测的完整处理链、表达接头及末端依据。 [逐来源核对](existing_enzyme_sequence_source_review.md) |

另有 480 条工艺观测和 18 条含蛋白 A 衍生域的融合构建读数，均按既定范围保留测量和来源标识。 [融合构建来源](https://data.epo.org/publication-server/rest/v1.2/publication-dates/2025-04-23/patents/EP4541444NWA1/document.pdf)
