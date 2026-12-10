# M2 Backbone cleavage / hydrolysis

代码 [m2_cleavage.py](../mechanisms/m2_cleavage.py) · 规则 [m2_cleavage.json](../validation/mechanisms/m2_cleavage.json) · 文献见 [文库说明](README.md#m2-backbone-cleavage--hydrolysis)

单位是肽键。所引文献都没有能搬到任意肽键上的速率，所以每条规则只给一个预先声明的序数档：`context` 2.5、`elevated` 5.0、`high` 7.5。没有规则命中的肽键取慢侧底线。蛋白分是全部 N−1 根肽键分数的平均值，单残基链没有 M2 分。

| 规则 | 档 | 适用工况 | 依据 |
| --- | --- | --- | --- |
| Asn–Pro，氨处理 | elevated | 声明氨、pH ≥ 7 | Tarelli 2003，沿用现有序列复核 |
| Asp–Pro | elevated | pH 4.0–5.5 | Li 2009：四种 Asp-X 中最快，且不服从 Arrhenius |
| Asp–X | context | pH 0.3–10 | Oliyai 1993 |
| Y–Asp | context | pH 1–10 | Oliyai 1994，只报告了 Pro 换 Gly 的对比 |
| Asn–Ser | elevated | pH ≥ 7 | 现有序列复核来源 |
| Gly–Gly、Gly–Ser | high | pH ≥ 7 | Noll 1974，经 Vlasak 2011 转述 |
| Xaa–Ser | elevated | pH ≥ 7 | Noll：约为 Xaa–Thr 的 3 倍 |
| Xaa–Thr | context | pH ≥ 7 | Noll |
| IgG 铰链 SCDKTHT 窗口 | context | pH 5.2–10 | Cordoba 2005；Cohen 2007 经转述 |

Noll 的读数只在 pH 12.6、30 °C 一个点上，原文尚未读到，`content_basis` 为 `secondary_citation`。pH ≥ 7 的门槛是本仓库的操作化，JSON 中记为 `applied_gate: true`。

一根肽键命中多条规则时取最高档。超出规则工况的命中会列出，但不计分。工况未写 pH 时按档计分，状态记为 `exposure_unspecified`。只有声明了工况才适用的规则（如氨处理）不会因为工况缺失而计分。

不可计算：无催化肽键水解的基准速率（Radzicka 1996、Smith 1998）只核对了题录。
