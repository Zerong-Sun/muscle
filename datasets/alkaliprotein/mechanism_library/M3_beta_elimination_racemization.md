# M3 β-elimination / racemization

代码 [m3_elimination.py](../mechanisms/m3_elimination.py) · 规则 [m3_elimination.json](../validation/mechanisms/m3_elimination.json) · 文献见 [文库说明](README.md#m3-β-elimination--racemization)

单位是残基。Volkin & Klibanov 1987 在 100 °C 下给出胱氨酸 β-消除的一级速率常数：pH 8.0 为 0.8 ± 0.3 h⁻¹，pH 6.0 为 0.06 ± 0.02 h⁻¹。工况恰为 100 °C 且 pH 为这两个点时，半衰期 ln 2 / k 用 M1 的曲线换成分数。两点之间不插值：速率从 pH 6 到 pH 8 上升，所以 pH 6–8 之间至少取 pH 6 那一点的分数（9.36），作为下界。pH 4–6 没有转录的速率，取 `high` 档。这样分数不会在两个实测点之间反而下降。

| 规则 | 档 | 适用工况 | 产生的中间体 |
| --- | --- | --- | --- |
| 胱氨酸，Volkin 速率点 | 半衰期换算 | 100 °C，pH 6.0 或 8.0 | 脱氢丙氨酸、过硫化物 |
| 胱氨酸，Volkin 两点之间 | pH 6 速率作下界 | 100 °C，pH 6–8 | 同上 |
| 胱氨酸，Volkin 区间 | high | 100 °C，pH 4–6 | 同上 |
| 胱氨酸，稀碱 | elevated | pH ≥ 10 | 同上 |
| Cys，硫醇状态未知 | context | pH ≥ 10 | 脱氢丙氨酸 |
| 游离 Cys | context | pH ≥ 10 | 脱氢丙氨酸 |
| 磷酸化或糖基化 Ser/Thr | elevated | pH ≥ 10 | Ser 为脱氢丙氨酸，Thr 为甲基脱氢丙氨酸 |
| Ser/Thr | context | pH ≥ 10 | 同上 |
| Asp 后接 Ser 或 Val 的消旋 | elevated | pH ≥ 7 | 无 |
| Asn/Asp 琥珀酰亚胺消旋 | context | pH 5–12，高于 12 按外推 | 无 |

胱氨酸只有在坐标中 SG–SG ≤ 2.5 Å，或调用方声明二硫键时才算。坐标里同一模型其他链的 SG 也会核对，链间二硫键（如抗体 Fab 轻重链之间）同样算胱氨酸，位点带 `interchain_disulfide: true`。被评分的链出现插入码时直接报错，不猜编号。没有这两种信息时，Cys 记为状态未知，只给 `context` 档。工况未写 pH 时，只有琥珀酰亚胺消旋照常计分（与 M1 同样在 pH 7.4 测得），其余规则状态为 `requires_declared_exposure`。Florence 1980 的速率常数在订阅原文中，这里只用到它的结论：被攻击的是溶剂可及的二硫键。pH ≥ 10 的门槛是本仓库对「强碱」的操作化。

Asn/Asp 消旋与 M1 共用琥珀酰亚胺中间体，这些位点带 `couples_with: M1` 标记，但不把 M1 的半衰期拷进 M3。

适用的规则会把中间体交给 M4。超出工况的命中不产生中间体。

不可计算：其余手性残基的消旋速率（Friedman 1985、Masters 1979、Liardon 1983、Bada 1972）只核对了题录。
