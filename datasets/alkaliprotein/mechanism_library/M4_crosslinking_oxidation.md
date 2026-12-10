# M4 Crosslinking / oxidation

代码 [m4_crosslink_oxidation.py](../mechanisms/m4_crosslink_oxidation.py) · 规则 [m4_crosslink_oxidation.json](../validation/mechanisms/m4_crosslink_oxidation.json) · 文献见 [文库说明](README.md#m4-crosslinking--oxidation)

单位是残基。交联走消除–加成两步：先由 M3 生成脱氢丙氨酸，再由亲核侧链加成上去。只有 M3 在同一条链上报告了脱氢丙氨酸或甲基脱氢丙氨酸，亲核残基才计分。本身就是中间体的残基不再当亲核体。M4 只读取 M3 的中间体，不把 M3 的分数再加一遍。

| 规则 | 档 | 条件 | 依据 |
| --- | --- | --- | --- |
| Lys → 赖氨酸丙氨酸 | elevated | M3 中间体存在 | Friedman 1999、1984 |
| Cys → 羊毛硫氨酸 | elevated | M3 中间体存在 | Friedman 1999、Nashef 1977 |
| His → 组氨酸丙氨酸 | context | M3 中间体存在 | Friedman 1999 |
| Arg → 鸟氨酸丙氨酸 | context | M3 中间体存在 | Friedman 1999、1984 |
| Met、Cys、His、Tyr、Trp、Phe 氧化 | context | 工况声明有氧化剂 | Grassi 2019、Li 1995、Torosantucci 2014 |

没有中间体时，交联候选列出并标 `depends_on_m3_intermediate`，分数取慢侧底线。抑制因素（含巯基氨基酸、亚硫酸钠、氨、ε-NH₂ 酰化等）只在文档中说明，没有进入规则。

氧化在碱性条件下是伴随反应，不等同于 NaOH 主路径，所以工况没有写明氧化剂时不计分。六个残基同档，因为综述没有给出可迁移的排序。溶剂可及面积还没有接入：有坐标时也不按 SASA 区分埋藏和暴露的残基，这一项记为未实现。交联也只要求同一条链上有中间体，没有用距离筛选配对。Sankar 2018 的 Met 位点读数是 CC BY-NC-ND，不进版本库，只作方法入口。
