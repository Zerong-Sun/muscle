## v0.5 同材料三联实测

[提取方法、来源与验收](https://github.com/Zerong-Sun/muscle/tree/main/evaluations/2026-12-17/triplets)

triplets 有 81 个材料工况，按研究内样品标签或实验编号联结化学、SEC 和 SPR。triplet_changes 为 70 对差值，方向为目标减参考。差值共享原始读数，不能当成独立重复。端点、分母和单位见各行 endpoint 字段。仅用于回顾性分析。

- [Kronsbein 等](https://doi.org/10.1016/j.ijbiomac.2026.152614) 补充表 mmc5 的 64 个既有实验。54 对只改变一项记录因素，其中 22 对跨设计，筛选 cross_design=false 可保留同设计的 32 对 pH 比较。
- [Giddens 等](https://doi.org/10.3389/fmolb.2022.789973) 15 个样品。SEC 来自补充表 S7，氧化来自图 4，F 肽相对结合来自图 6B 或正文。read_margin 为人为设定的读图容差（百分点），零表示无需读图。差值的容差按两端相加。测量本身的不确定度另计。
- [Walton 等](https://doi.org/10.3390/antib14020031) 表 3–5，参照和光照样品各一组。排除色谱分离峰。

以上按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 转录、读图、对齐并计算差值。请保留作者及原文出处。其他本地资料未上传。
