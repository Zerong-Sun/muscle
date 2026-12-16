## v0.4 新增多环境证据

[方法、字段与复算](https://github.com/Zerong-Sun/muscle/tree/main/evaluations/2026-12-17/catalog)

- stability 收录 18,538 条 Tm、ΔG、ΔΔG 分项记录，来自下列 RosettaCommons FireProtDB2 同版三个子集中的 ProTherm 与 COZYME，按 CC BY 4.0 转换序列哈希、添加出处索引及质量标记。请引用原始 PMID。保留原数值和符号，能量口径须按原文核对。17,929 行为 context_complete，仅表示字段与分区检查通过。
- multi_ph 为上述记录的 522 组跨 pH 检索索引。条件分类相同不保证实验协议一致。复合任务不得直接沿用各自拆分。与 thermal 合并去重有 352 个亲本序列摘要。
- literature_readouts 为 [Pamukcu 等 2025 表 2–5](https://doi.org/10.3390/ph18091267) 的 84 条 CE-SDS 物理完整性读数，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 转录并合并重复对照。均值及标准差使用峰面积百分比。仅限本地的其他文献没有上传。
- 原 64 个实验宽表和酶残活训练表保持不变。新增数据不代表独立的功能实测或已验证的耐受性。

## v0.3 热转变
