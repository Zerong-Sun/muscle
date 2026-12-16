# Muscle v0.4.0 多环境实测数据库

[下载固定版本（需授权）](https://huggingface.co/datasets/kongdee/muscle-properties/commit/99272daa66a1f971111d217623ee54306268c25a) · [输入校验值](../../../properties/sources/v4.json) · [前版任务与评估](../README.md)

## 覆盖变化

将 v0.3 中通过筛选的 ΔTm 与新增三类记录按亲本及变体序列 SHA-256 归并。同一亲本下的不同变体只计一次，重复实验仍保留在测量表中。

|计数|v0.3|v0.4 合并|
|---|---:|---:|
|唯一亲本序列|218|352|
|至少有两个变体的亲本|186|289|
|唯一亲本与变体组合|3,128|6,497|

共涉及 866 个 PMID。序列不同仍可能属于同一折叠，独立结构骨架数量待结构聚类核实。新增端点扩展了检索范围，原 ΔTm 和残活训练集保持原样。

## 稳定性测量

[RosettaCommons FireProtDB2 固定快照](https://huggingface.co/datasets/RosettaCommons/FireProtDB2/tree/2b198600cdaa759bb32caf211d091cf255b4bf94) 中的 ProTherm、COZYME 记录按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 转换为哈希及长表。引用时请保留原论文信息。可通过 endpoint、split、从零起算的 source_row 定位原文件行。

|端点|收录行|通过上下文检查|通过检查的亲本|多 pH 组|
|---|---:|---:|---:|---:|
|Tm|6,271|6,139|270|295|
|ΔG|5,293|5,225|173|116|
|ΔΔG|6,974|6,565|175|111|
|合计|18,538|17,929|348（去重）|522|

- stability.review_status 依次标出序列或参考位点问题 259 行、条件缺失 331 行、出处缺失 9 行和分区冲突 10 行。要求 pH，能量记录另要求实验温度。检查四类数据间的精确序列、PMID 和 DOI 跨分区重复，未排除全部同源关系或批次效应。
- context_complete 仅表示通过上述筛查。reported_value 保留上游数值。使用能量数据前仍需回查原文的单位、折叠方向和参考态。禁止将 Tm 和 ΔTm 视为可互换标签。
- multi_ph 要求端点、亲本、变体、PMID、方法、测量类别、缓冲类别和记录的温度一致。Tm 的温度字段可同时为空。盐浓度、缓冲浓度及其他协议仍可能不同。endpoint_overlap 有 7,063 个跨端点共享亲本、变体、pH 和 PMID 的键，不能据此认定来自同一样品。
- catalog_counts 单独统计 MegaScale 两个子集共 911,315 行，当前快照这些行缺失 pH 和实验温度，序列覆盖也不全，未计入 stability。

## 文献配对审计

本地 literature_readouts 新增 232 行，其中 230 行有数值。paired_conditions 按同一论文、材料、处理组、pH、温度和时长聚合，要求化学和功能各至少一个有效数值。缺失条件可能同时为空。25 组中有 15 组明确记录正处理时长。其余为对照或成品等记录。该口径不能确认同一分装样品，也不能证明同一材料在多个环境均有完整配对。未并入旧版按实验编号联结的 64 行。

|论文与表格|读数|配对组|处理|
|---|---:|---:|---|
|[Garg 等，表 I–II](https://pmc.ncbi.nlm.nih.gov/articles/PMC11880144/)|93|17|五种抗体的脱酰胺与结合，Biacore 和 MSD 分列，pH 6 的化学数据不补功能值|
|[Evans 等，表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC6748611/)|20|4|双特异性抗体成品氧化与相对结合|
|[Glover 等，表 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9519010/)|35|4|保留不匹配的处理组，两个 NB 保留原文，数值为空|
|[Pamukcu 等，表 2–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC12472202/)|84|0|37 和 50 °C 的 CE-SDS 物理完整性，重复对照只记一次|

前三篇仅保留在本地。Hub 的新增文献层只含第四篇按 CC BY 4.0 整理的 84 行，故该版 paired_conditions 为空。物理完整性不算功能测量。

## 重建与复核

从 [v0.3](../README.md) 的本地库及上游目录开始。在项目根目录使用新输出路径，需已安装 hf 和项目依赖。源文件摘要不匹配时构建会停止。

```bash
root=outputs/properties/v4
mkdir -p "$root"
hf download RosettaCommons/FireProtDB2 --revision 2b198600cdaa759bb32caf211d091cf255b4bf94 --type dataset --local-dir "$root/raw" data/subsets/mutation_{tm,dg,ddg}/{train,validation,test}.parquet
for p in 6748611 11880144 9519010 12472202; do
  curl -fLsS "https://pmc-oa-opendata.s3.amazonaws.com/PMC$p.1/PMC$p.1.xml" -o "$root/$p.xml"
done
python -m properties.catalog outputs/properties/v3/muscle.duckdb "$root" "$root/muscle.duckdb"
python -m properties.release outputs/properties/upstream "$root/hub" --thermal outputs/properties/v3/subsets --catalog "$root"
```

在 DuckDB 中复算覆盖及配对口径。

```sql
select count(*), count(*) filter (variants > 1), max(split_count) from parent_inventory;
select count(distinct (parent_hash, child_hash)), count(distinct pmid) from combined_stability_keys;
select * from catalog_summary order by endpoint, review_status;
select endpoint, count(*) from multi_ph group by endpoint;
select doi, count(*), count(*) filter (duration_h > 0) from paired_conditions group by doi;
```
