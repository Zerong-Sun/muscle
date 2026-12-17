# 同材料多环境三联实测 · v0.5.0

[固定快照](https://huggingface.co/datasets/kongdee/muscle-properties/commit/4ce285c0b8f5e8dbe6cdee409bb7ed4b85d13a06) · [生成与复核](../../../properties/triplets.py) · [测试](../../../tests/test_triplets.py)

每行取同一研究、同一材料和同一处理编号或标签的一个化学端点、一个物理完整性端点和一个功能端点。结合读数只衡量所列结合功能。各研究的 SEC 峰、结合量纲、参考标准均可能不同。无需插值、模拟或跨论文拼接。每对变化取目标减参考。百分比之差单位为百分点，KD 和比值保留原单位。读数可以重复参与比较，差值不能计作新实验。

|研究与定位|工况（含参照）|比较|联结及口径|
|---|---:|---:|---|
|[Kronsbein 等，mmc5](https://doi.org/10.1016/j.ijbiomac.2026.152614)|64|54|曲妥珠单抗，按 run 联结 LC N30 脱酰胺、SEC HMW、SPR HER2。与 [原始补充表](../../../properties/sources/kronsbein.csv) 逐行核对|
|[Giddens 等，图 4、6B 和补充表 S7](https://pmc.ncbi.nlm.nih.gov/articles/PMC9035890/)|15|15|NISTmAb RM 8671，按样品标签联结 M101 氧化、SEC 单体、SPR F 肽结合。14 组相对 Bex，另列 32 h 同时长对照|
|[Walton 等，表 3–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC12015860/)|2|1|mAb1 参照与光照，M252 氧化、SEC 单体、SPR FcγRIIa。四个色谱分离峰排除，参照批次未证实|
|[Glover 等，表 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9519010/)|4|3|曲妥珠单抗，基线及三个处理，Met255 氧化、SEC HMW、HER2 KD。时间或配方错配的两组排除|
|[Tesaro，表 13–16](https://patents.google.com/patent/WO2021126657A1/en)|3|3|Dostarlimab 同批次，未处理、碱组起点和第七天。N311 脱酰胺、SEC 单体、细胞活性。只选等号实测值|

本地 88 行、76 对，后两项仅本地。Hub 81 行、70 对，前三项按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 转录、读图、联结及计算差值。相对 v0.4 新增 Giddens 和 Walton 共 17 行，其他 71 行重新整理自已有资料。处理标签、工况或批次相同不能证明同一分样，跨论文同名材料也保持独立。

## 32 对同设计比较

Kronsbein 的 54 对在 pH、温度、tBHP、葡萄糖、光照中恰有一项记录不同，时长相同。跨 moderate / harsh 设计的 22 对单独标记，包含 pH 8 对、温度 2 对及其他三项各 4 对。其余 32 对覆盖 64 个不同 run。较高 pH 减较低 pH 的范围如下，均为百分点。

|pH|对数|N30 脱酰胺|SEC HMW|HER2 相对结合|
|---|---:|---:|---:|---:|
|4 → 7.5|8|11.1 至 41.4|0.4 至 3.2|−19.4 至 −2.9|
|5 → 7.5|8|11.9 至 39.5|0.3 至 1.9|−21.9 至 −7.2|
|5.5 → 8|8|16.6 至 52.9|0.2 至 2.1|−21.3 至 −2.7|
|5.5 → 9|8|40.5 至 91.7|0.9 至 13.4|−41.7 至 −17.0|

例如 run 21 → 9，N30 从 3.1% 到 41.0%，HMW 从 0.1% 到 0.4%，结合从 101.4% 到 85.5%。这是单篇研究中的联合变化。未记录的缓冲组成等因素可能混杂，无法据此分离修饰和聚集对结合的因果贡献。

## 读图与追溯

[图像坐标表](../../../properties/sources/giddens.csv) 按 NISTmAb 标签与补充表一一匹配，原表 CPA 行序与图不同。图 4A、4B 的 0/100 刻度分别在 y=217/8 和 211/8，图 6B 在 205/18。对柱顶坐标线性换算、取整，给每个读图值预设 ±2 个百分点的读图容差。Nox 0.5 h、32 h 结合值采用正文 94.6%、53.7%。接近零的读图值不能解释为未检出。SEC 全部来自表格。read_margin 为 0 仅表示无需读图，差值取两端容差之和。容差不表示统计误差。CPA 和 Nox 的处理背景不同，Bex 是归一化参照，不能将全部比较看成单因素对照。

## 复现

从项目根目录执行。私有快照需要访问权限。构建会验证输入 SHA-256，输出需为新目录。原始来源摘要保存在 triplet_inputs。若已按 [v0.4](../catalog/README.md) 建好本地库，可额外执行最后一行。

```bash
r=outputs/properties/v5
mkdir -p "$r"
hf download kongdee/muscle-properties --type dataset --revision 99272daa66a1f971111d217623ee54306268c25a --local-dir "$r/base"
s=https://pmc-oa-opendata.s3.amazonaws.com
for i in 4 6; do curl -fsSL "$s/PMC9035890.1/fmolb-09-789973-g00$i.jpg" -o "$r/fig$i.jpg"; done
for i in 9035890 12015860; do curl -fsSL "$s/PMC$i.1/PMC$i.1.xml" -o "$r/$i.xml"; done
curl -fsSL "$s/PMC9035890.1/DataSheet1.docx" -o "$r/DataSheet1.docx"
python -m properties.triplets "$r/base" "$r" "$r/hub"
python -m properties.triplets outputs/properties/v4/muscle.duckdb "$r" "$r/local" --private
```

```sql
select a.sample, b.sample, a.ph, b.ph, c.chemical_delta, c.physical_delta, c.functional_delta
from triplet_changes c
join triplets a on c.study_id=a.study_id and c.reference_id=a.sample
join triplets b on c.study_id=b.study_id and c.target_id=b.sample
where c.comparison='ph' and not c.cross_design order by a.ph, b.ph, a.sample;
```
