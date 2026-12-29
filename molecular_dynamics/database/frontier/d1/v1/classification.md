# D1 拆分核验｜五个结构域只能分成四组

2026-12-29，按 [classification.csv](classification.csv) 中的 CATH 同源超家族或拓扑分组，两种拆分完全相同。[1kwgA03](https://www.ebi.ac.uk/pdbe/api/mappings/cath/1kwg) 与 [1gcyA02](https://www.ebi.ac.uk/pdbe/api/mappings/cath/1gcy) 共享超家族 2.60.40.1180，必须一起留出。各域的不同温度、轨迹、候选与衍生样本跟随母结构。仅逐域留出会让上述两域互相泄漏，也不能把家族与拓扑当作两次独立验证。

[核验过程](#check) · [使用限制与来源](#source)

<a id="check"></a>
## 怎样确认域与本地序列一致

按完整域编号查 PDBe 的 CATH 映射，取前三段作为拓扑、四段作为同源超家族。用 PDBe 的 A 链序列按 `seq_start` 至 `seq_end` 截取，两端均包含，从 1 计数。逐项与 [本地五域 PDB](../../internal/data/) 和 [Villin 首模型](../../generation/villin_four_19001.pdb) 的 Cα 序列核对，六项完全相同。表中保留了大写单字母序列的 SHA-256 和原作者残基编号。1e8rA00 与 1kloA01 的作者编号起点分别为 20 与 11，不能直接用来截取序列。

[mdCATH 预印本第 3 节](https://arxiv.org/html/2407.14794v1) 按 CATH 4.2.0 的 S20 名单选域。D1 另用 CATH 4.3.0 对照 PDBe 的映射，五域编号分别见 [1ha8A00 原表](https://download.cathdb.info/cath/releases/all-releases/v4_3_0/cath-classification-data/cath-domain-list-v4_3_0.txt)、[1E8R](https://www.rcsb.org/annotations/1E8R)、[1KLO](https://www.rcsb.org/annotations/1KLO)、[1KWG](https://www.rcsb.org/annotations/1KWG) 和 [1GCY](https://www.rcsb.org/annotations/1GCY) 的 CATH 栏。CATH 整表下载超时，仅采用已完整读出的 1ha8A00 行，另四项按 RCSB 已发布的 4.3.0 注释核对。多域链只取 PDBe 指定的区间。

<a id="source"></a>
## 哪些结论仍不能据此得出

[Villin N68H 的 35 个残基与 1YRF A 相同](https://www.ebi.ac.uk/pdbe/api/pdb/entry/molecules/1yrf)，[RCSB 注释](https://www.rcsb.org/annotations/1YRF) 有 Pfam PF02209，未查到该链的 CATH 映射。保留空值，不能当作第五个已核实的超家族。序列匹配也不能证明模拟从该晶体结构出发。分组只说明本地已知 CATH 编号不重叠，未排除其他结构近邻、预训练暴露或历史调参。

- [本地五域原始文件清单 source.csv](../../sampling/source.csv) · [序列提取 sources.py](../../a2/v1/sources.py) · [PDBe API](https://www.ebi.ac.uk/pdbe/api/doc/)
- [CATH，Sillitoe 等，CC BY 4.0](https://www.cathdb.info/download) · [分类摘录与逐域源链接 classification.csv](classification.csv)
