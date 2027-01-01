# B1 第十一轮｜MDposit 默认轨迹重现旧数据，新增短模拟不符合原条件

2027-01-01。核对 1kwgA03 的公开原件、独立运行与全体系平衡末态。**320 K、348 K 各新增 0/3 条。** 找到两条可直接核验的线索。MDposit 的默认轨迹与旧轨迹逐帧高度吻合，另一库的独立模拟温度和时长不符。保留连续坐标，本轮未启动新模拟。

[逐帧比对](#frames) · [其他模拟](#short) · [受限目录](#limits) · [下一步](#next) · [复查与来源](#sources)

<a id="frames"></a>
## MDposit 的 25 个副本是否独立

按 [MDposit 接口](https://mdposit.mddbr.eu/api/rest/docs/)查 PDB 1KWG、UniProt O69315 和完整 50 位序列。[前两种查询](results/2027-01-01/mdposit.csv)各命中两个项目，序列只命中 [MD-A009JM](https://mdposit.mddbr.eu/api/rest/v2/projects/MD-A009JM)。[另一个项目](results/2027-01-01/projects.csv)对应 1kwgA02。

- [原始项目记录](https://mdposit.mddbr.eu/api/rest/v2/projects/MD-A009JM?raw=true)列出 25 条、共 11,140 帧，各条的温度标签、长度与 799 原子维度均能[逐一对应原 HDF5](results/2027-01-01/mapped.csv)。[项目级温度字段为 310](results/2027-01-01/record.csv)，与逐条标记的五档温度冲突，含义待核实。未将它当作新增温度或新运行。项目列出溶剂原子数为 0，[文件类型](results/2027-01-01/file_types.csv)中没有可辨认的全体系重启文件。
- 实取[默认 XTC 轨迹](results/2027-01-01/retrieval.csv)。对每帧 799 个原子去平移并作不允许镜像的刚体配准，与两个目标温度十条旧轨迹从首帧开始对齐。[逐条误差](results/2027-01-01/default_xtc.csv)中，320_rep1 对原件 320/0 共 450 帧，均方根偏差中位数 0.000500 nm，最大 0.000511 nm。其他九条在各自重叠帧的中位数均超过 0.25 nm。
- 由此判断默认副本与原轨迹相符。其余 24 条只核查元数据，未逐帧等同。没有新增独立运行或随机流的证明。

<a id="short"></a>
## 另一批模拟为何不能补入长轨迹

[transferable-cg 的数据说明](https://huggingface.co/datasets/abpark/transferable-cg/blob/747609d1fe49d5ca60b59d6e0e5569592ec12717/README.md)及[十个匹配文件](results/2027-01-01/cg_files.csv)证实该域在四个子目录中。初始构象取自 320 K，重新模拟用 300 K 和不同的力场。FM 与 SM 每段生产分别为 3 和 20 ns，即使把多段放在一个文件中，也无法提供同一条连续 400 帧、间隔 1 ns 的独立生产轨迹。另两组利用骨架固定的模拟估计平均力。

[四份配套结构](results/2027-01-01/cg_topology.csv)字节摘要一致，各有 799 个原子，无水记录。已核实不符的条件足以排除，未下载约 1.3 GB 的[全套文件](results/2027-01-01/dry-run.txt)。[IAR 条目](https://iar.center/datasets/mdcath)仍指向原库。另一份 MDposit 文件目录未按标识命中文件名，PDBe 关联实验接口返回 404，均不推断为没有存档。[目录回执](results/2027-01-01/leads.csv)

<a id="limits"></a>
## 还缺哪些证据

[hf 复查](results/2027-01-01/hub.csv)显示骨架库仍需授权。mdCATH 原件 238,432,356 字节，摘要不变。[11,140 帧回放](results/2027-01-01/replay/run.json)六张输出表与[第十轮](../v10/results/2027-01-01/replay/)逐字节一致。十个生产盒中重新放入公开带水结构时，[每盒皆有 195 对水氧间距小于 2 Å](results/2027-01-01/restart.csv)，不能认定该结构可用于重启。这项检查不评价已保存生产轨迹的碰撞。

[Harvard 文件及数据集检索](results/2027-01-01/directories.csv)八次返回 429，同机构 DataCite 四词均零命中。[MDRepo 全量快照](results/2027-01-01/nightly.csv)三次连接失败。[公开接口](results/2027-01-01/calls.csv)能核实的[五条域记录](results/2027-01-01/mdrepo.csv)均回指原件，每条仅保留 799 个溶质原子。没有取得受限下载内容。

<a id="next"></a>
## 什么时候复验

数据组优先追踪有原始日志的新增运行和能证明与原批次配套的全体系平衡末态。任一温度有三条独立副本时，按[原接收条件](../v2/intake/README.md#input)核对生产起点、原子次序、随机流和连续时间，冻结后复验再访、尺度分离及边界稳定性。不得拼段或混温。

<a id="sources"></a>
## 如何复查

[原论文](https://www.nature.com/articles/s41597-024-04140-z) · [MDposit 查询](pointers.py) · [坐标对齐](archive_check.py) · [补查目录](leads.py) · [配套结构](topology.py) · [复验入口](../v2/intake/intake.py)。使用 Python 3.11、NumPy、h5py、MDTraj、requests、hf 和 curl，网络回执以本次存档为准。在本目录执行。

```sh
w=$(mktemp -d)
mkdir "$w/cache" "$w/out"
for m in ../v10/hub ../v9/directories ../v9/nightly; do python "$m.py" "$w/cache" "$w/out"; done
python ../v10/mdr.py "$w/cache" "$w/out/calls.csv"
for m in ../v9/review pointers archive_check leads topology; do python "$m.py" "$w/cache" "$w/out"; done
python ../v2/intake/intake.py "$w/out/replay" --replay --reference "$w/cache/compsciencelab/data/mdcath_dataset_1kwgA03.h5"
```
