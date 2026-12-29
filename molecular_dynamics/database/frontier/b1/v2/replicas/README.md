# 1kwgA03 延长观察｜260 个后续帧补全两次停留，仍不能确认双态

2026-12-29，B1 v2。按[事前规则](PROTOCOL.md)复核 320 K、348 K。**未找到超出原五条的同协议独立副本。** 只延长原留出副本，320 K 的滞后复核转为通过，但接触特征仍不支持相同边界。348 K 的主投影未过初筛。两个条件均保留连续坐标，不能放行概率或跨态时钟。[逐项判定](results/2026-12-29/01-tail/decisions.csv)

[副本来源](#sources) · [删失与再访](#visits) · [边界与区间](#tests) · [成本与复算](#rerun) · [原件](#files)

<a id="sources"></a>
## 哪些是重复使用已有轨迹

[mdCATH 原文的 Data Records](https://pmc.ncbi.nlm.nih.gov/articles/PMC11604666/)按温度各列五个生产副本。[公开文件目录](https://huggingface.co/datasets/compsciencelab/mdCATH/tree/5e3ed8aec62b689e01751db16275fdcdbc39e47f)的 5,402 个条目只有一个文件名包含 1kwgA03，与本机 HDF5 大小、SHA-256 和原修订号一致。两个温度各只有 0–4 号。另一份不完整的本地副本未纳入。[组名、长度和来源](inputs/source.json)

[本地 726 行核对](results/2026-12-29/02-source/screen.csv)覆盖 A2 基础表和 B2 增量中本域两个温度的记录。10 行为已有的接触记录，139 行为不同协议的短片段或参考，另 577 行不提供可比的连续轨迹。[B3 对三个起点的复验](../../../b3/v2/upstream/README.md)和 [E1 批处理](../../../e1/README.md)也没有同协议长副本。这个范围不能排除未公开的数据。

本次复验仍需每个温度至少 3 条独立长副本。候选来源须交付新运行号、独立初速或独立随机流证明、与原平衡末态的关系、温度、ACEMD 与 CHARMM22* 显式水协议、至少 400 个相隔 1 ns 的帧。固定 v1 原投影和全部阈值，由 B1 重新计算三条完整副本的再访和时间尺度分离。不同力场的本机短复验只评价局部响应。

<a id="visits"></a>
## 原观察窗中没能看见的退出，后来出现了吗

原窗结束时仍在持续的停留称为右删失，原数据只给出时长下限。320 K 原有三次右删失，续读后确认其中两次退出。

0、1 号只使用原 400 帧拟合。2、3、4 号分别从帧号 400 起续读，单条内前后连贯，不跨副本拼接。主投影沿用[已有权重](../../v1/results/2026-12-29/03-md/states.json)。其余设置由原训练输入重新生成，先逐项复现两个条件的 26 条旧判定，再计算新的观察窗。

| 温度 | 副本 | 追加帧数 | 原窗右删失的驻留，ns | 追加确认 / 换侧 / 再访次数 |
|---|---:|---:|---|---:|
| 320 K | 2 | 50 | ≥104，续后仍 ≥154 | 0 / 0 / 0 |
| 320 K | 3 | 50 | ≥68，第 427 号帧退出，合计 96 | 2 / 2 / 2 |
| 320 K | 4 | 50 | ≥63，第 404 号帧退出，合计 68 | 2 / 0 / 0 |
| 348 K | 2 | 20 | 原窗无已确认的右删失访问 | 1 / 0 / 0 |
| 348 K | 3 | 50 | 同上 | 1 / 1 / 1 |
| 348 K | 4 | 40 | 同上 | 2 / 0 / 0 |

[按副本核对](results/2026-12-29/01-tail/continuations.csv) · [事件](results/2026-12-29/01-tail/events.csv) · [续段逐帧投影](results/2026-12-29/01-tail/points.csv)。表中采用 `extended`，时间从每次进入起算，帧号从零开始。348 K 的 2 号在帧 398、399 进入核心，帧 400 才够三帧确认，回填后观察到至少 21 ns。六条轨迹在各自新末帧仍有未退出的访问。新增的 3 次再访分布在两个温度各一条原副本中。

<a id="tests"></a>
## 观察变长后，哪些边界仍然不稳

三条副本的共同窗口分别延长到 450、420 帧，首末相距 449、419 ns。348 K 的其余 50 帧只用于上面的逐条追踪。下表按[原有删失和松弛定义](../../v1/VISITS.md)报告主坐标两侧估计及 95% 整副本重采样描述区间，范围仅反映这三条副本的差异。

| 温度与主坐标侧 | 驻留中位数，ns | 松弛时间，ns | 驻留 / 松弛 |
|---|---:|---:|---:|
| 320 K · 0 | 45［40–65］ | 2［1–3］ | 22.5［13.33–65］ |
| 320 K · 1 | 25［18–25］ | 1［1–1］ | 25［18–25］ |
| 348 K · 0 | 19［17–44］ | 2［2–3］ | 9.5［7–22］ |
| 348 K · 1 | 16［7–25］ | 1［1–1］ | 16［7–25］ |

- **320 K。** [8 ns 滞后变体](results/2026-12-29/01-tail/lifetimes.csv)中较小的比值区间下限从 2.50 升至 6.75，超过 3。换接触特征后，较差一侧标签交并比从 0.590 升至 0.630，未到 0.65。中央窗帧数与较小侧窗之比为 0.675，也未降到 0.50。
- **348 K。** [主模型中央比](results/2026-12-29/01-tail/variants.csv)从 0.642 升到 0.671，8 ns 滞后组与主标签的较小交并比仅 0.187。延长后，接触组单独通过仍不能确认分态。

**批次敏感性。** 以各轨迹最后 400 帧一起计算溶剂可及表面积，再只追加未用部分。与前窗重合的 2,140 帧，接触和表面积以外的几何列全部一致，表面积有 49 个分段均值不同，最大相差 0.011 nm²。保留旧窗口原值不变。另把尾段单独成批计算，六条轨迹的主标签和两温度联合判定均未改变。[提取核验](inputs/extraction.csv) · [分批对照](results/2026-12-29/01-tail/continuations.csv)

<a id="rerun"></a>
## 花费和复算

[提取](inputs/source.json)为 33.565 墙钟秒、17.865 CPU 核秒。[投影与统计](results/2026-12-29/01-tail/run.json)为 1.274 墙钟秒、0.456 CPU 核秒，含[逐温度计时](results/2026-12-29/01-tail/costs.csv)。[来源核对](results/2026-12-29/02-source/run.json)为 0.337 墙钟秒、0.141 CPU 核秒。均未使用 GPU。原模拟、网络、开发调试和环境准备未计入，货币成本未知。归档的尾段特征共 58,978 字节。

[另一次重建](results/2026-12-29/03-rebuild/source.json)用固定修订号的元数据和同一份 HDF5，耗时 54.451 墙钟秒、19.008 CPU 核秒。与首轮相比，压缩特征逐字节一致，[提取表](results/2026-12-29/03-rebuild/extraction.csv)除计时外所有列一致。相同的压缩特征只保留[一份](inputs/tails.npz)。不同版本的浮点计算和压缩库可能影响字节级复现。

从仓库根目录执行。测试需要 NumPy 和 PyArrow，在新临时目录复算两批结果，核对来源、区间、标签和输出散列。仅复算投影时不需要 PyArrow。

```sh
r=molecular_dynamics/database/frontier/b1/v2/replicas
VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B "$r/test_replica.py"
work=$(mktemp -d)
VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B "$r/followup.py" "$work/tail"
.venv/bin/python -B "$r/inventory.py" "$work/source"
```

若从 HDF5 重建，下列命令只下载一个结构域。若已有按 [v1 输入说明](../../v1/FEATURES.md#rebuild)校验过的 `1kwgA03.h5`，可直接用它替代第二个下载步骤。实测 Python 3.11.5、NumPy 1.24.3、h5py 3.9.0、MDTraj 1.11.1.post2。使用固定修订号的公开元数据，输出到新目录。

```sh
r=molecular_dynamics/database/frontier/b1/v2/replicas
work=$(mktemp -d)
rev=5e3ed8aec62b689e01751db16275fdcdbc39e47f
curl -fsSL "https://huggingface.co/api/datasets/compsciencelab/mdCATH/revision/$rev?blobs=true" -o "$work/meta.json"
curl -fsSL "https://huggingface.co/datasets/compsciencelab/mdCATH/resolve/$rev/data/mdcath_dataset_1kwgA03.h5" -o "$work/1kwgA03.h5"
OMP_NUM_THREADS=1 python -B "$r/extract.py" "$work/1kwgA03.h5" "$work/meta.json" "$work/rebuilt"
cmp "$r/inputs/tails.npz" "$work/rebuilt/tails.npz"
```

<a id="files"></a>
## 原件与实现

[原文件校验表](../../../sampling/source.csv) · [A2 records.parquet](../../../a2/v1/results/2026-12-29/run-01/records.parquet) · [B2 segments.parquet](../../../b2/v1/results/2026-12-29_B2_001/segments.parquet) · [v1 判据](../../v1/PROTOCOL.md) · [追加方案散列](protocol.sha256) · [extract.py](extract.py) · [inventory.py](inventory.py) · [followup.py](followup.py) · [test_replica.py](test_replica.py)。沿用 [mdCATH 的 CC BY 4.0 来源和加工说明](../../v1/FEATURES.md#sources)。
