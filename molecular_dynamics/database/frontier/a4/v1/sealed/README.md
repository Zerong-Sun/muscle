# A1 暴露复核｜12 道盲题中 4 道有近邻，暂不主张零样本泛化

2026 年 12 月 29 日，北京时间。独立评测端对照 A2、D1 和 B3 的既有资料，发现 **4/12 道盲题需要复核**。其中 3 道触发结构近邻，[3 道触发序列近邻](results/2026-12-29/run-01/sequence.json)，两类重叠 2 道。另有 3 道题的两个结构都在历史截止日后公开。所有题目的预训练暴露仍未知，日期和相似度均不能单独证明模型从未见过某个样本。

[近邻与分组](#screen) · [截止日](#dates) · [过程与复算](#replay) · [原件](#sources)

<a id="screen"></a>
## 哪些题目应当留在同一组

[匿名汇总](results/2026-12-29/run-01/audit.json)覆盖 12 道盲题，两端均核对。6 道端点公开的路径题排除在分母外。先检查相同结构编号、已知 UniProt 来源、完整序列、完整截短，再检查序列及结构近邻。前四项均未发现直接重合，20 份盲题来源中有 1 份缺少 UniProt 登记。分类不全，不能排除其余同源关系。

| 结构相似度阈值 | 直接触发结构近邻的题数 | 盲题内部相连的题对数 | 盲题内部连通组数 | 连同序列与间接关系需复核的题数 |
|---|---:|---:|---:|---:|
| 0.45 | 10 | 4 | 8 | 11 |
| **0.50，主判据** | **3** | **2** | **10** | **4** |
| 0.55 | 3 | 2 | 10 | 4 |

- **对照范围。** [A4 公开九域](../inputs/panel.csv)与 [A2 的 Villin](../../../a2/v1/classification.csv)各取起点。另按 [A1 先前试题清单](../../../a1/v1/exclusions.csv)核验本机 B3 三批 19 个坐标文件，读取其 70 条模型链，每个残基只取空标记或 A 备用位置。每个盲题端点与这 80 个参考逐一比较，再对 66 对盲题各做四种端点配对，共 1,920 + 264 = 2,184 次结构比对。对照资料含开发和评测记录，检出近邻不证明某模型确实训练过该结构。
- **序列。** 使用完整链序列或登记的域序列。枚举无缺口错位，再补一次允许插入和缺失的局部比对，取首个最优解，使用 BLOSUM62，开缺口 −10、延长 −1。配对位点数至少覆盖短链的 80%，其中相同残基至少占 30%，任一算法越线即复核。两项各触发 2 题，只有 1 题相同，合计 3 题。短链可能偶然接近，这是一项筛查。
- **结构与分组。** [TM-align](https://zhanglab.comp.nus.edu.sg/TM-align/TMalign.pdf)以可见 Cα 坐标比对，单位 Å。按两条链各自可见长度归一化后取较大的 TM 分数，沿用 [A4 分组方案](../protocol.md#split)。一个较短局部片段也可能触发。任一信号成立就连边，盲题之间取传递闭包。组内一题与对照相连则整组复核。以后训练和评测不得拆开组内成员。该表不公布分组成员、两端差异或逐题命中。

<a id="dates"></a>
## 初次公开日期能排除哪些暴露

[日期汇总](results/2026-12-29/run-01/cutoff.json)按 **2002 年 12 月 31 日** 截断。20 个来源中，16 个在截止日或之前首次公开，4 个在之后公开。9 道题两端都早，3 道题两端都晚，混合和无法判断均为 0。此处使用首次公开时间，未使用论文时间或分子最早研究时间。

最初仅有封包内的修订日期。根据 [wwPDB 的 REVDAT 定义](https://files.wwpdb.org/pub/pdb/doc/format_descriptions/Format_v32_letter.pdf#page=44)，后续修订不能确定首次公开时间。主审计的 20 条未定只描述这一步。随后用独立进程下载 [RCSB 全部现行编号](https://data.rcsb.org/rest/v1/holdings/current/entry_ids)和[检索接口](https://search.rcsb.org/)中首次公开不晚于截止日的完整目录，分别为 265,176 和 19,387 条，核验后者是前者的子集。九个公开域与 [PDBe 日期](../inputs/panel.csv)的截止日分类全部一致。封存编号只在本机与这两份目录比较。没有向远端提交盲题编号。若编号不在现行目录，保留未知。

<a id="replay"></a>
## 怎样区分公开核验和评测端复算

| 北京时间 | 所做检查 | 结果 |
|---|---|---|
| 23 时 10 分至 23 时 13 分 | 比对 A1 密文、A4 起点、B3 来源摘要和链号。独立取回 10 条 PDBe 映射 | 九个共同域的原响应摘要与 A4 一致。补入 Villin。盲题来源中一份缺少母体映射 |
| 23 时 14 分至 23 时 18 分 | 首轮结构和序列筛查，另以 0.45、0.55 检查阈值敏感性 | 首轮进程内墙钟 219.91 秒，主阈值标记 4 题。加入映射交叉检查后独立重算 |
| 23 时 18 分至 23 时 19 分 | 现行目录初次地址返回 404。核对 [RCSB 文件服务](https://www.rcsb.org/docs/programmatic-access/file-download-services)后改用完整目录地址 | 两份目录本机只读存档。日期核验重跑一致 |
| 23 时 22 分 | 全部 2,184 次结构比对重跑，另用 [sequence.py](sequence.py) 复核序列并集 | 三档结果一致。重跑用时 361.76 秒，进程 CPU 121.38 秒。无缺口与允许缺口的触发对象有差异 |

在仓库根目录执行以下命令，只核验公开输入和汇总内部关系。使用 Python 3.11 与 NumPy，汇总不替代密钥复算。

```sh
m=molecular_dynamics.database.frontier.a4.v1.sealed
.venv/bin/python -m "$m.run"
.venv/bin/python -m "$m.dates"
.venv/bin/python -m pytest tests/test_dynamic_sealed_a4.py
```

评测端另需本机 B3 原件、A1 密钥、两份通用目录及 tmtools 0.3.0、Biopython 1.88、cryptography 50.0.1、NumPy 2.4.6。原运行的 B3 位置为 `molecular_dynamics/database/frontier/b3/v1`，在独立检出中可用 `--b3` 指定。以下三条均不联网。前两条产生新结果时须用 `--create` 写入新文件，拒绝覆盖。

```sh
private=p0/private/dynamic-a1/2026-12-29
.venv/bin/python -m "$m.run" --key "$private/run-01.key"
.venv/bin/python -m "$m.dates" --key "$private/run-01.key" --catalog "$private/a4"
.venv/bin/python -m "$m.sequence" --key "$private/run-01.key"
```

若需核验上游更新，用 `.venv/bin/python -m "$m.archive" 新目录` 重新下载通用目录，或用 `.venv/bin/python -m "$m.parents" 新文件.csv` 刷新公开对照的母体映射。下载进程不需要密钥。新目录及其来源摘要可能随时间改变，不得替换原存档。

<a id="sources"></a>
## 哪些原件支持复核

- [run.py](run.py) · [dates.py](dates.py) · [archive.py](archive.py) · [parents.py](parents.py) · [parents.csv](parents.csv) · [九域独立映射](../inputs/accessions.csv) · [起点](../inputs/starts.npz)
- [A1 研究记录](../../../a1/v1/RECORD.md) · [封存输入](../../../a1/v1/results/2026-12-29/run-01/answers.fernet) · [旧试题来源与摘要](../../../a1/v1/exclusions.csv) · [A4 研究方案](../protocol.md)
