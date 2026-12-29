# B3 第二版隐藏构象盲测，7 道构象题中 2 道的晶体配体记录一致

2026 年 12 月 29 日，独立评测者从 65 个未用作第一版测试题的蛋白质结构数据库（PDB）条目中选出 **7 道构象题和 3 道近同态对照**。5 道构象题比较同一晶体的不同链，其中 2 道记录的配体种类、数量和占位一致，3 道的局部条件有差异。另 2 道比较同一份核磁共振（NMR）数据的不同模型。不同层次的结果应分开看。所有题都只检验结构恢复，单凭这些题无法确认溶液双稳态。

[题目与条件](#cases) · [筛选与淘汰](#selection) · [判分与反例](#judge) · [复算与来源](#source)

<a id="cases"></a>
## 哪些题有相近条件下的结构差异

**本页供预测冻结后查阅。** 搜索端只接收 [public/](public/) 的匿名起点，单位 nm。下表用原件的作者链号与残基编号。晶体的温度为衍射采集温度，NMR 为样品温度。条件见[原始文件](sealed/sources.tar.gz)的 REMARK 200、210、350、HET 和 HETATM。距离是去掉两端各 3 个 Cα 后，最优刚体配准的均方根偏差（RMSD）。[逐题数值](checks.csv) · [链与分层清单](cases.csv)

| 题号 | 起点 → 隐藏参照及残基范围 | 温度与 pH | RMSD（nm） | 判读范围 |
|---|---|---|---:|---|
| t01 | [2GZW](https://www.rcsb.org/structure/2GZW) C → D，7–206 | 298 K，7.0 | 0.091422 | 大肠杆菌 CRP，两个亚基各记录两个环磷酸腺苷，原子占位均为 1。距离接近正题下限 |
| t08 | [1F1B](https://www.rcsb.org/structure/1F1B) B → D，1–153 | 295 K，5.75 | 0.206261 | 大肠杆菌天冬氨酸氨甲酰转移酶调节亚基，两链各记录一个锌离子。原件中的突变位于另两条链。这里只取十二聚体的单条亚基 |
| t04 | [5ENV](https://www.rcsb.org/structure/5ENV) A → B，1–347 | 100 K，8.4 | 0.178353 | 酵母醇脱氢酶，从较闭合到较开放。两链配体种类相同，三氟乙醇的占位分别为 1 和 0.51 |
| t05 | [1TE6](https://www.rcsb.org/structure/1TE6) B → A，1–433 | 100 K，8.5 | 0.119710 | 人烯醇化酶，两链镁离子数和阴离子不同。原件 A 链列磷酸根，论文摘要写硫酸根，具体归属待核实 |
| t10 | [1J49](https://www.rcsb.org/structure/1J49) A → B，1–332 | 298 K，5.0 | 0.210539 | 保加利亚乳杆菌乳酸脱氢酶，两链晶格环境不同，B 有硫酸根。论文报告辅酶占位不同，坐标文件中两链的 NAD 原子均填 1。不能按等占位解释 |
| t02 | [1FKR](https://www.rcsb.org/structure/1FKR) A 链模型 1 → 2，1–107 | 两项待核实 | 0.137673 | 人 FKBP，取同一份 NMR 提交的前两个模型 |
| t07 | [1NTI](https://www.rcsb.org/structure/1NTI) A 链模型 1 → 2，1–86 | 310 K，6.5 | 0.127419 | 牛酰基辅酶 A 结合蛋白，取同一份 NMR 提交的前两个模型 |
| t03 | [1HL5](https://www.rcsb.org/structure/1HL5) A → B，1–153 | 100 K，8.0 | 0.019539 | 对照。人超氧化物歧化酶，两链各有铜和锌 |
| t06 | [7ENY](https://www.rcsb.org/structure/7ENY) A → E，4–254 | 100 K，pH 待核实 | 0.029803 | 对照。大肠杆菌 K-12 羟类固醇脱氢酶，无非水配体记录。接近对照上限 |
| t09 | [2HHB](https://www.rcsb.org/structure/2HHB) A → C，1–141 | 两项待核实 | 0.022218 | 对照。人去氧血红蛋白的两条 α 链，各记录一个血红素 |

相同的配体记录也不能消除晶格和邻链差异。NMR 模型间的差别可能来自结构约束不足，不能当作独立观测到的两个状态。近同态对照用于统计告警，不能排除这类蛋白还有其他真实构象。Cα 输入省略了配体、伙伴链及溶剂。

<a id="selection"></a>
## 65 个条目怎样产生 10 道题

评测者按常用可溶模型、晶体链间差异和可用 NMR 记录有目的地检索。未看搜索候选或命中情况。第一版未入选的候选可以复核，其中 1FKR 和 1NTI 曾在第一版选题时查过，只由评测者看到。这次没有复用第一版的试题。按蛋白身份和已识别的家族关系排重，未做全库序列聚类，不能据此声称未见折叠泛化。

1. 从[候选清单](inventory.csv)的 PDB 文件提取前两个模型，取 ATOM 记录中备用位置为空或 A 的 Cα，至少 25 位。比较同一模型内不同链，或同一链的两个模型。先按原始编号、残基名、长度与相邻间距查错。允许隐藏链在端部多至 8 位，只裁隐藏链，使其与起点逐一对应。t01 和 t05 分别去掉隐藏链末尾 2 位和 1 位。
2. [筛选明细](selection.csv)有 16 条单条目排除记录和 358 对候选。124 对编号、序列或可用范围不匹配，2 对存在编号问题，2 对相邻间距超出 0.28–0.40 nm。余下 230 对中，112 对不在所需范围，25 对符合构象题几何要求，93 对符合对照几何要求。这些配对共享条目，不能当作独立重复。
3. 25 对中排除 4 对孤立胰岛素链、1 对活动位置完全在末尾十位的 NMR 模型和 6 对旧家族。按 SCOPe 分类，[1LBI](https://www.rcsb.org/annotations/1LBI) 等乳糖操纵子阻遏蛋白核心与第一版的 [1BA2](https://www.rcsb.org/annotations/1BA2) 同属 L-阿拉伯糖结合蛋白样家族。另去掉 [4W6Z](https://www.rcsb.org/structure/4W6Z) 的 4 对，酵母醇脱氢酶优先保留配体种类匹配的 5ENV。2GZW 的 4 对只保留共同连续区段最长的 C、D 两链。最终留下 7 对。
4. 对照选择 3 个不同蛋白，优先较短、序列完整或具有共同连续片段且配体记录相同的链。每个条目最多取一对。[逐对决定与理由](selection.csv)中 A1 表示作者 A 链、模型 1。筛选是有目的选题，不代表各类结构在数据库中的比例。

<a id="judge"></a>
## 什么算几何命中

[judge.py](judge.py) 沿用[第一版判分程序](../../v1/panel/judge.py)，只改允许的题号。0.30 nm 的上界仅用于选题。判分先去两端各 3 位，用保持手性的旋转和平移配准。A、B 的 RMSD 至少 0.09 nm 且至少 4 位偏移达到 0.15 nm 才划为构象题。偏移达到 0.15 nm 的位置组成活动区。

- 构象题的候选到 B 的 RMSD 须至多 0.14 nm，且严格低于到 A 的值。沿用整段配准，活动区 RMSD 还须至多为原始区域差异的 60%。
- 若 A、B 的 RMSD 至多 0.03 nm 且最大偏移小于 0.10 nm，划为近同态对照。返回真表示候选距隐藏参照至多 0.10 nm，不能算作新状态命中。
- [反例核验](checks.csv)中 7 道构象题均接受 B，拒绝 A 和只移动 A 链端的样本。10 道题均拒绝 B 的镜像，并通过刚体变换一致性检查。模型输出的有效性、撤去引导后的存留与再访另行核验。

<a id="source"></a>
## 怎样离线复核

在本目录执行。[check.py](check.py) 核对[封存摘要](seal.sha256)、[反例结果](checks.csv)和全部筛选明细。后续命令用[原件](sealed/sources.tar.gz)在临时目录重建两组坐标。摘要用于校验文件完整性，不能证明进程间具有强制访问隔离。

```sh
/usr/bin/python3 -B check.py
tmp=$(mktemp -d)
tar -xzf sealed/sources.tar.gz -C "$tmp"
/usr/bin/python3 -B prepare.py "$tmp/rebuilt" --source "$tmp"
diff -r public "$tmp/rebuilt/public"
for file in sealed/*.npy; do cmp "$file" "$tmp/rebuilt/$file" || exit 1; done
/usr/bin/python3 -B screen.py --all --compact | cmp - selection.csv
```

[prepare.py](prepare.py) 按 [sources.csv](sources.csv) 校验 10 份 PDB 原件，坐标由 Å 除以 10 换为 nm。原件为 [2GZW.pdb](https://files.rcsb.org/download/2GZW.pdb)、[1FKR.pdb](https://files.rcsb.org/download/1FKR.pdb)、[1HL5.pdb](https://files.rcsb.org/download/1HL5.pdb)、[5ENV.pdb](https://files.rcsb.org/download/5ENV.pdb)、[1TE6.pdb](https://files.rcsb.org/download/1TE6.pdb)、[7ENY.pdb](https://files.rcsb.org/download/7ENY.pdb)、[1NTI.pdb](https://files.rcsb.org/download/1NTI.pdb)、[1F1B.pdb](https://files.rcsb.org/download/1F1B.pdb)、[2HHB.pdb](https://files.rcsb.org/download/2HHB.pdb) 和 [1J49.pdb](https://files.rcsb.org/download/1J49.pdb)。

[screen.py](screen.py) 可读取[全部 65 个条目的筛选原始行](sealed/screen.tar.gz)。压缩包只含筛选所需的 MODEL 与 Cα 原始行。[inventory.csv](inventory.csv) 同时保留全部原件的来源、文件大小和两套 SHA-256。去掉 `--compact` 后从源站逐项复查，字节发生变化时中止。
