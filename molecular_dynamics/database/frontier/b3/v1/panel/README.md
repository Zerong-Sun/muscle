# B3 独立判分用 5 道晶体结构题检验隐藏构象

**以下内容仅供冻结预测后的复核。** 2026 年 12 月 29 日，从 7 个蛋白质结构数据库（PDB）条目整理了 3 道同一晶体内可区分的构象题和 2 道跨条目的近同态对照。评测者在看到任何预测前选定题目和容差。搜索端只取 [public/](public/) 中的匿名起点。只有几何匹配和独立复验均通过的结果，才可以作为复核候选。这里的晶体结构不提供溶液稳态、占比或跃迁时间的真值。

[题目与限制](#cases) · [如何判分](#test) · [选择记录](#record) · [复算与来源](#sources)

<a id="cases"></a>
## 哪些差异值得检验

表内每对均为同一条氨基酸序列的连续区段。温度为 PDB 文件 REMARK 200 中的衍射数据采集温度，不能当作溶液模拟温度。距离为去掉两端各 3 个 Cα 后做刚体配准的均方根偏差（RMSD）。链号取作者标记，数值见 [checks.csv](checks.csv)。

| 题号 | 晶体条目和方向 | 取用残基 | 采集温度与 pH | RMSD（nm） | 解释限制 |
|---|---|---|---|---:|---|
| q01 | [1GUD](https://www.rcsb.org/structure/1GUD) A → B | 1–288 | 100 K，8.0 | 0.119353 | 同晶体的两种开合姿态。原件含锌离子，单链 Cα 不表示金属与晶体接触 |
| q02 | [1UBQ](https://www.rcsb.org/structure/1UBQ) A → [1UBI](https://www.rcsb.org/structure/1UBI) A | 1–76 | 两条记录均未注明，待核实 | 0.009161 | 泛素近同态对照。实验制备不同，不能假定环境相同 |
| q03 | [1R2R](https://www.rcsb.org/structure/1R2R) C → B | 2–248 | 100 K，8.5 | 0.099394 | 同晶体局部环变化。两链都缺第 1 位，天然组装为二聚体。简化模型省去伙伴链、镁离子与二甲基亚砜，仅检验局部几何 |
| q04 | [1BA2](https://www.rcsb.org/structure/1BA2) A → B | 1–271 | 90 K，7.0 | 0.157211 | 同晶体的不同开合姿态，两链均为原件中的同一变体。没有推断野生型的行为 |
| q05 | [1EJG](https://www.rcsb.org/structure/1EJG) A → [3NIR](https://www.rcsb.org/structure/3NIR) A | 1–46 | 均为 100 K，7.0 | 0.006135 | Crambin 近同态对照。两条记录都按同一备用位置选项取 Cα。3NIR 还含乙醇 |

同一晶体的不同链有各自的晶格环境，不是独立实验重复。对照只表明这两个参照很接近。若方法另报新状态，可记录为对照上的告警，尚不能据此认定自然界只有一个状态。题目数量和结构类型都不足以估计跨家族泛化。

<a id="test"></a>
## 什么算一次几何命中

[judge.py](judge.py) 接收题号与形状为 `(批量, 残基数, 3)` 的坐标，单位 nm。先去掉首尾各 3 位，再以平移和保持手性的旋转使全段 RMSD 最小。把 A 配准到 B 后，偏移至少 0.15 nm 的位置组成评测区。该区域及 B 坐标均只供事后判分。

- 若 A、B 全段 RMSD 至少 0.09 nm，且评测区不少于 4 位，题型为 `positive`。候选到 B 的全段 RMSD 必须不超过 0.14 nm 且严格小于到 A 的值。沿用整段对 B 的配准，评测区 RMSD 还须不超过该区域原始 A、B 差异的 60%。三项同时满足才返回真。
- 若 A、B 全段 RMSD 至多 0.03 nm 且最大单点偏差小于 0.10 nm，题型为 `control`。返回真表示候选到隐藏近同态参照的全段 RMSD 不超过 0.10 nm，即仍在已知邻域。该标志不能算作发现新状态。
- 其余题型为 `unknown`，不计命中。三个题型的第三个返回量都为逐帧到隐藏参照的全段 RMSD，单位 nm。

这些容差是本轮几何辨别的操作定义。有效性、连续驻留、独立重启和再访需另检。用参照自身做的[反例校验](check.py)表明，3 道构象题均接纳 B 及其刚体变换，均拒绝 A 与仅移动 A 链端的样本。5 道题均拒绝 B 的镜像。校验数据不参与方法排名。

<a id="record"></a>
## 选题和判据如何确定

2026 年 12 月 29 日，评测者先查 PDB 条目、核对链号与残基序列，用仅含 Cα 的参照比较活动范围。候选 [1URP](https://www.rcsb.org/structure/1URP) 的同晶体差异很小，与 1BA2 混配又有序列差异。[1Z15](https://www.rcsb.org/structure/1Z15) 和 [2LIV](https://www.rcsb.org/structure/2LIV) 取出的残基序列不完全相同。[1R2S](https://www.rcsb.org/structure/1R2S) 的完整同长链之间差异很小，改选同文献的 1R2R。筛选依据只来自参考结构。该组是有目的地选出的几何题。

初版把活动区域下限设为最大单点偏差的一半且至少 0.10 nm，在 q03 只保留 3 位，无法覆盖整个局部环。验封前统一改用固定 0.15 nm，q01、q03、q04 分别有 58、11、123 位满足条件。此调整只看了参照和人工反例。判据为本批参照所设，外部重复需保持不变。

北京时间 22 时 07 分生成匿名起点，22 时 09 分确认 [seal.sha256](seal.sha256) 包含评分程序、起点、参照、来源表和反例结果。清单自身 SHA-256 为 `e69f804d6d5e7e240543b04df43e61041e35422a6a6d5705b5b6e16f346df4f2`。同机按角色分离，摘要用于核实内容一致，不能证明进程间的访问隔离。

<a id="sources"></a>
## 如何复核题目与原件

从本目录执行。第一条命令只检查本地封存文件和反例。后续命令在临时目录解包 PDB 原件，按 [sources.csv](sources.csv) 逐项核实源文件 SHA-256，再重建两组坐标。若要联网复核，去掉 `--source` 选项及其参数，在新目录运行。上游字节有变化时停止并保留现有版本。

```sh
/usr/bin/python3 -B check.py
tmp=$(mktemp -d)
tar -xzf sealed/sources.tar.gz -C "$tmp"
/usr/bin/python3 -B prepare.py "$tmp/rebuilt" --source "$tmp"
diff -r public "$tmp/rebuilt/public"
for file in sealed/*.npy; do cmp "$file" "$tmp/rebuilt/$file" || exit 1; done
```

[prepare.py](prepare.py) 只取首模型中 ATOM 记录的 Cα，备用位置为空或 A。保留原作者编号，坐标由 Å 除以 10 转为 nm。拒绝编号中断、重复位置、序列不匹配或相邻 Cα 间距不在 0.36–0.40 nm 的样本。

[原始坐标归档](sealed/sources.tar.gz) 包含 [1GUD.pdb](https://files.rcsb.org/download/1GUD.pdb)、[1UBQ.pdb](https://files.rcsb.org/download/1UBQ.pdb)、[1UBI.pdb](https://files.rcsb.org/download/1UBI.pdb)、[1R2R.pdb](https://files.rcsb.org/download/1R2R.pdb)、[1BA2.pdb](https://files.rcsb.org/download/1BA2.pdb)、[1EJG.pdb](https://files.rcsb.org/download/1EJG.pdb) 和 [3NIR.pdb](https://files.rcsb.org/download/3NIR.pdb)。归档在验封后由已核验的 7 份源文件无损打包。元数据查询地址和检索时间以 [sources.csv](sources.csv) 为准。
