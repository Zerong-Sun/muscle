# B3 第二轮独立复测，3 个隐藏参照均通过单帧提名前提

2026 年 12 月 29 日。首轮的 3 个隐藏构象都未满足搜索端的单帧提名前提。本轮另取 4 个蛋白质家族，先由评测者核对参照自身能否过关，再封存答案。**3 道构象题包括 2 道跨条件挑战和 1 道同一核磁共振数据集中的模型差异，另有 1 道近同态对照。** 这组题检验特定几何差异的恢复能力，没有独立的同条件溶液双稳态真值。两轮的题目筛选条件不同，应分开报告。

[题目与条件](#cases) · [前提与评分](#gate) · [复算和来源](#sources)

<a id="cases"></a>
## 这四道题分别能检验什么

本页只供预测冻结后核验。搜索端仅取 [public/](public/) 中的四组匿名 Cα 坐标，单位 nm。下表各条目都取作者链 A。坐标范围由起点决定，核对同编号的残基名逐一相同，无内部缺口。实验条件见各条目和[原始坐标归档](sealed/sources.tar.gz)的 REMARK 200、210、350 和 465。

| 题号 | 起点 → 隐藏参照 | 坐标范围 | 证据与限制 |
|---|---|---|---|
| x01 | [1NMV](https://www.rcsb.org/structure/1NMV) 模型 1 → 2 | 1–163 | 人 Pin1，溶液核磁共振（NMR），300 K，pH 6.6。依次取同一次提交的前两个模型。域间相对取向差异也可能来自实验约束不足，不能据此认定有两次独立观测或转换 |
| x02 | [193L](https://www.rcsb.org/structure/193L) → [1IEE](https://www.rcsb.org/structure/1IEE) | 1–129 | 鸡蛋清溶菌酶，两个独立晶体条目的近同态对照。pH 分别为 4.3 和 4.5，衍射温度分别缺失和 110 K。两参照相近不能排除其他真实状态 |
| x03 | [4AKE](https://www.rcsb.org/structure/4AKE) → [1AKE](https://www.rcsb.org/structure/1AKE) | 1–214 | 腺苷酸激酶，跨条件几何挑战。前者无 AP5，后者含 AP5。原件所列生物组装分别为二聚体和单体，本次只取单链。采集温度和 pH 待核实 |
| x04 | [1CLL](https://www.rcsb.org/structure/1CLL) → [1CFD](https://www.rcsb.org/structure/1CFD) | 4–147 | 钙调蛋白，含钙晶体 → 无钙溶液 NMR。物种来源不同，原件中 148 位的 SEQRES 相同。起点两端合计缺 4 位，只取已观测区段。采集温度和 pH 待核实 |

选择依据是结构来源、序列、可观测范围和事先给定的提名前提。同一题内没有把配体、离子或晶体接触编码到搜索输入。跨条件结果不能解释为同环境自发跃迁。x01 与 x04 的 NMR 模型都不能确定唯一的域间空间关系。

<a id="gate"></a>
## 精确的隐藏结构本身能否得到提名

[独立检查脚本](criteria.py) 只用原始参照。去掉首尾各 3 个 Cα，以不含镜像的刚体配准计算均方根偏差（RMSD）。在同一内部区段取序列下标相差至少 4 的残基对。A 中距离至多 0.77 nm 且 B 中至少 0.83 nm 记为失去，反向记为新增。A 中距离至多 0.77 nm 的接触，若在 B 中仍不超过 0.95 nm，计入保留数。保留允许一定松动，可能和失去重合。

正题要求 RMSD 至少 0.15 nm，失去和新增合计至少 3 对，保留比例至少 70%，全链非相邻 Cα 最小距离大于 0.25 nm，且链连续。下表取自 [criteria.csv](criteria.csv)。表中比例仅用于核实选题前提。

| 题号 | RMSD（nm） | 失去 / 新增（对） | 保留 / 初始（对） | 非相邻最小距离（nm） | 参照通过 |
|---|---:|---:|---:|---:|---|
| x01 | 1.151870 | 16 / 6 | 297 / 310 | 0.382865 | 是 |
| x02 | 0.025432 | 0 / 0 | 243 / 243 | 0.419076 | 否，符合对照预期 |
| x03 | 0.720010 | 21 / 40 | 354 / 360 | 0.402979 | 是 |
| x04 | 1.068402 | 45 / 25 | 181 / 204 | 0.415226 | 是 |

[提取脚本](prepare.py) 要求连续编号、相邻 Cα 间距为 0.28–0.40 nm。x03 的两份原件在第 86–87 位均有 CISPEP 记录，即顺式肽键。这里保留原始短间距。检查的是精确参照的几何前提，不保证搜索算法可达，也不代表独立复验通过。

[判分程序](judge.py) 仅替换[首轮判分程序](../panel/judge.py)中的题号列表，沿用[原几何阈值和对照含义](../panel/README.md#test)。正题必须同时满足全段到 B 的 RMSD 不超过 0.14 nm、较 A 更接近 B、活动区误差不超过原始差异的 60%。对照返回真表示仍在近同态邻域。[反例校验](checks.csv) 检查起点、参照、仅变链端和镜像，另用刚体变换检查坐标系不变性。

<a id="sources"></a>
## 如何独立核对归档和来源

从本目录执行。前两条命令分别核对[封存清单](seal.sha256)及反例、逐题复算提名前提。后续命令把原件解压到临时目录，检查每份原件的 SHA-256，再重建数组逐一比对。若要联网重建，在另一个未使用的输出目录执行 [prepare.py](prepare.py)，去掉 `--source` 及其参数。原件发生变化会中止重建。

```sh
/usr/bin/python3 -B check.py
/usr/bin/python3 -B criteria.py
tmp=$(mktemp -d)
tar -xzf sealed/sources.tar.gz -C "$tmp"
/usr/bin/python3 -B prepare.py "$tmp/rebuilt" --source "$tmp"
diff -r public "$tmp/rebuilt/public"
for file in sealed/*.npy; do cmp "$file" "$tmp/rebuilt/$file" || exit 1; done
```

[check.py](check.py) 离线复核文件一致性。该摘要不能证明进程之间有强制访问隔离。[sources.csv](sources.csv) 记录 RCSB 元数据请求地址、检索时间与原始 PDB 文件摘要。[归档](sealed/sources.tar.gz) 包含 [1NMV.pdb](https://files.rcsb.org/download/1NMV.pdb)、[193L.pdb](https://files.rcsb.org/download/193L.pdb)、[1IEE.pdb](https://files.rcsb.org/download/1IEE.pdb)、[4AKE.pdb](https://files.rcsb.org/download/4AKE.pdb)、[1AKE.pdb](https://files.rcsb.org/download/1AKE.pdb)、[1CLL.pdb](https://files.rcsb.org/download/1CLL.pdb) 和 [1CFD.pdb](https://files.rcsb.org/download/1CFD.pdb)。只读 ATOM 中备用位置为空或 A 的 Cα，坐标由 Å 除以 10 换算为 nm。
