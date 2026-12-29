# B3 第三轮复测，两道隐藏构象题均落在提名范围内

2026 年 12 月 29 日。第二轮的隐藏正题均超出 0.60 nm 的生成起点上限。评测者另选 3 个家族，按原提名前提加上距离上限筛选。**1 道跨条件开合题和 1 道核磁共振模型差异题的精确参照都满足距离与接触要求，另设 1 道近同态对照。** 范围合格只表明精确参照可获单帧提名，不能保证算法可达或结构可稳定停留。三轮题目按不同条件筛过，结果应分开看。

[选题与限制](#sample) · [判分与反例](#check) · [复算与来源](#sources)

<a id="sample"></a>
## 三道题分别检验什么

预测冻结后再查阅本页。搜索端只取 [public/](public/) 中的匿名 Cα 起点，单位 nm。全部记录取作者链 A，链内编号连续，起点与参照逐位残基名完全一致。

| 题号 | 起点 → 隐藏参照 | 残基编号 | 条件和限制 |
|---|---|---|---|
| m01 | [1OMP](https://www.rcsb.org/structure/1OMP) → [4MBP](https://www.rcsb.org/structure/4MBP) | 1–370 | 麦芽糊精结合蛋白，游离态 → 含麦芽四糖晶体。前者温度和 pH 待核实，后者衍射采集温度 287 K，pH 6.2。仅检验跨条件开合几何 |
| m02 | [1TTF](https://www.rcsb.org/structure/1TTF) 模型 1 → 2 | 1–94 | 人纤连蛋白第十个 III 型结构域，取同一份溶液核磁共振（NMR）记录的前两个模型。温度和 pH 待核实。模型差异可能源于约束不足，不能视为两次独立观测 |
| m03 | [7RSA](https://www.rcsb.org/structure/7RSA) → [5RSA](https://www.rcsb.org/structure/5RSA) | 1–124 | 牛胰核糖核酸酶 A，近同态对照。两者分别无磷酸根和含磷酸根，温度与 pH 待核实。两个参照相近，无法排除其他真实构象 |

[1OMP 的 SCOPe 分类](https://www.rcsb.org/Annotations/1OMP)归入周质结合蛋白样 II 型折叠，首轮的 [1BA2](https://www.rcsb.org/annotations/1BA2) 和 [1GUD](https://www.rcsb.org/annotations/1GUD) 属于 I 型。选题时也检查了 [1ANF](https://www.rcsb.org/structure/1ANF)，其相邻 Cα 间距与起点的最大偏差约 0.051 nm，同序列的 4MBP 约 0.012 nm，保留后者。未找到已核实且满足全套限制的同条件独立双态观察。以上各题都只支持几何对照。

<a id="check"></a>
## 精确的隐藏参照通过哪些检查

[检查脚本](criteria.py) 沿用[第二轮的定义](../replication/README.md#gate)，将去掉两端各 3 位后的最优刚体配准均方根偏差（RMSD）限定在 0.15–0.60 nm，含两端。内部序列间隔至少 4 位的 Cα 对中，至少 3 对在不超过 0.77 nm 与不低于 0.83 nm 之间切换。原来不超过 0.77 nm 的接触中，至少 70% 在另一构象中仍不超过 0.95 nm。要求全链非相邻 Cα 距离大于 0.25 nm，相邻间距在 0.28–0.40 nm。[逐项原值](criteria.csv)

| 题号 | RMSD（nm） | 失去 / 新增（对） | 保留 / 初始（对） | 最小非相邻间距（nm） | 符合正题要求 |
|---|---:|---:|---:|---:|---|
| m01 | 0.363587 | 18 / 26 | 802 / 815 | 0.390388 | 是 |
| m02 | 0.154540 | 5 / 6 | 157 / 160 | 0.403150 | 是，接近下限 |
| m03 | 0.014574 | 0 / 0 | 253 / 253 | 0.413385 | 否，符合对照预期 |

[判分程序](judge.py) 与[首轮](../panel/judge.py)仅有题号列表不同。沿用[原判据](../panel/README.md#test)，正题需要全段距 B 至多 0.14 nm、比距 A 更短、活动区误差至多为原差异的 60%。对照的真值代表仍在邻域。[反例校验](checks.csv)核对起点、参照、镜像及仅移动链端的结果。

<a id="sources"></a>
## 怎样核验原件与判分

在本目录执行。前两条命令复核[封存摘要](seal.sha256)、[反例](check.py)和提名前提。后续命令解包[原始坐标](sealed/sources.tar.gz)，根据[来源表](sources.csv)核实各原件的 SHA-256，使用 [prepare.py](prepare.py) 只取备用位置为空或 A 的 Cα，坐标由 Å 除以 10 转为 nm。若需从源站重建，在新的输出目录执行同一命令并去掉 `--source` 及其参数。

```sh
/usr/bin/python3 -B check.py
/usr/bin/python3 -B criteria.py
tmp=$(mktemp -d)
tar -xzf sealed/sources.tar.gz -C "$tmp"
/usr/bin/python3 -B prepare.py "$tmp/rebuilt" --source "$tmp"
diff -r public "$tmp/rebuilt/public"
for file in sealed/*.npy; do cmp "$file" "$tmp/rebuilt/$file" || exit 1; done
```

RCSB 原件为 [1OMP.pdb](https://files.rcsb.org/download/1OMP.pdb)、[4MBP.pdb](https://files.rcsb.org/download/4MBP.pdb)、[1TTF.pdb](https://files.rcsb.org/download/1TTF.pdb)、[7RSA.pdb](https://files.rcsb.org/download/7RSA.pdb) 和 [5RSA.pdb](https://files.rcsb.org/download/5RSA.pdb)。实验条件取自原件 REMARK 200 和 210。摘要仅校验内容一致性，无法证明进程间访问隔离。
